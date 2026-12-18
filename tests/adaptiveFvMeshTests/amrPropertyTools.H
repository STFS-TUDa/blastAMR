// Helpers shared by the AMR property tests: refinement boxes, mesh checks
// and the restart plumbing

#ifndef amrPropertyTools_H
#define amrPropertyTools_H

#include <sstream>
#include <rapidcheck.h>

#include <array>
#include <map>

#include "fvCFD.H"
#include "labelIOList.H"
#include "syncTools.H"

#define RC_ASSERT_MSG(cond, msg)                                               \
  do {                                                                         \
    if (!(cond))                                                               \
      RC_FAIL(msg);                                                            \
  } while (false)

namespace amrPropertyTools {

using namespace Foam;

// Refinement box, as fractions of the mesh bounding box; empty if x0 > x1
struct Box {
  scalar x0, x1, y0, y1, z0, z1;
};

inline std::ostream &operator<<(std::ostream &os, const Box &b) {
  return os << "[" << b.x0 << "," << b.x1 << "]x[" << b.y0 << "," << b.y1
            << "]x[" << b.z0 << "," << b.z1 << "]";
}

inline rc::Gen<scalar> frac() {
  return rc::gen::map(rc::gen::inRange(0, 21),
                      [](int i) { return scalar(i) / 20; });
}

inline rc::Gen<Box> genBox() {
  return rc::gen::apply(
      [](scalar a, scalar b, scalar c, scalar d, scalar e, scalar f) {
        return Box{min(a, b), max(a, b), min(c, d),
                   max(c, d), min(e, f), max(e, f)};
      },
      frac(), frac(), frac(), frac(), frac(), frac());
}

inline const Box noBox{1, 0, 1, 0, 1, 0};

inline void setMarker(const fvMesh &mesh, volScalarField &test, const Box &fb) {
  const boundBox bb = mesh.bounds();
  const vector s = bb.span();
  const point lo(bb.min().x() + fb.x0 * s.x(), bb.min().y() + fb.y0 * s.y(),
                 bb.min().z() + fb.z0 * s.z());
  const point hi(bb.min().x() + fb.x1 * s.x(), bb.min().y() + fb.y1 * s.y(),
                 bb.min().z() + fb.z1 * s.z());
  const bool is2D = mesh.nSolutionD() == 2;
  // Every processor builds the cell centres: that exchanges processor data,
  // and a processor may hold no cells
  const volVectorField &C = mesh.C();
  forAll(test, ci) {
    const point &c = C[ci];
    const bool in = c.x() >= lo.x() && c.x() <= hi.x() && c.y() >= lo.y() &&
                    c.y() <= hi.y() &&
                    (is2D || (c.z() >= lo.z() && c.z() <= hi.z()));
    test[ci] = in ? 1 : 0;
  }
  test.correctBoundaryConditions();
}

// Areas of the patches all processors share; processor patches come last
inline scalarField patchAreas(const fvMesh &mesh) {
  const label nGlobal = mesh.boundaryMesh().nNonProcessor();
  scalarField a(nGlobal, 0);
  for (label pi = 0; pi < nGlobal; pi++) {
    a[pi] = gSum(mag(mesh.boundary()[pi].Sf()));
  }
  return a;
}

inline void checkGeometry(const fvMesh &mesh, const scalar V0,
                          const scalarField &A0, const std::string &where) {
  const scalar V = gSum(mesh.V());
  RC_ASSERT_MSG(mag(V - V0) <= 1e-10 * V0,
                where + ": total volume changed by " + [&] {
                  std::ostringstream os;
                  os << mag(V - V0) / V0;
                  return os.str();
                }() + " relative");
  const scalarField A(patchAreas(mesh));
  forAll(A, pi) {
    RC_ASSERT_MSG(mag(A[pi] - A0[pi]) <= 1e-10 * (A0[pi] + SMALL),
                  where + ": area of patch " + mesh.boundary()[pi].name() +
                      " changed " + std::to_string(A0[pi]) + " -> " +
                      std::to_string(A[pi]));
  }
  // High aspect ratio also fails checkClosedCells, and deep levels in a 2D
  // slab reach it without anything being wrong
  labelHashSet open, highAspect;
  const bool notClosed = mesh.checkClosedCells(false, &open, &highAspect);
  RC_ASSERT_MSG(!notClosed || (returnReduce(open.size(), sumOp<label>()) == 0 &&
                               returnReduce(highAspect.size(), sumOp<label>()) > 0),
                where + ": open cells");
  RC_ASSERT_MSG(!mesh.checkFaceAreas(false), where + ": zero-area faces");
  RC_ASSERT_MSG(!mesh.checkCellVolumes(false), where + ": bad cell volumes");
  RC_ASSERT_MSG(!mesh.checkFacePyramids(false), where + ": bad face pyramids");
  RC_ASSERT_MSG(!mesh.checkUpperTriangular(false),
                where + ": faces not upper-triangular");
}

inline const labelList *cellLevelPtr(const fvMesh &mesh) {
  return mesh.cfindObject<labelIOList>("cellLevel");
}

// Refinement levels sized for the mesh
inline void checkLevelSizes(const fvMesh &mesh, const std::string &where) {
  label nBad = 0;
  std::string what;
  for (const word name : {"cellLevel", "baseCellLevel"}) {
    const labelIOList *l = mesh.cfindObject<labelIOList>(name);
    if (l && l->size() != mesh.nCells()) {
      nBad++;
      what += " " + name;
    }
  }
  for (const word name : {"pointLevel", "basePointLevel"}) {
    const labelIOList *l = mesh.cfindObject<labelIOList>(name);
    if (l && l->size() != mesh.nPoints()) {
      nBad++;
      what += " " + name;
    }
  }
  reduce(nBad, sumOp<label>());
  RC_ASSERT_MSG(nBad == 0, where + ": not sized for the mesh:" + what);
}

// Cell level by cell centre, on this processor
using CentreKey = std::array<long long, 3>;
inline CentreKey centreKey(const point &p) {
  return {std::llround(p.x() * 1e9), std::llround(p.y() * 1e9),
          std::llround(p.z() * 1e9)};
}

inline std::map<CentreKey, label> levelsByCentre(const fvMesh &mesh) {
  std::map<CentreKey, label> m;
  const labelList *cl = cellLevelPtr(mesh);
  const volVectorField &C = mesh.C();
  forAll(C, ci) { m[centreKey(C[ci])] = cl ? (*cl)[ci] : -1; }
  return m;
}

// Global number of cells per level
inline labelList levelHistogram(const fvMesh &mesh, const label maxLevel) {
  labelList h(maxLevel + 2, 0);
  if (const labelList *cl = cellLevelPtr(mesh)) {
    for (const label l : *cl) {
      h[min(max(l, 0), maxLevel + 1)]++;
    }
  }
  Pstream::listCombineReduce(h, plusEqOp<label>());
  return h;
}

inline std::string str(const labelList &l) {
  OStringStream os;
  os << l;
  return os.str();
}

// Write the mesh with every digit, so that the cells read back have the
// centres they were written with
inline void writeExact(const fvMesh &mesh) {
  const unsigned int p = IOstream::defaultPrecision(17);
  mesh.write();
  IOstream::defaultPrecision(p);
}

inline void writeDynamicMeshDict(Time &runTime, const std::string &content) {
  IStringStream is(content);
  IOdictionary dict(IOobject("dynamicMeshDict", runTime.constant(), runTime,
                             IOobject::NO_READ, IOobject::NO_WRITE),
                    is);
  dict.regIOobject::write();
}

// Refinement data in constant/polyMesh must fit the mesh there: the case
// starts from it, so a later run reads them for that mesh
inline std::string misfitInConstant(const Time &runTime, const label nCells,
                                    const label nPoints) {
  std::string found;
  for (const word f : {"cellLevel", "pointLevel", "baseCellLevel",
                       "basePointLevel", "parentCells"}) {
    const fileName file(runTime.path() / "constant" / "polyMesh" / f);
    if (!isFile(file)) {
      continue;
    }
    const labelIOList l(IOobject(f, "constant", polyMesh::meshSubDir, runTime,
                                 IOobject::MUST_READ, IOobject::NO_WRITE,
                                 IOobject::NO_REGISTER));
    const label expected =
        (f == "pointLevel" || f == "basePointLevel") ? nPoints : nCells;
    if (l.size() != expected) {
      found += " " + f + " (" + std::to_string(l.size()) + " for " +
               std::to_string(expected) + ")";
    }
  }
  label n = found.size();
  reduce(n, sumOp<label>());
  return n ? (found.size() ? found : std::string(" (other processor)")) : "";
}

// Remove what a restart test wrote: time directories after 0, and refinement
// files in constant/polyMesh
inline void cleanWrittenTimes(const Time &runTime) {
  for (const instant &t : runTime.times()) {
    if (t.value() > 0) {
      rmDir(runTime.path() / t.name());
    }
  }
  for (const word f : {"cellLevel", "pointLevel", "baseCellLevel",
                       "basePointLevel", "parentCells", "level0Edge",
                       "refinementHistory"}) {
    rm(runTime.path() / "constant" / "polyMesh" / f);
  }
}

} // namespace amrPropertyTools

#endif
