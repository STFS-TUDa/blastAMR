#include "catch2/catch_all.hpp"
#include "catch2/catch_test_macros.hpp"
#include <rapidcheck.h>
#include <rapidcheck/catch.h>

#include "dynamicFvMesh.H"
#include "functionObject.H"
#include "fvCFD.H"
#include "labelIOList.H"
#include "rcSeed.H"
#include "surfaceInterpolate.H"
#include "syncTools.H"

using namespace Foam;
extern Time *timePtr;

// Random refine/unrefine sequences, through adaptiveFvMesh or the
// loadBalancedAMR function object, checking after every mesh update the
// invariants AMR and load balancing must keep. Set RC_PARAMS
// (e.g. "max_success=300") to tune; a failure prints the shrunk scenario.

#define RC_ASSERT_MSG(cond, msg)                                               \
  do {                                                                         \
    if (!(cond))                                                               \
      RC_FAIL(msg);                                                            \
  } while (false)

namespace {

// Refinement box, as fractions of the mesh bounding box; empty if x0 > x1
struct Box {
  scalar x0, x1, y0, y1, z0, z1;
};

struct Scenario {
  std::string route; // adaptiveFvMesh or the loadBalancedAMR function object
  std::vector<std::string> protectedPatches;
  int nPatchesBuffers;
  std::string refiner;
  std::string balance;
  int maxRef;
  int nBuffer;
  std::vector<Box> steps;
};

std::ostream &operator<<(std::ostream &os, const Box &b) {
  return os << "[" << b.x0 << "," << b.x1 << "]x[" << b.y0 << "," << b.y1
            << "]x[" << b.z0 << "," << b.z1 << "]";
}

rc::Gen<scalar> frac() {
  return rc::gen::map(rc::gen::inRange(0, 21),
                      [](int i) { return scalar(i) / 20; });
}

rc::Gen<Box> genBox() {
  return rc::gen::apply(
      [](scalar a, scalar b, scalar c, scalar d, scalar e, scalar f) {
        return Box{min(a, b), max(a, b), min(c, d),
                   max(c, d), min(e, f), max(e, f)};
      },
      frac(), frac(), frac(), frac(), frac(), frac());
}

void setMarker(const fvMesh &mesh, volScalarField &test, const Box &fb) {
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
scalarField patchAreas(const fvMesh &mesh) {
  const label nGlobal = mesh.boundaryMesh().nNonProcessor();
  scalarField a(nGlobal, 0);
  for (label pi = 0; pi < nGlobal; pi++) {
    a[pi] = gSum(mag(mesh.boundary()[pi].Sf()));
  }
  return a;
}

void checkLevelJumps(const fvMesh &mesh, const bool edgeCheck,
                     const std::string &where) {
  if (!mesh.foundObject<labelIOList>("cellLevel")) {
    return;
  }
  const labelList &cl = mesh.lookupObject<labelIOList>("cellLevel");

  label maxFaceJump = 0;
  for (label fi = 0; fi < mesh.nInternalFaces(); fi++) {
    maxFaceJump = max(maxFaceJump, mag(cl[mesh.faceOwner()[fi]] -
                                       cl[mesh.faceNeighbour()[fi]]));
  }
  const label nInt = mesh.nInternalFaces();
  labelList nbrLevel(mesh.nFaces() - nInt);
  forAll(nbrLevel, bi) { nbrLevel[bi] = cl[mesh.faceOwner()[nInt + bi]]; }
  syncTools::swapBoundaryFaceList(mesh, nbrLevel);
  forAll(nbrLevel, bi) {
    maxFaceJump =
        max(maxFaceJump, mag(cl[mesh.faceOwner()[nInt + bi]] - nbrLevel[bi]));
  }
  reduce(maxFaceJump, maxOp<label>());
  RC_ASSERT_MSG(maxFaceJump <= 1, where + ": 2:1 face level jump " +
                                      std::to_string(maxFaceJump));

  if (!edgeCheck) {
    return;
  }
  labelList eLo(mesh.nEdges(), labelMax);
  labelList eHi(mesh.nEdges(), labelMin);
  forAll(mesh.edgeCells(), ei) {
    for (const label c : mesh.edgeCells()[ei]) {
      eLo[ei] = min(eLo[ei], cl[c]);
      eHi[ei] = max(eHi[ei], cl[c]);
    }
  }
  syncTools::syncEdgeList(mesh, eLo, minEqOp<label>(), labelMax);
  syncTools::syncEdgeList(mesh, eHi, maxEqOp<label>(), labelMin);
  label maxEdgeJump = 0;
  forAll(eLo, ei) {
    if (eHi[ei] >= eLo[ei]) {
      maxEdgeJump = max(maxEdgeJump, eHi[ei] - eLo[ei]);
    }
  }
  reduce(maxEdgeJump, maxOp<label>());
  RC_ASSERT_MSG(maxEdgeJump <= 1, where + ": 4:1 edge level jump " +
                                      std::to_string(maxEdgeJump));
}

// Refinement levels sized for the mesh, and level 0 next to protected patches
void checkRefinementData(const fvMesh &mesh,
                         const std::vector<std::string> &protectedPatches,
                         const std::string &where) {
  label nBadSize = 0;
  if (mesh.foundObject<labelIOList>("cellLevel")) {
    nBadSize +=
        mesh.lookupObject<labelIOList>("cellLevel").size() != mesh.nCells();
  }
  if (mesh.foundObject<labelIOList>("pointLevel")) {
    nBadSize +=
        mesh.lookupObject<labelIOList>("pointLevel").size() != mesh.nPoints();
  }
  reduce(nBadSize, sumOp<label>());
  RC_ASSERT_MSG(nBadSize == 0,
                where + ": cellLevel/pointLevel not sized for the mesh");

  if (protectedPatches.empty() || !mesh.foundObject<labelIOList>("cellLevel")) {
    return;
  }
  const labelList &cl = mesh.lookupObject<labelIOList>("cellLevel");
  const volVectorField &C = mesh.C();
  label nChanged = 0;
  std::string changed;
  for (const auto &pn : protectedPatches) {
    const label pi = mesh.boundaryMesh().findPatchID(pn);
    for (const label ci : mesh.boundaryMesh()[pi].faceCells()) {
      if (cl[ci] != 0) {
        nChanged++;
        OStringStream os;
        os << " " << pn << " cell at " << C[ci] << " level " << cl[ci];
        changed += os.str();
      }
    }
  }
  reduce(nChanged, sumOp<label>());
  RC_ASSERT_MSG(nChanged == 0, where + ": " + std::to_string(nChanged) +
                                   " cells next to protected patches changed "
                                   "level:" + changed);
}

void checkInvariants(const fvMesh &mesh, const scalar V0,
                     const scalarField &A0, const volVectorField &U,
                     const surfaceScalarField &phi, const volScalarField &uni,
                     const volScalarField &g, const scalar G0,
                     const bool edgeCheck, const std::string &where) {
  const scalar V = gSum(mesh.V());
  RC_ASSERT_MSG(mag(V - V0) <= 1e-10 * V0,
                where + ": total volume changed " + std::to_string(V0) +
                    " -> " + std::to_string(V));

  const scalarField A(patchAreas(mesh));
  forAll(A, pi) {
    RC_ASSERT_MSG(mag(A[pi] - A0[pi]) <= 1e-10 * (A0[pi] + SMALL),
                  where + ": area of patch " + mesh.boundary()[pi].name() +
                      " changed " + std::to_string(A0[pi]) + " -> " +
                      std::to_string(A[pi]));
  }

  checkLevelJumps(mesh, edgeCheck, where);

  RC_ASSERT_MSG(!mesh.checkClosedCells(false), where + ": open cells");
  RC_ASSERT_MSG(!mesh.checkFaceAreas(false), where + ": zero-area faces");
  RC_ASSERT_MSG(!mesh.checkCellVolumes(false), where + ": bad cell volumes");
  RC_ASSERT_MSG(!mesh.checkFacePyramids(false), where + ": bad face pyramids");
  RC_ASSERT_MSG(!mesh.checkUpperTriangular(false),
                where + ": faces not upper-triangular");

  const surfaceScalarField phiU(fvc::interpolate(U) & mesh.Sf());
  scalar maxFluxErr = 0;
  for (label fi = 0; fi < mesh.nInternalFaces(); fi++) {
    maxFluxErr =
        max(maxFluxErr, mag(phi[fi] - phiU[fi]) / (mag(phiU[fi]) + SMALL));
  }
  reduce(maxFluxErr, maxOp<scalar>());
  RC_ASSERT_MSG(maxFluxErr < 1e-8,
                where + ": uniform-U flux mismatch, max rel err " +
                    std::to_string(maxFluxErr));

  scalar maxUniErr = gMax(mag(uni.primitiveField() - 3.0));
  forAll(uni.boundaryField(), pi) {
    if (uni.boundaryField()[pi].size()) {
      maxUniErr = max(maxUniErr, max(mag(uni.boundaryField()[pi] - 3.0)));
    }
  }
  reduce(maxUniErr, maxOp<scalar>());
  RC_ASSERT_MSG(maxUniErr < 1e-12,
                where + ": uniform field not preserved, max err " +
                    std::to_string(maxUniErr));

  const scalar G = gSum(g.primitiveField() * mesh.V());
  RC_ASSERT_MSG(mag(G - G0) <= 1e-9 * mag(G0),
                where + ": integral of mapped field changed " +
                    std::to_string(G0) + " -> " + std::to_string(G));
}

void runScenario(const Scenario &sc) {
  Time &runTime = *timePtr;
  runTime.setTime(0.0, 0);

  std::string prot;
  for (const auto &p : sc.protectedPatches) {
    prot += p + " ";
  }
  const std::string amrDict =
      "errorEstimator fieldValue; fieldName test; balance " + sc.balance +
      "; refiner " + sc.refiner +
      "; refineInterval 1; unrefineInterval 1; balanceInterval 1;"
      "lowerRefineLevel 0.5; unrefineLevel 0.5; nBufferLayers " +
      std::to_string(sc.nBuffer) +
      "; maxRefinement " + std::to_string(sc.maxRef) +
      "; correctFluxes ((phi U)); dumpLevel false; protectedPatches (" + prot +
      "); nPatchesBuffers " + std::to_string(sc.nPatchesBuffers) + ";";
  const bool fo = sc.route == "functionObject";
  IStringStream is(std::string("dynamicFvMesh ") +
                   (fo ? "staticFvMesh; " : "adaptiveFvMesh; ") + amrDict);
  IOdictionary dynamicMeshDict(IOobject("dynamicMeshDict", runTime.constant(),
                                        runTime, IOobject::NO_READ,
                                        IOobject::NO_WRITE),
                               is);
  dynamicMeshDict.regIOobject::write();

  autoPtr<dynamicFvMesh> meshPtr(dynamicFvMesh::New(
      IOobject(polyMesh::defaultRegion, runTime.constant(), runTime,
               IOobject::MUST_READ, IOobject::NO_WRITE)));
  dynamicFvMesh &mesh = meshPtr();

  volScalarField test(IOobject("test", runTime.timeName(), mesh,
                               IOobject::NO_READ, IOobject::NO_WRITE, true),
                      mesh, dimensionedScalar("zero", dimless, 0.0));

  // Uniform U with its exact flux, a uniform field and a linear field whose
  // volume integral every mapping must keep
  volVectorField U(IOobject("U", runTime.timeName(), mesh, IOobject::NO_READ,
                            IOobject::NO_WRITE, true),
                   mesh, dimensionedVector("U", dimVelocity, vector(1, 2, 3)));
  surfaceScalarField phi(IOobject("phi", runTime.timeName(), mesh,
                                  IOobject::NO_READ, IOobject::NO_WRITE, true),
                         fvc::interpolate(U) & mesh.Sf());
  volScalarField uni(IOobject("uni", runTime.timeName(), mesh,
                              IOobject::NO_READ, IOobject::NO_WRITE, true),
                     mesh, dimensionedScalar("three", dimless, 3.0));
  volScalarField g(IOobject("g", runTime.timeName(), mesh, IOobject::NO_READ,
                            IOobject::NO_WRITE, true),
                   mesh, dimensionedScalar("zero", dimless, 0.0));
  g.primitiveFieldRef() = mesh.C().primitiveField().component(vector::X) + 0.5;
  g.correctBoundaryConditions();

  const label nCells0 = returnReduce(mesh.nCells(), sumOp<label>());
  const scalar V0 = gSum(mesh.V());
  const scalarField A0(patchAreas(mesh));
  const scalar G0 = gSum(g.primitiveField() * mesh.V());
  const bool edgeCheck = sc.refiner == "polyRefiner";

  autoPtr<functionObject> foPtr;
  if (fo) {
    IStringStream fis("type loadBalancedAMR; libs (amrFunctionObjects); " +
                      amrDict);
    foPtr = functionObject::New("amr", runTime, dictionary(fis));
  }

  auto step = [&](const Box &b, const std::string &where) {
    setMarker(mesh, test, b);
    runTime++;
    try {
      if (fo) {
        foPtr->execute();
      } else {
        mesh.update();
      }
    } catch (const Foam::error &e) {
      RC_FAIL(where + ": FatalError " + std::string(e.message()));
    }
    checkRefinementData(mesh, sc.protectedPatches, where);
    checkInvariants(mesh, V0, A0, U, phi, uni, g, G0, edgeCheck, where);
  };

  for (size_t i = 0; i < sc.steps.size(); i++) {
    step(sc.steps[i], "step " + std::to_string(i));
  }

  // Marking nothing must take the mesh back to its initial cells
  const Box none{1, 0, 1, 0, 1, 0};
  for (int i = 0; i < 2 * sc.maxRef + 2; i++) {
    step(none, "unrefine " + std::to_string(i));
  }
  const label nCellsEnd = returnReduce(mesh.nCells(), sumOp<label>());
  RC_ASSERT_MSG(nCellsEnd == nCells0,
                "full unrefinement leaves " + std::to_string(nCellsEnd) +
                    " cells, started with " + std::to_string(nCells0));

  runTime.setTime(0.0, 0);
}

} // namespace

TEST_CASE("AMR invariants hold under random refine/unrefine sequences",
          "[hex2D][hex3D][poly2D][poly3D][serial][parallel]") {
  FatalError.throwExceptions();
  shareRcSeed();
  const word caseName = timePtr->caseName();
  const bool polyCase = caseName.find("poly") != string::npos;
  const std::vector<std::string> walls =
      caseName.find("poly2D") != string::npos
          ? std::vector<std::string>{"left", "top", "right", "bottom"}
          : std::vector<std::string>{"movingWall", "fixedWalls"};

  rc::prop("invariants hold", [polyCase, walls]() {
    Scenario sc;
    sc.route = *rc::gen::element<std::string>("adaptiveFvMesh",
                                               "functionObject");
    sc.protectedPatches = *rc::gen::container<std::vector<std::string>>(
        *rc::gen::inRange(0, 3), rc::gen::elementOf(walls));
    sc.nPatchesBuffers = *rc::gen::inRange(1, 3);
    sc.refiner = polyCase ? std::string("polyRefiner")
                          : *rc::gen::element<std::string>("polyRefiner",
                                                           "hexRefiner");
    sc.balance = Pstream::parRun()
                     ? *rc::gen::element<std::string>("no", "yes")
                     : std::string("no");
    sc.maxRef = *rc::gen::inRange(1, 5);
    sc.nBuffer = *rc::gen::inRange(0, 3);
    sc.steps = *rc::gen::container<std::vector<Box>>(*rc::gen::inRange(1, 9),
                                                     genBox());
    RC_TAG(sc.route, sc.refiner, sc.balance, sc.maxRef);
    runScenario(sc);
  });
}
