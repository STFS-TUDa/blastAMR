#include "catch2/catch_all.hpp"
#include "catch2/catch_test_macros.hpp"
#include <rapidcheck.h>
#include <rapidcheck/catch.h>

#include "argList.H"
#include "errorEstimator.H"
#include "fvCFD.H"
#include "labelIOList.H"
#include "meshSizeObject.H"
#include "rcSeed.H"
#include <functional>
#include <map>
#include <sstream>
#include <tuple>

using namespace Foam;
extern Time *timePtr;
extern argList *argsPtr;

// Error estimators on random fields: a decomposed mesh must give the errors of
// the undecomposed one, the errors stay within their bounds, and the
// estimators keep the invariances they claim

#define RC_ASSERT_MSG(cond, msg)                                               \
  do {                                                                         \
    if (!(cond))                                                               \
      RC_FAIL(msg);                                                            \
  } while (false)

namespace {

struct FieldSpec {
  int kind;          // 0 tanh front, 1 sine, 2 constant, 3 zero, 4 step
  scalar a, b, c, w; // offset, amplitude, front position, width
  int axis;
};

std::ostream &operator<<(std::ostream &os, const FieldSpec &s) {
  return os << "kind " << s.kind << " a " << s.a << " b " << s.b << " c "
            << s.c << " w " << s.w << " axis " << s.axis;
}

rc::Gen<FieldSpec> genField() {
  return rc::gen::apply(
      [](int kind, int a, int b, int c, int w, int axis) {
        return FieldSpec{kind,           scalar(a) / 4,   scalar(b) / 4,
                         scalar(c) / 20, scalar(w) / 100, axis};
      },
      rc::gen::inRange(0, 5), rc::gen::inRange(-8, 9), rc::gen::inRange(-8, 9),
      rc::gen::inRange(0, 21), rc::gen::inRange(1, 30), rc::gen::inRange(0, 2));
}

scalar evalField(const FieldSpec &s, const boundBox &bb, const point &p) {
  // Cell centres of a decomposed mesh differ from the undecomposed ones in
  // the last bits: snap the position so both meshes see the same field,
  // also where a step or a zero falls on a cell centre
  const scalar xi =
      std::round((p[s.axis] - bb.min()[s.axis]) / bb.span()[s.axis] * 1e9) /
      1e9;
  switch (s.kind) {
  case 0:
    return s.a + s.b * std::tanh((xi - s.c) / s.w);
  case 1:
    return s.a +
           s.b * std::sin(constant::mathematical::twoPi * xi / (s.w * 10));
  case 2:
    return s.a;
  case 3:
    return 0;
  default:
    return s.a + (xi > s.c ? s.b : 0);
  }
}

void setField(const fvMesh &mesh, volScalarField &f, const FieldSpec &s,
              const scalar scale, const scalar shift) {
  // Bounds of the whole mesh, identical on all processors
  const boundBox bb(mesh.points(), true);
  // Built on every processor: it exchanges processor data
  const volVectorField &C = mesh.C();
  forAll(f, ci) { f[ci] = scale * evalField(s, bb, C[ci]) + shift; }
  forAll(f.boundaryField(), pi) {
    if (!f.boundaryField()[pi].coupled()) {
      fvPatchScalarField &pf = f.boundaryFieldRef()[pi];
      forAll(pf, fi) {
        pf[fi] = scale * evalField(s, bb, C.boundaryField()[pi][fi]) +
                 shift;
      }
    }
  }
  f.correctBoundaryConditions();
}

// gradientRange flags cells above these fractions of the gradient range
const scalar grRefine = 0.5;
const scalar grUnrefine = 0.4;

dictionary estimatorDict(const std::string &type, const scalar eps) {
  std::string s = "errorEstimator " + type +
                  "; fieldName f; deltaField f; scaledDeltaField f; "
                  "gradField f; lowerRefineLevel 0.2; unrefineLevel 0.1; "
                  "refineThreshold " + std::to_string(grRefine) +
                  "; unrefineThreshold " + std::to_string(grUnrefine) +
                  "; maxRefinement 2; epsilon " +
                  std::to_string(eps) + ";";
  if (type == "multicomponent") {
    s = "errorEstimator multicomponent; errorEstimators ("
        " d { errorEstimator delta; deltaField f; lowerRefineLevel 0.2; "
        "unrefineLevel 0.1; maxRefinement 2; }"
        " l { errorEstimator Lohner; deltaField f; epsilon " +
        std::to_string(eps) +
        "; lowerRefineLevel 0.2; unrefineLevel 0.1; maxRefinement 3; });";
  }
  IStringStream is(s);
  return dictionary(is);
}

scalarField estimate(const fvMesh &mesh, const dictionary &dict,
                     const bool scale) {
  autoPtr<errorEstimator> est = errorEstimator::New(mesh, dict);
  est->read(dict);
  est->update(scale);
  return est->error().primitiveField();
}

volScalarField &fieldF(const fvMesh &mesh) {
  if (!mesh.foundObject<volScalarField>("f")) {
    volScalarField *fp = new volScalarField(
        IOobject("f", mesh.time().timeName(), mesh, IOobject::NO_READ,
                 IOobject::NO_WRITE, true),
        mesh, dimensionedScalar("zero", dimless, 0), "zeroGradient");
    fp->store();
  }
  return mesh.lookupObjectRef<volScalarField>("f");
}

// The test cases own their meshes: one held in a static would outlive the
// driver's Time
autoPtr<fvMesh> readMesh(const Time &runTime) {
  return autoPtr<fvMesh>::New(IOobject(polyMesh::defaultRegion,
                                       runTime.constant(), runTime,
                                       IOobject::MUST_READ));
}

typedef std::tuple<long long, long long, long long> Key;

Key key(const point &p) {
  return Key(std::llround(p.x() * 1e9), std::llround(p.y() * 1e9),
             std::llround(p.z() * 1e9));
}

// Decomposition reorders a cell's faces: the rounding of its centre can land
// on the neighbouring key
template <class Map> auto findNear(const Map &idx, const point &p) {
  const Key k = key(p);
  if (auto it = idx.find(k); it != idx.end()) {
    return it;
  }
  for (int i = -1; i <= 1; ++i) {
    for (int j = -1; j <= 1; ++j) {
      for (int l = -1; l <= 1; ++l) {
        auto it = idx.find(Key(std::get<0>(k) + i, std::get<1>(k) + j,
                               std::get<2>(k) + l));
        if (it != idx.end()) {
          return it;
        }
      }
    }
  }
  return idx.end();
}

// Largest difference to the undecomposed mesh (on the master), by cell
// centre, beyond 1e-6 of the largest error there. Rounding gets an absolute
// 1e-6 on top: Lohner's square root turns the rounding of a vanishing second
// difference into errors of order 1e-7, and the gradient of a uniform field
// is rounding noise
scalar mismatch(const fvMesh &mesh, const scalarField &err, fvMesh *serialMesh,
                const std::function<scalarField(fvMesh &)> &serialErr,
                std::string &where) {
  List<pointField> allC(Pstream::nProcs());
  List<scalarField> allE(Pstream::nProcs());
  allC[Pstream::myProcNo()] = mesh.C().primitiveField();
  allE[Pstream::myProcNo()] = err;
  Pstream::gatherList(allC);
  Pstream::gatherList(allE);

  scalar worst = 0;
  if (Pstream::master()) {
    const bool oldParRun = UPstream::parRun(false);
    fvMesh &sm = *serialMesh;
    const scalarField se(serialErr(sm));
    const scalar seMax = max(mag(se));
    std::map<Key, label> idx;
    forAll(sm.C(), ci) { idx[key(sm.C()[ci])] = ci; }
    forAll(allC, proci) {
      forAll(allC[proci], i) {
        auto it = findNear(idx, allC[proci][i]);
        if (it == idx.end()) {
          worst = GREAT;
          where = "unmatched cell centre";
          continue;
        }
        const scalar d =
            mag(allE[proci][i] - se[it->second]) / (1e-6 * seMax + 1e-6);
        if (d > worst) {
          worst = d;
          OStringStream os;
          os << "processor " << proci << " cell at " << allC[proci][i]
             << ": " << allE[proci][i] << " vs " << se[it->second];
          where = os.str();
        }
      }
    }
    UPstream::parRun(oldParRun);
  }
  reduce(worst, maxOp<scalar>());
  return worst;
}

const std::vector<std::string> estimatorTypes{
    "delta",      "scaledDelta", "Lohner", "gradientRange",
    "fieldValue", "multicomponent"};

} // namespace

TEST_CASE("Error estimators give the same errors on a decomposed mesh",
          "[hex2D][hex3D][poly2D][poly3D][tet2D][tet3D][parallel]") {
  FatalError.throwExceptions();
  FatalIOError.throwExceptions();
  shareRcSeed();
  autoPtr<fvMesh> meshPtr(readMesh(*timePtr));
  fvMesh &mesh = *meshPtr;

  // Reference: the undecomposed mesh, read on the master alone
  autoPtr<Time> serialTime;
  autoPtr<fvMesh> serialMesh;
  if (Pstream::master()) {
    const bool oldParRun = UPstream::parRun(false);
    serialTime.reset(new Time(Time::controlDictName, argsPtr->rootPath(),
                              argsPtr->globalCaseName(), false, true));
    serialMesh = readMesh(*serialTime);
    UPstream::parRun(oldParRun);
  }

  rc::prop("errors match the undecomposed mesh", [&]() {
    try {
      const FieldSpec s = *genField();
      const std::string type = *rc::gen::elementOf(estimatorTypes);
      const scalar eps = *rc::gen::element(0.01, 0.2);
      const bool scaled = *rc::gen::arbitrary<bool>();
      RC_TAG(type, scaled);
      const dictionary dict(estimatorDict(type, eps));

      setField(mesh, fieldF(mesh), s, 1, 0);
      const scalarField err(estimate(mesh, dict, scaled));
      std::string where;
      const scalar d = mismatch(
          mesh, err, serialMesh.get(),
          [&](fvMesh &sm) {
            setField(sm, fieldF(sm), s, 1, 0);
            return estimate(sm, dict, scaled);
          },
          where);
      RC_ASSERT_MSG(d <= 1, type + (scaled ? " scaled" : " raw") +
                                  " mismatch " + std::to_string(d) + " at " +
                                  where);
    } catch (const Foam::error &e) {
      RC_FAIL("FatalError: " + std::string(e.message()));
    }
  });

  if (Pstream::master()) {
    const bool oldParRun = UPstream::parRun(false);
    serialMesh.clear();
    serialTime.clear();
    UPstream::parRun(oldParRun);
  }
}

TEST_CASE("Error estimators stay bounded and keep their invariances",
          "[hex2D][hex3D][poly2D][poly3D][tet2D][tet3D][serial][parallel]") {
  FatalError.throwExceptions();
  FatalIOError.throwExceptions();
  shareRcSeed();
  autoPtr<fvMesh> meshPtr(readMesh(*timePtr));
  fvMesh &mesh = *meshPtr;
  volScalarField &f = fieldF(mesh);
  rc::prop("bounds, scale and shift invariance", [&]() {
    try {
      const FieldSpec s = *genField();
      const scalar eps = *rc::gen::element(0.01, 0.2);
      const scalar c = *rc::gen::element(0.5, 3.0, 100.0);
      const scalar shift = *rc::gen::element(1.0, -2.5, 10.0);

      setField(mesh, f, s, 1, 0);
      const scalarField fv(f.primitiveField());
      const scalarField lo(estimate(mesh, estimatorDict("Lohner", eps), false));
      const scalarField de(estimate(mesh, estimatorDict("delta", eps), false));
      const scalarField grRaw(
          estimate(mesh, estimatorDict("gradientRange", eps), false));
      const scalarField gr(
          estimate(mesh, estimatorDict("gradientRange", eps), true));

      label nNaN = 0;
      forAll(lo, ci) {
        nNaN += !std::isfinite(lo[ci]) + !std::isfinite(de[ci]);
      }
      reduce(nNaN, sumOp<label>());
      RC_ASSERT_MSG(nNaN == 0, std::to_string(nNaN) + " non-finite errors");
      const scalar loMax = gMax(lo);
      const scalar deMax = gMax(de);
      RC_ASSERT_MSG(loMax <= 1 + 1e-12,
                    "Lohner error above 1: " + std::to_string(loMax));
      RC_ASSERT_MSG(deMax <= 0.5 + 1e-12,
                    "delta error above its 0.5 cap: " + std::to_string(deMax));

      // Lohner is homogeneous of degree 0
      setField(mesh, f, s, c, 0);
      const scalarField loC(
          estimate(mesh, estimatorDict("Lohner", eps), false));
      // delta and gradientRange flags ignore a shift
      setField(mesh, f, s, 1, shift);
      const scalar fSMin = Foam::gMin(f.primitiveField());
      const scalar fSMax = Foam::gMax(f.primitiveField());
      const scalarField deS(
          estimate(mesh, estimatorDict("delta", eps), false));
      const scalarField grS(
          estimate(mesh, estimatorDict("gradientRange", eps), true));
      // gradientRange flags ignore a positive scaling
      setField(mesh, f, s, c, 0);
      const scalarField grC(
          estimate(mesh, estimatorDict("gradientRange", eps), true));

      // Lohner turns rounding noise into O(1) errors where the field is zero
      // up to rounding; those cells are left out of its invariance check.
      // Cells whose gradient sits on a gradientRange threshold may fall
      // either side of it after a shift or scaling.
      const scalar fScale = gMax(mag(fv));
      const scalar gMin = Foam::gMin(grRaw);
      const scalar gRange = Foam::gMax(grRaw) - gMin;
      scalar dLo = 0, dDe = 0;
      label nGrShift = 0, nGrScale = 0;
      std::string grWhere;
      forAll(lo, ci) {
        if (mag(fv[ci]) > 1e-12 * fScale) {
          dLo = max(dLo, mag(lo[ci] - loC[ci]));
        }
        dDe = max(dDe, mag(de[ci] - deS[ci]));
        const bool onThreshold =
            mag(grRaw[ci] - (gMin + grRefine * gRange)) <= 1e-9 * gRange ||
            mag(grRaw[ci] - (gMin + grUnrefine * gRange)) <= 1e-9 * gRange;
        if (!onThreshold && (gr[ci] != grS[ci] || gr[ci] != grC[ci])) {
          nGrShift += gr[ci] != grS[ci];
          nGrScale += gr[ci] != grC[ci];
          OStringStream os;
          os << "field in [" << Foam::gMin(fv) << ", " << Foam::gMax(fv)
             << "], shifted in [" << fSMin << ", " << fSMax << "], "
             << "cell at " << mesh.C()[ci] << " gradient " << grRaw[ci]
             << " in [" << gMin << ", " << gMin + gRange << "], flags "
             << gr[ci] << " shifted " << grS[ci] << " scaled " << grC[ci];
          grWhere = os.str();
        }
      }
      reduce(dLo, maxOp<scalar>());
      reduce(dDe, maxOp<scalar>());
      reduce(nGrShift, sumOp<label>());
      reduce(nGrScale, sumOp<label>());
      RC_ASSERT_MSG(dLo < 1e-6,
                    "Lohner not scale invariant: " + std::to_string(dLo));
      RC_ASSERT_MSG(dDe < 1e-8,
                    "delta not shift invariant: " + std::to_string(dDe));
      RC_ASSERT_MSG(nGrShift + nGrScale == 0,
                    "gradientRange flags change on " +
                        std::to_string(nGrShift) + " cells under a shift and " +
                        std::to_string(nGrScale) + " under a scaling, e.g. " +
                        grWhere);
    } catch (const Foam::error &e) {
      RC_FAIL("FatalError: " + std::string(e.message()));
    }
  });
}

TEST_CASE("cellSize in cmpt mode follows the size bounds",
          "[hex2D][hex3D][poly2D][poly3D][tet2D][tet3D][serial][parallel]") {
  FatalError.throwExceptions();
  FatalIOError.throwExceptions();
  shareRcSeed();
  autoPtr<fvMesh> meshPtr(readMesh(*timePtr));
  fvMesh &mesh = *meshPtr;
  {
    labelIOList *cl = new labelIOList(
        IOobject("cellLevel", mesh.facesInstance(), polyMesh::meshSubDir,
                 mesh, IOobject::NO_READ, IOobject::NO_WRITE),
        labelList(mesh.nCells(), 0));
    cl->store();
  }
  const vectorField &dX = meshSizeObject::New(mesh).dX();
  const scalar dx0 = gAverage(dX.component(vector::X));

  rc::prop("too large cells refine, too small ones coarsen", [&]() {
    // 0: all cells too small, 1: all in range, 2: all too large
    const auto seq = *rc::gen::container<std::vector<int>>(
        *rc::gen::inRange(1, 5), rc::gen::inRange(0, 3));
    IStringStream is("errorEstimator cellSize; type cmpt; cmpts (x);"
                     "minDX (1 1 1); maxDX (2 2 2); maxRefinement 3;"
                     "lowerRefineLevel 0.5; unrefineLevel -0.5;");
    dictionary dict(is);
    autoPtr<errorEstimator> est = errorEstimator::New(mesh, dict);
    label nWrong = 0;
    std::string what;
    for (size_t k = 0; k < seq.size(); k++) {
      const scalar lo = seq[k] == 0 ? 2 * dx0 : seq[k] == 1 ? 0.5 * dx0 : 0.1 * dx0;
      const scalar hi = seq[k] == 0 ? 4 * dx0 : seq[k] == 1 ? 2 * dx0 : 0.5 * dx0;
      dict.set("minDX", vector(lo, lo, lo));
      dict.set("maxDX", vector(hi, hi, hi));
      est->read(dict);
      timePtr->setTime(scalar(k + 1), k + 1);
      est->update();
      forAll(dX, ci) {
        // Cells of uneven meshes fall outside the band their kind targets
        const scalar dx = dX[ci].x();
        const scalar expected = dx < lo ? -1 : dx > hi ? 1 : 0;
        if (est->error()[ci] != expected) {
          nWrong++;
          what = "step " + std::to_string(k) + " expected " +
                 std::to_string(expected) + " got " +
                 std::to_string(est->error()[ci]);
        }
      }
    }
    timePtr->setTime(0.0, 0);
    reduce(nWrong, sumOp<label>());
    RC_ASSERT_MSG(nWrong == 0, what + " (" + std::to_string(nWrong) + " cells)");
  });
}

TEST_CASE("cellSize follows the size bounds in every size measure",
          "[hex2D][hex3D][poly2D][poly3D][tet2D][tet3D][serial][parallel]") {
  FatalError.throwExceptions();
  FatalIOError.throwExceptions();
  shareRcSeed();
  autoPtr<fvMesh> meshPtr(readMesh(*timePtr));
  fvMesh &mesh = *meshPtr;
  {
    labelIOList *cl = new labelIOList(
        IOobject("cellLevel", mesh.facesInstance(), polyMesh::meshSubDir,
                 mesh, IOobject::NO_READ, IOobject::NO_WRITE),
        labelList(mesh.nCells(), 0));
    cl->store();
  }

  // Sizes as the estimator documents them, computed here from the mesh
  const meshSizeObject &ms = meshSizeObject::New(mesh);
  const Vector<label> &geoD = mesh.geometricD();
  scalarField magDX(mesh.nCells(), 0);
  forAll(magDX, ci) {
    for (direction c = 0; c < vector::nComponents; c++) {
      if (geoD[c] == 1) {
        magDX[ci] += sqr(ms.dX()[ci][c]);
      }
    }
  }
  magDX = sqrt(magDX);
  const std::map<std::string, scalarField> sizes{
      {"volume", mesh.V().field()},
      {"characteristic", ms.dx()},
      {"mag", magDX}};

  rc::prop("cells outside the bounds refine or coarsen", [&]() {
    const std::string type =
        *rc::gen::element<std::string>("volume", "characteristic", "mag");
    const scalarField &size = sizes.at(type);
    const scalar s0 = gAverage(size);
    const scalar a = *rc::gen::element(0.1, 0.5, 0.9, 1.0, 1.1, 2.0, 10.0);
    const scalar b = *rc::gen::element(0.1, 0.5, 0.9, 1.0, 1.1, 2.0, 10.0);
    const scalar lo = min(a, b) * s0, hi = max(a, b) * s0;
    RC_TAG(type);
    const std::string keys = type == "volume" ? "Volume" : "Dx";
    std::ostringstream os;
    os.precision(17);
    os << "errorEstimator cellSize; type " << type << "; min" << keys << " "
       << lo << "; max" << keys << " " << hi << "; maxRefinement 3;";
    IStringStream is(os.str());
    const dictionary dict(is);
    const scalarField err(estimate(mesh, dict, false));
    label nWrong = 0;
    std::string what;
    forAll(err, ci) {
      const scalar expected = size[ci] < lo ? -1 : size[ci] > hi ? 1 : 0;
      if (err[ci] != expected) {
        nWrong++;
        OStringStream w;
        w << "size " << size[ci] << " in [" << lo << ", " << hi
          << "]: expected " << expected << " got " << err[ci];
        what = w.str();
      }
    }
    reduce(nWrong, sumOp<label>());
    RC_ASSERT_MSG(nWrong == 0, type + ": " + std::to_string(nWrong) +
                                   " cells, e.g. " + what);
  });
}

TEST_CASE("fieldValue flags the magnitude of any field type",
          "[hex2D][hex3D][poly2D][poly3D][tet2D][tet3D][serial][parallel]") {
  FatalError.throwExceptions();
  FatalIOError.throwExceptions();
  shareRcSeed();
  autoPtr<fvMesh> meshPtr(readMesh(*timePtr));
  fvMesh &mesh = *meshPtr;
  volScalarField &f = fieldF(mesh);
  volVectorField *vp = new volVectorField(
      IOobject("v", mesh.time().timeName(), mesh, IOobject::NO_READ,
               IOobject::NO_WRITE, true),
      mesh, dimensionedVector("zero", dimless, Zero), "zeroGradient");
  vp->store();
  volVectorField &v = *vp;
  label timeIndex = 0;

  rc::prop("errors are the magnitude, flags follow the levels", [&]() {
    const FieldSpec sx = *genField(), sy = *genField(), sz = *genField();
    const bool vectorField = *rc::gen::arbitrary<bool>();
    const bool flip = *rc::gen::arbitrary<bool>();
    RC_TAG(vectorField ? "vector" : "scalar");
    setField(mesh, f, sx, flip ? -1 : 1, 0);
    {
      const boundBox bb(mesh.points(), true);
      forAll(v, ci) {
        v[ci] = vector(evalField(sx, bb, mesh.C()[ci]),
                       evalField(sy, bb, mesh.C()[ci]),
                       evalField(sz, bb, mesh.C()[ci]));
      }
      v.correctBoundaryConditions();
    }
    const scalarField m(vectorField ? mag(v.primitiveField())()
                                    : mag(f.primitiveField())());
    const scalar mMax = max(gMax(m), SMALL);
    // Levels as fractions of the largest magnitude, unrefine below refine
    auto lvl = [&]() {
      return mMax * *rc::gen::element(-0.1, 0.0, 0.25, 0.5, 0.75, 1.0, 2.0);
    };
    const scalar l1 = lvl(), l2 = lvl(), l3 = lvl(), l4 = lvl();
    const scalar lowerRefine = min(l1, l2), upperRefine = max(l1, l2);
    const scalar unrefine = min(l3, l4), upperUnrefine = max(l3, l4);
    std::ostringstream os;
    os.precision(17);
    os << "errorEstimator fieldValue; fieldName "
       << (vectorField ? "v" : "f") << "; lowerRefineLevel " << lowerRefine
       << "; upperRefineLevel " << upperRefine << "; unrefineLevel "
       << unrefine << "; upperUnrefineLevel " << upperUnrefine
       << "; maxRefinement 2;";
    IStringStream is(os.str());
    const dictionary dict(is);

    const scalarField raw(estimate(mesh, dict, false));
    timePtr->setTime(scalar(++timeIndex), timeIndex);
    const scalarField flags(estimate(mesh, dict, true));
    timePtr->setTime(0.0, 0);

    label nRaw = 0, nFlag = 0;
    std::string what;
    forAll(m, ci) {
      nRaw += mag(raw[ci] - m[ci]) > 1e-12 * mMax;
      const scalar expected =
          (m[ci] < unrefine || m[ci] > upperUnrefine)  ? -1
          : (m[ci] > lowerRefine && m[ci] < upperRefine) ? 1
                                                         : 0;
      if (flags[ci] != expected) {
        nFlag++;
        OStringStream w;
        w << "|field| " << m[ci] << " refine (" << lowerRefine << ", "
          << upperRefine << ") unrefine below " << unrefine << " or above "
          << upperUnrefine << ": expected " << expected << " got "
          << flags[ci];
        what = w.str();
      }
    }
    reduce(nRaw, sumOp<label>());
    reduce(nFlag, sumOp<label>());
    RC_ASSERT_MSG(nRaw == 0, std::to_string(nRaw) +
                                 " cells whose error is not the magnitude");
    RC_ASSERT_MSG(nFlag == 0, std::to_string(nFlag) + " cells flagged wrong, "
                                                      "e.g. " +
                                  what);
  });
}
