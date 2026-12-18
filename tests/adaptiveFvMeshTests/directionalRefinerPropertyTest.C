#include "catch2/catch_all.hpp"
#include "catch2/catch_test_macros.hpp"
#include <rapidcheck.h>
#include <rapidcheck/catch.h>

#include "amrPropertyTools.H"
#include "dynamicFvMesh.H"
#include "fvCFD.H"
#include "meshSizeObject.H"
#include "rcSeed.H"
#include "hexMatcher.H"

using namespace Foam;
using namespace amrPropertyTools;
extern Time *timePtr;

// Random refinement sequences with the directionalRefiner, which splits
// cells along one axis and never unrefines

namespace {

struct DirScenario {
  std::string direction;
  std::string balance;
  std::vector<std::string> protectedPatches;
  int maxRef;
  int nBuffer;
  std::vector<Box> steps;
  bool restart;
};

void runDirectional(const DirScenario &sc) {
  Time &runTime = *timePtr;
  runTime.setTime(0.0, 0);
  std::string prot;
  for (const auto &p : sc.protectedPatches) {
    prot += p + " ";
  }
  writeDynamicMeshDict(
      runTime,
      "dynamicFvMesh adaptiveFvMesh; errorEstimator fieldValue; fieldName "
      "test; refiner directionalRefiner; direction " +
          sc.direction + "; balance " + sc.balance +
          "; refineInterval 1; unrefineInterval 1; balanceInterval 1; "
          "lowerRefineLevel 0.5; unrefineLevel 0.5; nBufferLayers " +
          std::to_string(sc.nBuffer) +
          "; maxRefinement " + std::to_string(sc.maxRef) +
          "; protectedPatches (" + prot + ");");

  autoPtr<dynamicFvMesh> meshPtr(dynamicFvMesh::New(
      IOobject(polyMesh::defaultRegion, runTime.constant(), runTime,
               IOobject::MUST_READ, IOobject::NO_WRITE)));
  dynamicFvMesh *mesh = &meshPtr();
  auto test = std::make_unique<volScalarField>(
      IOobject("test", runTime.timeName(), *mesh, IOobject::NO_READ,
               IOobject::NO_WRITE, true),
      *mesh, dimensionedScalar("zero", dimless, 0.0));

  const scalar V0 = gSum(mesh->V());
  const scalarField A0(patchAreas(*mesh));
  const direction d = sc.direction == "x" ? 0 : sc.direction == "y" ? 1 : 2;

  // On meshes of equal boxes, a cell at level l has 1/2^l of the box size
  // along the refinement direction and the box size across it
  const vectorField &dX0 = meshSizeObject::New(*mesh).dX();
  const vector dXMin = gMin(dX0), dXMax = gMax(dX0);
  const bool uniformBoxes = cmptMax(cmptDivide(dXMax - dXMin, dXMax)) < 1e-9;

  auto check = [&](const std::string &where, const label nCellsBefore) {
    checkGeometry(*mesh, V0, A0, where);
    checkLevelSizes(*mesh, where);
    const label nCells = returnReduce(mesh->nCells(), sumOp<label>());
    RC_ASSERT_MSG(nCells >= nCellsBefore,
                  where + ": cell count fell from " +
                      std::to_string(nCellsBefore) + " to " +
                      std::to_string(nCells));
    const labelList *cl = cellLevelPtr(*mesh);
    RC_ASSERT_MSG(cl != nullptr, where + ": no cellLevel");
    label lMin = gMin(*cl), lMax = gMax(*cl);
    RC_ASSERT_MSG(lMin >= 0 && lMax <= sc.maxRef,
                  where + ": levels in [" + std::to_string(lMin) + ", " +
                      std::to_string(lMax) + "], maxRefinement " +
                      std::to_string(sc.maxRef));
    label nProtected = 0;
    for (const auto &pn : sc.protectedPatches) {
      for (const label ci :
           mesh->boundaryMesh()[mesh->boundaryMesh().findPatchID(pn)]
               .faceCells()) {
        nProtected += (*cl)[ci] != 0;
      }
    }
    reduce(nProtected, sumOp<label>());
    RC_ASSERT_MSG(nProtected == 0, where + ": " + std::to_string(nProtected) +
                                       " cells next to protected patches "
                                       "refined");
    if (uniformBoxes) {
      const vectorField dX(meshSizeObject::New(*mesh).dX());
      label nWrong = 0;
      forAll(dX, ci) {
        vector expected = dXMax;
        expected[d] /= pow(2.0, (*cl)[ci]);
        nWrong += cmptMax(cmptMag(cmptDivide(dX[ci] - expected, expected))) >
                  1e-6;
      }
      reduce(nWrong, sumOp<label>());
      RC_ASSERT_MSG(nWrong == 0, where + ": " + std::to_string(nWrong) +
                                     " cells not split along " + sc.direction +
                                     " as their level says");
    }
  };

  label nCells = returnReduce(mesh->nCells(), sumOp<label>());
  for (size_t i = 0; i < sc.steps.size(); i++) {
    const std::string where = "step " + std::to_string(i);
    setMarker(*mesh, *test, sc.steps[i]);
    runTime++;
    try {
      mesh->update();
    } catch (const Foam::error &e) {
      RC_FAIL(where + ": FatalError " + std::string(e.message()));
    }
    check(where, nCells);
    nCells = returnReduce(mesh->nCells(), sumOp<label>());
  }

  if (sc.restart) {
    const std::map<CentreKey, label> written = levelsByCentre(*mesh);
    test.reset();
    writeExact(*mesh);
    meshPtr = dynamicFvMesh::New(IOobject(polyMesh::defaultRegion,
                                          runTime.constant(), runTime,
                                          IOobject::MUST_READ,
                                          IOobject::NO_WRITE));
    mesh = &meshPtr();
    checkLevelSizes(*mesh, "restart");
    const std::map<CentreKey, label> read = levelsByCentre(*mesh);
    label nDiff = 0;
    for (const auto &kv : written) {
      auto it = read.find(kv.first);
      nDiff += it == read.end() || it->second != kv.second;
    }
    reduce(nDiff, sumOp<label>());
    RC_ASSERT_MSG(nDiff == 0, "restart: " + std::to_string(nDiff) +
                                  " cells read back with another level than "
                                  "written");
  }
  runTime.setTime(0.0, 0);
}

} // namespace

TEST_CASE("directionalRefiner refines along its axis only",
          "[hex2D][hex3D][poly2D][poly3D][tet2D][tet3D][serial][parallel]") {
  FatalError.throwExceptions();
  FatalIOError.throwExceptions();
  shareRcSeed();
  const word caseName = timePtr->caseName();
  const bool twoD = caseName.find("2D") != string::npos;
  const std::vector<std::string> walls =
      (caseName.find("poly2D") != string::npos ||
       caseName.find("tet2D") != string::npos)
          ? std::vector<std::string>{"left", "top", "right", "bottom"}
          : std::vector<std::string>{"movingWall", "fixedWalls"};

  label nNonHex = 0;
  {
    const fvMesh base(IOobject(polyMesh::defaultRegion,
                               timePtr->constant(), *timePtr,
                               IOobject::MUST_READ));
    hexMatcher hex;
    for (label celli = 0; celli < base.nCells(); celli++) {
      nNonHex += !hex.isA(base, celli);
    }
    reduce(nNonHex, sumOp<label>());
  }
  if (Pstream::parRun() && nNonHex > 0) {
    SECTION("refuses to run in parallel on cells other than hexes") {
      DirScenario sc;
      sc.direction = "x";
      sc.balance = "no";
      sc.maxRef = 1;
      sc.nBuffer = 0;
      sc.steps = {noBox};
      sc.restart = false;
      std::string message;
      try {
        runDirectional(sc);
      } catch (const Foam::error &e) {
        message = e.message();
      }
      INFO(message);
      REQUIRE(message.find("runs in parallel on hex meshes only") !=
              std::string::npos);
      timePtr->setTime(0.0, 0);
    }
    return;
  }

  rc::prop("refinement follows the direction", [twoD, walls]() {
    DirScenario sc;
    sc.direction = twoD ? *rc::gen::element<std::string>("x", "y")
                        : *rc::gen::element<std::string>("x", "y", "z");
    sc.balance = Pstream::parRun()
                     ? *rc::gen::element<std::string>("no", "yes")
                     : std::string("no");
    sc.protectedPatches = *rc::gen::container<std::vector<std::string>>(
        *rc::gen::inRange(0, 2), rc::gen::elementOf(walls));
    sc.maxRef = *rc::gen::inRange(1, 4);
    sc.nBuffer = *rc::gen::inRange(0, 3);
    sc.steps =
        *rc::gen::container<std::vector<Box>>(*rc::gen::inRange(1, 6), genBox());
    sc.restart = *rc::gen::arbitrary<bool>();
    RC_TAG(sc.direction, sc.balance, sc.maxRef, sc.restart);
    try {
      runDirectional(sc);
    } catch (...) {
      cleanWrittenTimes(*timePtr);
      timePtr->setTime(0.0, 0);
      throw;
    }
    cleanWrittenTimes(*timePtr);
  });
}
