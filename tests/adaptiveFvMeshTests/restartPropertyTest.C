#include "catch2/catch_all.hpp"
#include "catch2/catch_test_macros.hpp"
#include <rapidcheck.h>
#include <rapidcheck/catch.h>

#include "amrPropertyTools.H"
#include "dynamicFvMesh.H"
#include "fvCFD.H"
#include "rcSeed.H"

using namespace Foam;
using namespace amrPropertyTools;
extern Time *timePtr;

// Refine, write, read the case back at that time and keep adapting: the
// restarted mesh must carry the refinement it was written with, adapt as if
// it had never stopped, and still unrefine back to the original mesh

namespace {

struct RestartScenario {
  std::string refiner;
  std::string balance;
  int maxRef;
  int nBuffer;
  std::vector<Box> before;
  std::vector<Box> after;
};

std::string amrDict(const RestartScenario &sc) {
  return "dynamicFvMesh adaptiveFvMesh; errorEstimator fieldValue; "
         "fieldName test; balance " +
         sc.balance + "; refiner " + sc.refiner +
         "; refineInterval 1; unrefineInterval 1; balanceInterval 1; "
         "lowerRefineLevel 0.5; unrefineLevel 0.5; nBufferLayers " +
         std::to_string(sc.nBuffer) +
         "; maxRefinement " + std::to_string(sc.maxRef) + ";";
}

autoPtr<dynamicFvMesh> readMesh(Time &runTime) {
  return dynamicFvMesh::New(IOobject(polyMesh::defaultRegion,
                                     runTime.constant(), runTime,
                                     IOobject::MUST_READ, IOobject::NO_WRITE));
}

std::unique_ptr<volScalarField> markerField(dynamicFvMesh &mesh) {
  return std::make_unique<volScalarField>(
      IOobject("test", mesh.time().timeName(), mesh, IOobject::NO_READ,
               IOobject::NO_WRITE, true),
      mesh, dimensionedScalar("zero", dimless, 0.0));
}

void step(dynamicFvMesh &mesh, volScalarField &test, const Box &b,
          const std::string &where) {
  setMarker(mesh, test, b);
  const_cast<Time &>(mesh.time())++;
  try {
    mesh.update();
  } catch (const Foam::error &e) {
    RC_FAIL(where + ": FatalError " + std::string(e.message()));
  }
  checkLevelSizes(mesh, where);
}

// Cell count and levels after the given boxes, from the initial mesh
labelList uninterrupted(Time &runTime, const RestartScenario &sc,
                        label &nCells) {
  runTime.setTime(0.0, 0);
  autoPtr<dynamicFvMesh> meshPtr(readMesh(runTime));
  auto test = markerField(meshPtr());
  label i = 0;
  for (const auto &boxes : {sc.before, sc.after}) {
    for (const Box &b : boxes) {
      step(meshPtr(), *test, b, "uninterrupted step " + std::to_string(i++));
    }
  }
  nCells = returnReduce(meshPtr->nCells(), sumOp<label>());
  return levelHistogram(meshPtr(), sc.maxRef);
}

void runRestart(const RestartScenario &sc) {
  Time &runTime = *timePtr;
  runTime.setTime(0.0, 0);
  writeDynamicMeshDict(runTime, amrDict(sc));

  label nCells0 = 0, nLocalCells0 = 0, nLocalPoints0 = 0;
  std::map<CentreKey, label> written;
  label nWritten = 0;
  {
    autoPtr<dynamicFvMesh> meshPtr(readMesh(runTime));
    nCells0 = returnReduce(meshPtr->nCells(), sumOp<label>());
    nLocalCells0 = meshPtr->nCells();
    nLocalPoints0 = meshPtr->nPoints();
    auto test = markerField(meshPtr());
    for (size_t i = 0; i < sc.before.size(); i++) {
      step(meshPtr(), *test, sc.before[i], "step " + std::to_string(i));
    }
    written = levelsByCentre(meshPtr());
    nWritten = meshPtr->nCells();
    test.reset();
    writeExact(meshPtr());
  }
  const std::string polluted =
      misfitInConstant(runTime, nLocalCells0, nLocalPoints0);

  // Read back at the written time
  autoPtr<dynamicFvMesh> meshPtr(readMesh(runTime));
  dynamicFvMesh &mesh = meshPtr();
  checkLevelSizes(mesh, "restart");
  label nDiff = returnReduce(label(mesh.nCells() != nWritten), sumOp<label>());
  RC_ASSERT_MSG(nDiff == 0, "restart: cell count differs from the written "
                            "mesh on " + std::to_string(nDiff) +
                                " processors");
  const std::map<CentreKey, label> read = levelsByCentre(mesh);
  label nLevelDiff = 0;
  for (const auto &kv : written) {
    auto it = read.find(kv.first);
    nLevelDiff += it == read.end() || it->second != kv.second;
  }
  reduce(nLevelDiff, sumOp<label>());
  RC_ASSERT_MSG(nLevelDiff == 0, "restart: " + std::to_string(nLevelDiff) +
                                     " cells read back with another level "
                                     "than written");
  RC_ASSERT_MSG(polluted.empty(),
                "writing left refinement data in constant/polyMesh that does "
                "not fit the mesh there:" +
                    polluted);

  auto test = markerField(mesh);
  for (size_t i = 0; i < sc.after.size(); i++) {
    step(mesh, *test, sc.after[i], "restarted step " + std::to_string(i));
  }
  const label nRestarted = returnReduce(mesh.nCells(), sumOp<label>());
  const labelList hRestarted = levelHistogram(mesh, sc.maxRef);

  // Marking nothing must take the restarted mesh back to the original cells
  for (int i = 0; i < 2 * sc.maxRef + 2; i++) {
    step(mesh, *test, noBox, "restarted unrefine " + std::to_string(i));
  }
  const label nEnd = returnReduce(mesh.nCells(), sumOp<label>());
  test.reset();
  meshPtr.clear();

  label nUninterrupted = 0;
  const labelList hUninterrupted = uninterrupted(runTime, sc, nUninterrupted);
  runTime.setTime(0.0, 0);

  RC_ASSERT_MSG(nRestarted == nUninterrupted,
                "restarted run ends with " + std::to_string(nRestarted) +
                    " cells, an uninterrupted one with " +
                    std::to_string(nUninterrupted));
  RC_ASSERT_MSG(hRestarted == hUninterrupted,
                "cells per level: restarted " + str(hRestarted) +
                    ", uninterrupted " + str(hUninterrupted));
  RC_ASSERT_MSG(nEnd == nCells0, "full unrefinement after the restart leaves " +
                                     std::to_string(nEnd) +
                                     " cells, started with " +
                                     std::to_string(nCells0));
}

} // namespace

TEST_CASE("Refinement survives a restart",
          "[hex2D][hex3D][poly2D][poly3D][tet2D][tet3D][serial][parallel]") {
  FatalError.throwExceptions();
  FatalIOError.throwExceptions();
  shareRcSeed();
  const bool polyCase = timePtr->caseName().find("hex") == string::npos;

  rc::prop("restart is transparent", [polyCase]() {
    RestartScenario sc;
    sc.refiner = polyCase ? std::string("polyRefiner")
                          : *rc::gen::element<std::string>("polyRefiner",
                                                           "hexRefiner");
    sc.balance = Pstream::parRun()
                     ? *rc::gen::element<std::string>("no", "yes")
                     : std::string("no");
    sc.maxRef = *rc::gen::inRange(1, 4);
    sc.nBuffer = *rc::gen::inRange(0, 3);
    sc.before =
        *rc::gen::container<std::vector<Box>>(*rc::gen::inRange(1, 5), genBox());
    sc.after =
        *rc::gen::container<std::vector<Box>>(*rc::gen::inRange(0, 4), genBox());
    RC_TAG(sc.refiner, sc.balance, sc.maxRef);
    try {
      runRestart(sc);
    } catch (...) {
      cleanWrittenTimes(*timePtr);
      throw;
    }
    cleanWrittenTimes(*timePtr);
  });
}
