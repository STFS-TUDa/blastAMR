#include "catch2/catch_all.hpp"
#include "catch2/catch_test_macros.hpp"
#include <rapidcheck.h>
#include <set>
#include <rapidcheck/catch.h>

#include "amrPropertyTools.H"
#include "cellCellStencil.H"
#include "cellCellStencilObject.H"
#include "dynamicFvMesh.H"
#include "fvCFD.H"
#include "oversetHandler.H"
#include "rcSeed.H"
#include "regionSplit.H"

using namespace Foam;
using namespace amrPropertyTools;
extern Time *timePtr;

// Random refine/unrefine/balance sequences on an overset mesh through
// adaptiveOversetFvMesh: the overset zones, the protected cells and the
// stencil must survive every topology change and a restart

namespace {

struct OversetScenario {
  std::string balance;
  bool protectZone;
  scalar holeWeight;
  int maxRef;
  int nBuffer;
  std::vector<Box> steps;
  bool restart;
};

const labelList &zoneIDOf(const fvMesh &mesh) {
  RC_ASSERT_MSG(oversetHandler::lookup(mesh) != nullptr,
                "no oversetHandler on the mesh");
  return cellCellStencil::zoneID(mesh);
}

// Volume of each overset zone (0 and 1)
FixedList<scalar, 2> zoneVolumes(const fvMesh &mesh) {
  FixedList<scalar, 2> v(Zero);
  const labelList &z = zoneIDOf(mesh);
  forAll(z, ci) {
    if (z[ci] == 0 || z[ci] == 1) {
      v[z[ci]] += mesh.V()[ci];
    }
  }
  reduce(v[0], sumOp<scalar>());
  reduce(v[1], sumOp<scalar>());
  return v;
}

void runOverset(const OversetScenario &sc) {
  Time &runTime = *timePtr;
  runTime.setTime(0.0, 0);
  writeDynamicMeshDict(
      runTime,
      "dynamicFvMesh adaptiveOversetFvMesh; solvers {} "
      "adaptiveOversetFvMeshCoeffs { refiner hexRefiner; errorEstimator "
      "fieldValue; fieldName test; lowerRefineLevel 0.5; unrefineLevel 0.5; "
      "refineInterval 1; unrefineInterval 1; balanceInterval 1; balance " +
          sc.balance + "; loadPolicy cellCountWithOverset; holeWeight " +
          std::to_string(sc.holeWeight) +
          "; maxRefinement " + std::to_string(sc.maxRef) +
          "; nBufferLayers " + std::to_string(sc.nBuffer) +
          "; protectZones (" + (sc.protectZone ? "movingZone" : "") + "); }");

  autoPtr<dynamicFvMesh> meshPtr(dynamicFvMesh::New(
      IOobject(polyMesh::defaultRegion, runTime.constant(), runTime,
               IOobject::MUST_READ, IOobject::NO_WRITE)));
  dynamicFvMesh *mesh = &meshPtr();

  auto makeField = [&](const word &name) {
    return std::make_unique<volScalarField>(
        IOobject(name, runTime.timeName(), *mesh, IOobject::NO_READ,
                 IOobject::NO_WRITE, true),
        *mesh, dimensionedScalar("zero", dimless, 0.0));
  };
  auto test = makeField("test");
  auto wasHole = makeField("wasHole");
  auto levelBefore = makeField("levelBefore");

  const scalar V0 = gSum(mesh->V());
  const scalarField A0(patchAreas(*mesh));
  const FixedList<scalar, 2> zoneV0 = zoneVolumes(*mesh);
  const label nCells0 = returnReduce(mesh->nCells(), sumOp<label>());

  auto check = [&](const std::string &where) {
    checkGeometry(*mesh, V0, A0, where);
    checkLevelSizes(*mesh, where);

    const labelList &z = zoneIDOf(*mesh);
    label nBadZone = z.size() != mesh->nCells();
    for (const label zi : z) {
      nBadZone += zi != 0 && zi != 1;
    }
    reduce(nBadZone, sumOp<label>());
    RC_ASSERT_MSG(nBadZone == 0,
                  where + ": zoneID not sized for the mesh or not 0/1");

    // The overset zones are separate meshes: one zone per connected region
    const regionSplit regions(*mesh);
    labelList zoneOfRegion(regions.nRegions(), -1);
    label nMixed = 0;
    forAll(z, ci) {
      label &r = zoneOfRegion[regions[ci]];
      nMixed += r != -1 && r != z[ci];
      r = z[ci];
    }
    Pstream::listCombineReduce(zoneOfRegion, maxEqOp<label>());
    forAll(z, ci) { nMixed += zoneOfRegion[regions[ci]] != z[ci]; }
    reduce(nMixed, sumOp<label>());
    RC_ASSERT_MSG(nMixed == 0, where + ": " + std::to_string(nMixed) +
                                   " cells with another zoneID than the rest "
                                   "of their mesh region");

    const FixedList<scalar, 2> zoneV = zoneVolumes(*mesh);
    for (label zi = 0; zi < 2; zi++) {
      RC_ASSERT_MSG(mag(zoneV[zi] - zoneV0[zi]) <= 1e-10 * V0,
                    where + ": volume of overset zone " + std::to_string(zi) +
                        " changed " + std::to_string(zoneV0[zi]) + " -> " +
                        std::to_string(zoneV[zi]));
    }

    const labelUList &types = Stencil::New(*mesh).cellTypes();
    label nBadTypes = types.size() != mesh->nCells();
    reduce(nBadTypes, sumOp<label>());
    RC_ASSERT_MSG(nBadTypes == 0, where + ": stencil not sized for the mesh");

    // Hole cells and the protected zone are never refined
    const labelList &cl = *cellLevelPtr(*mesh);
    label nHoleRefined = 0, nZoneRefined = 0;
    forAll(cl, ci) {
      nHoleRefined += (*wasHole)[ci] > 0.5 && cl[ci] > (*levelBefore)[ci] + 0.5;
    }
    if (sc.protectZone) {
      const label zi = mesh->cellZones().findZoneID("movingZone");
      for (const label ci : mesh->cellZones()[zi]) {
        nZoneRefined += cl[ci] != 0;
      }
    }
    reduce(nHoleRefined, sumOp<label>());
    reduce(nZoneRefined, sumOp<label>());
    RC_ASSERT_MSG(nHoleRefined == 0, where + ": " +
                                         std::to_string(nHoleRefined) +
                                         " cells refined in hole cells");
    RC_ASSERT_MSG(nZoneRefined == 0, where + ": " +
                                         std::to_string(nZoneRefined) +
                                         " cells refined in protectZones");
  };

  auto step = [&](const Box &b, const std::string &where) {
    setMarker(*mesh, *test, b);
    // Cell types and levels before the update, carried onto the new cells
    // by the mesh mapping
    const labelUList &types = Stencil::New(*mesh).cellTypes();
    const labelList &cl = *cellLevelPtr(*mesh);
    forAll(cl, ci) {
      (*wasHole)[ci] = types[ci] == cellCellStencil::HOLE;
      (*levelBefore)[ci] = cl[ci];
    }
    runTime++;
    try {
      mesh->update();
    } catch (const Foam::error &e) {
      RC_FAIL(where + ": FatalError " + std::string(e.message()));
    }
    check(where);
  };

  // The stencil the mesh builds on construction has no cell types yet
  const_cast<cellCellStencilObject &>(Stencil::New(*mesh)).update();
  check("initial");

  for (size_t i = 0; i < sc.steps.size(); i++) {
    step(sc.steps[i], "step " + std::to_string(i));
  }

  if (sc.restart) {
    // Overlapping zones can have cells with the same centre
    auto levelsAt = [](const fvMesh &m) {
      std::map<CentreKey, std::multiset<label>> levels;
      const labelList &cl = *cellLevelPtr(m);
      forAll(cl, ci) { levels[centreKey(m.C()[ci])].insert(cl[ci]); }
      return levels;
    };
    const auto written = levelsAt(*mesh);
    auto zonesByCentre = [](const fvMesh &m) {
      std::map<CentreKey, std::multiset<label>> zones;
      const labelList &z = zoneIDOf(m);
      forAll(z, ci) { zones[centreKey(m.C()[ci])].insert(z[ci]); }
      return zones;
    };
    const auto writtenZone = zonesByCentre(*mesh);
    label nShared = 0;
    for (const auto &kv : writtenZone) {
      nShared += kv.second.size() > 1;
    }
    test.reset();
    wasHole.reset();
    levelBefore.reset();
    writeExact(*mesh);
    meshPtr = dynamicFvMesh::New(IOobject(polyMesh::defaultRegion,
                                          runTime.constant(), runTime,
                                          IOobject::MUST_READ,
                                          IOobject::NO_WRITE));
    mesh = &meshPtr();
    test = makeField("test");
    wasHole = makeField("wasHole");
    levelBefore = makeField("levelBefore");
    const auto read = levelsAt(*mesh);
    const auto readZone = zonesByCentre(*mesh);
    label nDiff = 0, nZoneDiff = 0;
    for (const auto &kv : written) {
      auto it = read.find(kv.first);
      nDiff += it == read.end() || it->second != kv.second;
    }
    for (const auto &kv : writtenZone) {
      auto it = readZone.find(kv.first);
      nZoneDiff += it == readZone.end() || it->second != kv.second;
    }
    nZoneDiff += std::abs(label(readZone.size()) - label(writtenZone.size()));
    reduce(nDiff, sumOp<label>());
    reduce(nZoneDiff, sumOp<label>());
    reduce(nShared, sumOp<label>());
    RC_TAG(nShared > 0 ? "cells share centres" : "unique centres");
    RC_ASSERT_MSG(nDiff == 0, "restart: " + std::to_string(nDiff) +
                                  " cells read back with another level");
    RC_ASSERT_MSG(nZoneDiff == 0, "restart: " + std::to_string(nZoneDiff) +
                                      " cells read back with another zoneID");
    const_cast<cellCellStencilObject &>(Stencil::New(*mesh)).update();
    check("restart");
  }

  // Marking nothing must take the mesh back to its initial cells
  for (int i = 0; i < 2 * sc.maxRef + 2; i++) {
    step(noBox, "unrefine " + std::to_string(i));
  }
  const label nEnd = returnReduce(mesh->nCells(), sumOp<label>());
  RC_ASSERT_MSG(nEnd == nCells0, "full unrefinement leaves " +
                                     std::to_string(nEnd) +
                                     " cells, started with " +
                                     std::to_string(nCells0));
  runTime.setTime(0.0, 0);
}

} // namespace

TEST_CASE("Overset AMR keeps zones holes and protected zones intact",
          "[overset2D][serial][parallel]") {
  FatalError.throwExceptions();
  FatalIOError.throwExceptions();
  shareRcSeed();

  rc::prop("overset invariants hold", []() {
    OversetScenario sc;
    sc.balance = Pstream::parRun()
                     ? *rc::gen::element<std::string>("no", "yes")
                     : std::string("no");
    sc.protectZone = *rc::gen::arbitrary<bool>();
    sc.holeWeight = *rc::gen::element(0.0, 0.01, 1.0);
    sc.maxRef = *rc::gen::inRange(1, 3);
    sc.nBuffer = *rc::gen::inRange(0, 3);
    sc.steps =
        *rc::gen::container<std::vector<Box>>(*rc::gen::inRange(1, 6), genBox());
    sc.restart = *rc::gen::arbitrary<bool>();
    RC_TAG(sc.balance, sc.protectZone, sc.maxRef, sc.restart);
    try {
      runOverset(sc);
    } catch (...) {
      cleanWrittenTimes(*timePtr);
      timePtr->setTime(0.0, 0);
      throw;
    }
    cleanWrittenTimes(*timePtr);
  });
}
