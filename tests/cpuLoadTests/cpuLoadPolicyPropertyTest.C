#include "catch2/catch_all.hpp"
#include "catch2/catch_test_macros.hpp"
#include <rapidcheck.h>
#include <rapidcheck/catch.h>

#include "cellCountPolicy.H"
#include "cpuLoadPolicy.H"
#include "decompositionMethod.H"
#include "fvCFD.H"
#include "rcSeed.H"

using namespace Foam;
extern Time *timePtr;

// Load policies on random measured loads: the cell weights must move work away
// from the processors whose cells cost the most, and the decision to balance
// must agree with the imbalance

// libamrCPULoad overrides MPI calls in whatever links it, so these tests have
// their own driver

#define RC_ASSERT_MSG(cond, msg)                                               \
  do {                                                                         \
    if (!(cond))                                                               \
      RC_FAIL(msg);                                                            \
  } while (false)

namespace {

struct TestCpuLoad : public cpuLoadPolicy {
  TestCpuLoad(const fvMesh &mesh, const dictionary &dict)
      : cpuLoadPolicy(mesh, dict) {}
  void setLoad(const scalar l) { myLoad_ = l; }
};

// The test cases own their meshes: one held in a static would outlive the
// driver's Time
autoPtr<fvMesh> readMesh() {
  return autoPtr<fvMesh>::New(IOobject(polyMesh::defaultRegion,
                                       timePtr->constant(), *timePtr,
                                       IOobject::MUST_READ));
}

// Max relative deviation from the mean
scalar imbalance(const scalarList &load) {
  const scalar avg = sum(load) / load.size();
  scalar d = 0;
  for (const scalar l : load) {
    d = max(d, mag(l - avg) / avg);
  }
  return d;
}

} // namespace

TEST_CASE("cpuLoad cell weights follow the measured cost per cell",
          "[hex2D][hex3D][poly2D][poly3D][tet2D][tet3D][parallel]") {
  FatalError.throwExceptions();
  shareRcSeed();
  autoPtr<fvMesh> meshPtr(readMesh());
  fvMesh &mesh = *meshPtr;
  IStringStream is("loadPolicy cpuLoad; allowableImbalance 0.05;");
  const dictionary dict(is);
  TestCpuLoad policy(mesh, dict);

  IOdictionary decompDict(IOobject("decomposeParDict", timePtr->system(),
                                   *timePtr, IOobject::MUST_READ,
                                   IOobject::NO_WRITE, false));
  autoPtr<decompositionMethod> decomposer =
      decompositionMethod::New(decompDict);

  rc::prop("heavier ranks get heavier cells; balancing helps", [&]() {
    const label nProcs = Pstream::nProcs();
    const std::vector<int> loads = *rc::gen::container<std::vector<int>>(
        nProcs, rc::gen::inRange(1, 101));
    std::ostringstream os;
    for (int l : loads) os << l << " ";
    RC_LOG() << "loads " << os.str() << std::endl;

    const scalar myCost = scalar(loads[Pstream::myProcNo()]);
    policy.setLoad(myCost);
    const scalarField w(policy.cellWeights());

    // Same weight on every cell of a rank: compare ranks
    scalarList rankW(nProcs, 0);
    scalarList rankCostPerCell(nProcs, 0);
    rankW[Pstream::myProcNo()] = w.size() ? w[0] : 0;
    rankCostPerCell[Pstream::myProcNo()] = myCost / mesh.nCells();
    reduce(rankW, sumOp<scalarList>());
    reduce(rankCostPerCell, sumOp<scalarList>());

    label nInverted = 0;
    std::ostringstream inv;
    for (label i = 0; i < nProcs; i++) {
      for (label j = 0; j < nProcs; j++) {
        if (rankCostPerCell[i] > rankCostPerCell[j] * (1 + 1e-9) &&
            rankW[i] < rankW[j] * (1 - 1e-9)) {
          nInverted++;
          inv << " [rank " << i << " cost/cell " << rankCostPerCell[i]
              << " weight " << rankW[i] << " < rank " << j << " cost/cell "
              << rankCostPerCell[j] << " weight " << rankW[j] << "]";
        }
      }
    }

    // Predicted loads after the decomposition these weights drive, with each
    // cell costing what it costs on its current rank
    const labelList dist(decomposer->decompose(mesh, w));
    scalarList newLoad(nProcs, 0);
    forAll(dist, ci) { newLoad[dist[ci]] += rankCostPerCell[Pstream::myProcNo()]; }
    reduce(newLoad, sumOp<scalarList>());
    scalarList oldLoad(nProcs, 0);
    oldLoad[Pstream::myProcNo()] = myCost;
    reduce(oldLoad, sumOp<scalarList>());
    const scalar before = imbalance(oldLoad);
    const scalar after = imbalance(newLoad);

    RC_ASSERT_MSG(nInverted == 0,
                  "weights inverted vs cost per cell:" + inv.str());
    // Whole cells cannot split a balanced load exactly: below the allowed
    // imbalance the decomposition only has to stay below it
    RC_ASSERT_MSG(after <= max(before, 0.05) + 1e-9,
                  "balancing with these weights increases imbalance " +
                      std::to_string(before) + " -> " + std::to_string(after));
  });
}

TEST_CASE("cellCount balances only beyond the allowed imbalance",
          "[hex2D][hex3D][poly2D][poly3D][tet2D][tet3D][parallel]") {
  FatalError.throwExceptions();
  shareRcSeed();
  autoPtr<fvMesh> meshPtr(readMesh());
  fvMesh &mesh = *meshPtr;
  rc::prop("no balancing when within the allowed imbalance", [&]() {
    const int allowedPct = *rc::gen::inRange(1, 60);
    IStringStream is("loadPolicy cellCount; allowableImbalance " +
                     std::to_string(allowedPct / 100.0) + ";");
    const dictionary dict(is);
    autoPtr<loadPolicy> policy = loadPolicy::New(mesh, dict);
    const bool can = policy->canBalance();

    scalarList cells(Pstream::nProcs(), 0);
    cells[Pstream::myProcNo()] = mesh.nCells();
    reduce(cells, sumOp<scalarList>());
    const scalar imb = imbalance(cells);

    label nTrue = can;
    reduce(nTrue, sumOp<label>());
    RC_ASSERT_MSG(nTrue == 0 || nTrue == Pstream::nProcs(),
                  "ranks disagree on canBalance");
    RC_ASSERT_MSG(can == (imb >= allowedPct / 100.0),
                  "canBalance " + std::to_string(can) + " for imbalance " +
                      std::to_string(imb));
  });
}
