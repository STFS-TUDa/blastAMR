#include "catch2/catch_all.hpp"
#include "catch2/catch_test_macros.hpp"
#include <rapidcheck.h>
#include <rapidcheck/catch.h>

#include "RefineBalanceMeshObject.H"
#include "amrPropertyTools.H"
#include "dynamicFvMesh.H"
#include "fvCFD.H"
#include "rcSeed.H"

using namespace Foam;
using namespace amrPropertyTools;
extern Time *timePtr;

// A DistributeableMeshObject is told about every redistribution: before it
// (preDistribute) and after it (distribute)

namespace {

label nPreDistribute = 0;
label nDistribute = 0;

class distributeCounter : public DistributeableMeshObject<fvMesh> {
public:
  TypeName("distributeCounter");

  explicit distributeCounter(const fvMesh &mesh)
      : DistributeableMeshObject<fvMesh>(typeName, mesh) {}

  void preDistribute() override { nPreDistribute++; }
  void distribute(const mapDistributePolyMesh &) override { nDistribute++; }
  bool movePoints() override { return true; }
  void updateMesh(const mapPolyMesh &) override {}
};

defineTypeNameAndDebug(distributeCounter, 0);

} // namespace

TEST_CASE("Mesh objects see both halves of a redistribution",
          "[hex2D][hex3D][poly2D][poly3D][tet2D][tet3D][parallel]") {
  FatalError.throwExceptions();
  shareRcSeed();
  const bool polyCase = timePtr->caseName().find("hex") == string::npos;

  rc::prop("preDistribute and distribute pair up", [polyCase]() {
    const std::string refiner = polyCase ? "polyRefiner" : "hexRefiner";
    const std::vector<Box> steps =
        *rc::gen::container<std::vector<Box>>(*rc::gen::inRange(1, 4),
                                              genBox());
    Time &runTime = *timePtr;
    runTime.setTime(0.0, 0);
    writeDynamicMeshDict(
        runTime,
        "dynamicFvMesh adaptiveFvMesh; errorEstimator fieldValue; fieldName "
        "test; balance yes; allowableImbalance 0; refiner " +
            refiner +
            "; refineInterval 1; unrefineInterval 1; balanceInterval 1; "
            "lowerRefineLevel 0.5; unrefineLevel 0.5; nBufferLayers 1; "
            "maxRefinement 2;");
    autoPtr<dynamicFvMesh> meshPtr(dynamicFvMesh::New(
        IOobject(polyMesh::defaultRegion, runTime.constant(), runTime,
                 IOobject::MUST_READ, IOobject::NO_WRITE)));
    dynamicFvMesh &mesh = meshPtr();
    volScalarField test(IOobject("test", runTime.timeName(), mesh,
                                 IOobject::NO_READ, IOobject::NO_WRITE, true),
                        mesh, dimensionedScalar("zero", dimless, 0.0));
    nPreDistribute = 0;
    nDistribute = 0;
    for (const Box &b : steps) {
      // Re-register after every step: a redistribution may drop it
      if (!mesh.thisDb().foundObject<distributeCounter>(
              distributeCounter::typeName)) {
        (new distributeCounter(mesh))->store();
      }
      setMarker(mesh, test, b);
      runTime++;
      try {
        mesh.update();
      } catch (const Foam::error &e) {
        RC_FAIL("FatalError " + std::string(e.message()));
      }
    }
    runTime.setTime(0.0, 0);
    RC_TAG(nPreDistribute > 0 ? "balanced" : "not balanced");
    RC_ASSERT_MSG(nDistribute == nPreDistribute,
                  std::to_string(nPreDistribute) + " preDistribute calls, " +
                      std::to_string(nDistribute) + " distribute calls");
  });
}
