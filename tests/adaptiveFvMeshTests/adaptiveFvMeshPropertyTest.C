#include "catch2/catch_all.hpp"
#include "catch2/catch_test_macros.hpp"
#include <rapidcheck.h>
#include <set>
#include <sstream>
#include <rapidcheck/catch.h>

#include "dynamicFvMesh.H"
#include "functionObject.H"
#include "fvCFD.H"
#include "labelIOList.H"
#include "amrPropertyTools.H"
#include "rcSeed.H"
#include "surfaceInterpolate.H"
#include "syncTools.H"

using namespace Foam;
extern Time *timePtr;

// Random refine/unrefine sequences, through adaptiveFvMesh or the
// loadBalancedAMR function object, checking after every mesh update the
// invariants AMR and load balancing must keep. Set RC_PARAMS
// (e.g. "max_success=300") to tune; a failure prints the shrunk scenario.

namespace {

using namespace amrPropertyTools;

struct Scenario {
  std::string route; // adaptiveFvMesh or the loadBalancedAMR function object
  std::vector<std::string> protectedPatches;
  int nPatchesBuffers;
  std::string refiner;
  std::string balance;
  std::string method;
  scalar allowableImbalance;
  int minCellsPerProc;
  int maxRef;
  int nBuffer;
  std::vector<Box> steps;
  // Points, as fractions of the bounding box, whose cells every step also
  // marks: repeated steps drive them to the deepest level
  std::vector<vector> spots;
};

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

  // Every face of a cell keeps a point at most at the cell's level: the
  // refinement anchors the children of the cell there
  if (!mesh.foundObject<labelIOList>("pointLevel")) {
    return;
  }
  const labelList &pl = mesh.lookupObject<labelIOList>("pointLevel");
  label nNoAnchor = 0;
  std::string what;
  forAll(mesh.cells(), ci) {
    for (const label fi : mesh.cells()[ci]) {
      bool anchored = false;
      for (const label pi : mesh.faces()[fi]) {
        anchored = anchored || pl[pi] <= cl[ci];
      }
      if (!anchored) {
        nNoAnchor++;
        what = "cell " + std::to_string(ci) + " level " +
               std::to_string(cl[ci]) + ", face " + std::to_string(fi);
      }
    }
  }
  reduce(nNoAnchor, sumOp<label>());
  RC_ASSERT_MSG(nNoAnchor == 0, where + ": " + std::to_string(nNoAnchor) +
                                    " cell faces without an anchor point, "
                                    "e.g. " + what);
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
                     const surfaceScalarField &sUni,
                     const volScalarField &g, const scalar G0,
                     const scalar GTol, const bool edgeCheck,
                     const std::string &where) {
  checkGeometry(mesh, V0, A0, where);
  checkLevelJumps(mesh, edgeCheck, where);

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

  // A uniform non-oriented surface field must stay uniform on internal faces
  scalar maxSUniErr = 0;
  for (label fi = 0; fi < mesh.nInternalFaces(); fi++) {
    maxSUniErr = max(maxSUniErr, mag(sUni[fi] - 3.0));
  }
  reduce(maxSUniErr, maxOp<scalar>());
  RC_ASSERT_MSG(maxSUniErr < 1e-12,
                where + ": uniform surface field not preserved, max err " +
                    std::to_string(maxSUniErr));

  const scalar G = gSum(g.primitiveField() * mesh.V());
  RC_ASSERT_MSG(mag(G - G0) <= GTol * mag(G0),
                where + ": integral of mapped field changed by " +
                    [&] {
                      std::ostringstream os;
                      os << mag(G - G0) / mag(G0);
                      return os.str();
                    }() + " relative");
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
      "); nPatchesBuffers " + std::to_string(sc.nPatchesBuffers) +
      "; method " + sc.method +
      // A method given here drops its coefficients from decomposeParDict
      (sc.method == "scotch" ? std::string() : std::string("; n (2 2 1)")) +
      "; allowableImbalance " + std::to_string(sc.allowableImbalance) +
      "; minCellsPerProc " + std::to_string(sc.minCellsPerProc) + ";";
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
  surfaceScalarField sUni(IOobject("sUni", runTime.timeName(), mesh,
                                   IOobject::NO_READ, IOobject::NO_WRITE, true),
                          mesh, dimensionedScalar("three", dimless, 3.0));

  const label nCells0 = returnReduce(mesh.nCells(), sumOp<label>());
  const scalar V0 = gSum(mesh.V());
  // Points of the initial mesh: refinement only ever adds points to it
  std::set<CentreKey> points0;
  for (const point &pt : mesh.points()) {
    points0.insert(centreKey(pt));
  }
  const scalarField A0(patchAreas(mesh));
  const scalar G0 = gSum(g.primitiveField() * mesh.V());
  // Splitting a warped face moves volume between its two cells, so children
  // only approximately fill their parent there
  const scalar GTol =
      mesh.checkFaceFlatness(false, 1 - 1e-9, nullptr) ? 1e-6 : 1e-9;
  const bool edgeCheck = sc.refiner == "polyRefiner";

  autoPtr<functionObject> foPtr;
  if (fo) {
    IStringStream fis("type loadBalancedAMR; libs (amrFunctionObjects); " +
                      amrDict);
    foPtr = functionObject::New("amr", runTime, dictionary(fis));
  }

  auto step = [&](const Box &b, const bool markSpots, const std::string &where) {
    setMarker(mesh, test, b);
    if (markSpots) {
      const boundBox bb = mesh.bounds();
      for (const vector &f : sc.spots) {
        point p = bb.min() + cmptMultiply(f, bb.span());
        if (mesh.nSolutionD() == 2) {
          p.z() = bb.centre().z();
        }
        const label celli = mesh.findCell(p);
        if (celli >= 0) {
          test[celli] = 1;
        }
      }
      test.correctBoundaryConditions();
    }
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
    // Per processor, so only while no cells move between them
    if (sc.balance != "yes") {
      std::set<CentreKey> now;
      for (const point &pt : mesh.points()) {
        now.insert(centreKey(pt));
      }
      label nLost = 0;
      std::string lost;
      for (const CentreKey &k : points0) {
        if (!now.count(k)) {
          nLost++;
          lost += " (" + std::to_string(k[0] * 1e-9) + " " +
                  std::to_string(k[1] * 1e-9) + " " +
                  std::to_string(k[2] * 1e-9) + ")";
        }
      }
      reduce(nLost, sumOp<label>());
      RC_ASSERT_MSG(nLost == 0, where + ": " + std::to_string(nLost) +
                                    " points of the initial mesh removed:" +
                                    lost);
    }
    checkInvariants(mesh, V0, A0, U, phi, uni, sUni, g, G0, GTol, edgeCheck, where);
  };

  for (size_t i = 0; i < sc.steps.size(); i++) {
    step(sc.steps[i], true, "step " + std::to_string(i));
  }

  // Marking nothing must take the mesh back to its initial cells
  const Box none{1, 0, 1, 0, 1, 0};
  for (int i = 0; i < 2 * sc.maxRef + 2; i++) {
    step(none, false, "unrefine " + std::to_string(i));
  }
  const label nCellsEnd = returnReduce(mesh.nCells(), sumOp<label>());
  RC_ASSERT_MSG(nCellsEnd == nCells0,
                "full unrefinement leaves " + std::to_string(nCellsEnd) +
                    " cells, started with " + std::to_string(nCells0));

  runTime.setTime(0.0, 0);
}

} // namespace

TEST_CASE("AMR invariants hold under random refine/unrefine sequences",
          "[hex2D][hex3D][poly2D][poly3D][tet2D][tet3D][serial][parallel]") {
  FatalError.throwExceptions();
  FatalIOError.throwExceptions();
  shareRcSeed();
  const word caseName = timePtr->caseName();
  const bool polyCase = caseName.find("hex") == string::npos;
  const std::vector<std::string> walls =
      (caseName.find("poly2D") != string::npos ||
       caseName.find("tet2D") != string::npos)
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
    sc.method = *rc::gen::element<std::string>("hierarchical", "scotch",
                                                "simple");
    sc.allowableImbalance = *rc::gen::element(0.0, 0.05, 0.2, 1.0);
    sc.minCellsPerProc = *rc::gen::inRange(0, 50);
    sc.maxRef = *rc::gen::inRange(1, 5);
    sc.nBuffer = *rc::gen::inRange(0, 3);
    sc.steps = *rc::gen::container<std::vector<Box>>(*rc::gen::inRange(1, 9),
                                                     genBox());
    RC_TAG(sc.route, sc.refiner, sc.balance, sc.method, sc.maxRef);
    runScenario(sc);
  });
}

TEST_CASE("Deep refinement keeps AMR invariants",
          "[hexCoarse2D][hexCoarse3D][polyCoarse2D][polyCoarse3D][tetCoarse2D]"
          "[tetCoarse3D][polySliverCoarse3D][serial][parallel]") {
  FatalError.throwExceptions();
  FatalIOError.throwExceptions();
  shareRcSeed();
  const bool polyCase = timePtr->caseName().find("hex") == string::npos;

  rc::prop("invariants hold at deep levels", [polyCase]() {
    Scenario sc;
    sc.route = *rc::gen::element<std::string>("adaptiveFvMesh",
                                               "functionObject");
    sc.protectedPatches = *rc::gen::container<std::vector<std::string>>(
        *rc::gen::inRange(0, 3),
        rc::gen::element<std::string>("movingWall", "fixedWalls"));
    sc.nPatchesBuffers = *rc::gen::inRange(1, 3);
    sc.refiner = polyCase ? std::string("polyRefiner")
                          : *rc::gen::element<std::string>("polyRefiner",
                                                           "hexRefiner");
    sc.balance = Pstream::parRun()
                     ? *rc::gen::element<std::string>("no", "yes")
                     : std::string("no");
    sc.method = *rc::gen::element<std::string>("hierarchical", "scotch",
                                                "simple");
    sc.allowableImbalance = *rc::gen::element(0.0, 0.05, 0.2, 1.0);
    sc.minCellsPerProc = *rc::gen::inRange(0, 50);
    // Levels 1-4 are covered on the finer meshes
    sc.maxRef = *rc::gen::inRange(5, 11);
    sc.nBuffer = *rc::gen::inRange(0, 2);
    const auto spotFrac = rc::gen::map(rc::gen::inRange(1, 40),
                                       [](int i) { return scalar(i) / 40; });
    sc.spots = *rc::gen::container<std::vector<vector>>(
        *rc::gen::inRange(1, 3),
        rc::gen::apply([](scalar x, scalar y,
                          scalar z) { return vector(x, y, z); },
                       spotFrac, spotFrac, spotFrac));
    sc.steps = std::vector<Box>(*rc::gen::inRange(sc.maxRef, sc.maxRef + 3),
                                noBox);
    RC_TAG(sc.route, sc.refiner, sc.balance, sc.maxRef);
    runScenario(sc);
  });
}
