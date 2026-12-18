#include "IOobject.H"
#include "PstreamReduceOps.H"
#include "abortHandle.H"
#include "adaptiveFvMesh.H"
#include "boxToCell.H"
#include "catch2/catch_all.hpp"
#include "catch2/catch_test_macros.hpp"
#include "cellSet.H"
#include "fvCFD.H"
#include "fvMesh.H"
#include "messageStream.H"
#include "stringOps.H"
#include "surfaceFields.H"
#include "surfaceInterpolate.H"
#include "volFields.H"
#include "volFieldsFwd.H"

using namespace Foam;
extern Time *timePtr;
extern argList *argsPtr;

TEST_CASE("Check refinement/unrefinement polyhedral AMR/LB functionality for "
          "adaptiveFvMesh",
          "[hex2D][hex3D][poly2D][poly3D][tet2D][tet3D][serial][parallel][!throws]") {
  FatalError.throwExceptions();
  Time &runTime = *timePtr;

  // Refinement box
  const word boxString = "(0.02 0.025 -1) (0.04 0.035 1)";
  const std::vector<scalar> boxBounds = {0.02, 0.04, 0.025, 0.035};

  // Tested variables' matrix
  word refiner = GENERATE("polyRefiner", "hexRefiner");
  if (refiner == "hexRefiner" &&
      runTime.caseName().find("hex") == string::npos) {
    REQUIRE(true);
    return;
  }
  word balance = Pstream::parRun() ? GENERATE("no", "yes") : GENERATE("no");
  label nBufferLayers = GENERATE(1, 2);
  label maxRefL = GENERATE(1, 3);

  // Supported constant/dynamicMeshDict entries
  IStringStream is("dynamicFvMesh   adaptiveFvMesh;"
                   "errorEstimator  fieldValue;"
                   "fieldName       test;"
                   "balance         " +
                   balance +
                   ";"
                   "refiner         " +
                   refiner +
                   ";"
                   "refineInterval  1;"
                   "unrefineInterval  1;"
                   "balanceInterval  1;"
                   "lowerRefineLevel 0.01;"
                   "unrefineLevel 0.01;"
                   "nBufferLayers   " +
                   Foam::name(nBufferLayers) +
                   ";"
                   "maxRefinement   " +
                   Foam::name(maxRefL) +
                   ";"
                   "correctFluxes   ((phi U));"
                   "dumpLevel       false;"
                   "protectedPatches ();"
                   "nPatchesBuffers 1;");

  // Reset time
  runTime.setTime(0.0, 0);

  // Create mesh object
  IOdictionary dynamicMeshDict(IOobject("dynamicMeshDict", runTime.constant(),
                                        runTime, IOobject::NO_READ,
                                        IOobject::NO_WRITE),
                               is);
  dynamicMeshDict.regIOobject::write();
  adaptiveFvMesh mesh(IOobject("", runTime.constant(), runTime,
                               IOobject::MUST_READ, IOobject::NO_WRITE));

  // Capture test variables for sane reports
  CAPTURE(Pstream::myProcNo(), Pstream::nProcs(), runTime.caseName(),
          mesh.nCells(), balance, refiner, maxRefL, nBufferLayers);

  // Create AMR criterion field
  volScalarField test(IOobject("test", runTime.timeName(), mesh,
                               IOobject::NO_READ, IOobject::NO_WRITE, true),
                      mesh, dimensionedScalar("zero", dimless, 0.0));

  // Set test to 1 inside the refined box
  forAll(mesh.C(), ci) {
    const auto &center = mesh.C()[ci];
    if (center.x() >= boxBounds[0] && center.x() <= boxBounds[1] &&
        center.y() >= boxBounds[2] && center.y() <= boxBounds[3]) {
      test[ci] = 1;
    } else {
      test[ci] = 0;
    }
  }

  // Uniform velocity and its exactly consistent flux, to check that
  // correctFluxes re-evaluates phi on faces merged by unrefinement
  volVectorField U(IOobject("U", runTime.timeName(), mesh, IOobject::NO_READ,
                            IOobject::NO_WRITE, true),
                   mesh, dimensionedVector("U", dimVelocity, vector(1, 2, 3)));

  surfaceScalarField phi(IOobject("phi", runTime.timeName(), mesh,
                                  IOobject::NO_READ, IOobject::NO_WRITE, true),
                         fvc::interpolate(U) & mesh.Sf());

  // Cell set for the refined box
  IStringStream refBoxIs(boxString);
  boxToCell refBox(mesh, refBoxIs);
  cellSet refBoxCells(mesh, "refBoxCells", IOobject::NO_READ);
  refBox.applyToSet(topoSetSource::setAction::NEW, refBoxCells);

  // Record initial number of cells
  label origRefBoxNCells = returnReduce(refBoxCells.size(), sumOp<label>());
  label newRefBoxNCells = -1;

  // run a refinement cycle, minor unrefinement should happen here, but this not
  // checked.
  for (label i = 0; i < maxRefL; i++) {
    runTime++;
    tryAndCatchAbortingCode([&]() { mesh.update(); });
  }

  // Check the refined box again with a cellSet
  IStringStream newRefBoxIs(boxString);
  boxToCell newRefBox(mesh, newRefBoxIs);
  cellSet newRefBoxCells(mesh, "newRefBoxCells", IOobject::NO_READ);
  newRefBox.applyToSet(topoSetSource::setAction::NEW, newRefBoxCells);

  newRefBoxNCells = returnReduce(newRefBoxCells.size(), sumOp<label>());

  // Every marked cell must have split: its children inherit the marker. The
  // box itself is no measure, as children of cells that straddle it can
  // have their centres outside. In 2D a triangle splits into 3 cells only
  label nMarked = 0;
  for (const scalar v : test.primitiveField()) {
    nMarked += (v > 0.5);
  }
  reduce(nMarked, sumOp<label>());
  const label minSplit = mesh.nGeometricD() == 2 ? 3 : 4;
  CAPTURE(nMarked, origRefBoxNCells);
  REQUIRE(nMarked >= minSplit * origRefBoxNCells);

  label newBoxNCells = -1;

  // nuke test field, this must trigger unrefinement on next mesh update
  test = 0.0;
  runTime++;
  tryAndCatchAbortingCode([&]() { mesh.update(); });

  // Check the refinement box for cell count again
  IStringStream newBoxIs(boxString);
  boxToCell newBox(mesh, newBoxIs);
  cellSet newBoxCells(mesh, "newBoxCells", IOobject::NO_READ);
  newBox.applyToSet(topoSetSource::setAction::NEW, newBoxCells);

  newBoxNCells = returnReduce(newBoxCells.size(), sumOp<label>());

  // Require that the old box gets unrefined
  REQUIRE(newBoxNCells < newRefBoxNCells);

  // With a uniform U, phi must stay interpolate(U) & Sf on every face.
  // A face merged by unrefinement keeps the flux of a single child, ie.
  // ~1/4 (3D) or ~1/2 (2D) of the merged area, unless correctFluxes
  // re-evaluates it. Faces reversed by refinement need their flux negated,
  // which is what the flipFaceFlux flag in meshTools::modifyFace is for.
  {
    const surfaceScalarField phiU(fvc::interpolate(U) & mesh.Sf());
    scalar maxErr = 0;
    for (label facei = 0; facei < mesh.nInternalFaces(); facei++) {
      maxErr = max(maxErr,
                   mag(phi[facei] - phiU[facei]) / (mag(phiU[facei]) + SMALL));
    }
    reduce(maxErr, maxOp<scalar>());
    CAPTURE(maxErr);
    REQUIRE(maxErr < 1e-8);
  }

  // Reset time for good mesure
  runTime.setTime(0.0, 0);
}

TEST_CASE("Check boundary protection for adaptiveFvMesh",
          "[hex2D][hex3D][poly2D][poly3D][tet2D][tet3D][serial][parallel]") {
  FatalError.throwExceptions();
  Time &runTime = *timePtr;

  // Tested variables' matrix
  word refiner = GENERATE("polyRefiner");
  word balance = Pstream::parRun() ? GENERATE("no", "yes") : GENERATE("no");
  label nBufferLayers = GENERATE(1, 2);
  label maxRefL = GENERATE(3);
  label nPatchesBuffers = GENERATE(1, 2);

  word caseName = runTime.caseName();
  word patchName = caseName.contains("poly2D") || caseName.contains("tet2D") ? "left" : "fixedWalls";

  // Supported constant/dynamicMeshDict entries
  IStringStream is("dynamicFvMesh   adaptiveFvMesh;"
                   "errorEstimator  fieldValue;"
                   "fieldName       test;"
                   "balance         " +
                   balance +
                   ";"
                   "refiner         " +
                   refiner +
                   ";"
                   "refineInterval  1;"
                   "unrefineInterval  1;"
                   "balanceInterval  1;"
                   "lowerRefineLevel 0.01;"
                   "unrefineLevel 0.01;"
                   "nBufferLayers   " +
                   Foam::name(nBufferLayers) +
                   ";"
                   "maxRefinement   " +
                   Foam::name(maxRefL) +
                   ";"
                   "dumpLevel       false;"
                   "protectedPatches (" +
                   patchName +
                   ");"
                   "nPatchesBuffers " +
                   Foam::name(nPatchesBuffers) + ";");

  // Reset time
  runTime.setTime(0.0, 0);

  // Create mesh object
  IOdictionary dynamicMeshDict(IOobject("dynamicMeshDict", runTime.constant(),
                                        runTime, IOobject::NO_READ,
                                        IOobject::NO_WRITE),
                               is);
  dynamicMeshDict.regIOobject::write();
  adaptiveFvMesh mesh(IOobject("", runTime.constant(), runTime,
                               IOobject::MUST_READ, IOobject::NO_WRITE));

  // Capture test variables for sane reports
  CAPTURE(Pstream::myProcNo(), Pstream::nProcs(), runTime.caseName(),
          mesh.nCells(), balance, refiner, maxRefL, nBufferLayers,
          nPatchesBuffers);

  // Create AMR criterion field
  volScalarField test(IOobject("test", runTime.timeName(), mesh,
                               IOobject::NO_READ, IOobject::NO_WRITE, true),
                      mesh, dimensionedScalar("zero", dimless, 1.0));

  label initNCells = returnReduce(mesh.nCells(), sumOp<label>());

  // run a refinement cycle, minor unrefinement should happen here, but this not
  // checked.
  for (label i = 0; i < maxRefL; i++) {
    runTime++;
    // Update mesh
    tryAndCatchAbortingCode([&]() { mesh.update(); });
  }

  label finalNCells = returnReduce(mesh.nCells(), sumOp<label>());
  REQUIRE(finalNCells > initNCells);

  // Reset time for good mesure
  runTime.setTime(0.0, 0);
}

TEST_CASE("Check that topoChanging is reset in steps without a mesh change",
          "[hex2D][hex3D][poly2D][poly3D][tet2D][tet3D][serial][parallel][!throws]") {
  FatalError.throwExceptions();
  Time &runTime = *timePtr;

  // Refinement box
  const std::vector<scalar> boxBounds = {0.02, 0.04, 0.025, 0.035};

  // Tested variables' matrix
  word refiner = GENERATE("polyRefiner", "hexRefiner");
  if (refiner == "hexRefiner" &&
      runTime.caseName().find("hex") == string::npos) {
    REQUIRE(true);
    return;
  }
  word balance = Pstream::parRun() ? GENERATE("no", "yes") : GENERATE("no");

  // Adapt only every third step, so that steps without adaptation follow a
  // mesh change
  IStringStream is("dynamicFvMesh   adaptiveFvMesh;"
                   "errorEstimator  fieldValue;"
                   "fieldName       test;"
                   "balance         " +
                   balance +
                   ";"
                   "refiner         " +
                   refiner +
                   ";"
                   "refineInterval  3;"
                   "unrefineInterval  3;"
                   "balanceInterval  3;"
                   "lowerRefineLevel 0.01;"
                   "unrefineLevel 0.01;"
                   "nBufferLayers   1;"
                   "maxRefinement   1;"
                   "dumpLevel       false;"
                   "protectedPatches ();"
                   "nPatchesBuffers 1;");

  // Reset time
  runTime.setTime(0.0, 0);

  // Create mesh object
  IOdictionary dynamicMeshDict(IOobject("dynamicMeshDict", runTime.constant(),
                                        runTime, IOobject::NO_READ,
                                        IOobject::NO_WRITE),
                               is);
  dynamicMeshDict.regIOobject::write();
  adaptiveFvMesh mesh(IOobject("", runTime.constant(), runTime,
                               IOobject::MUST_READ, IOobject::NO_WRITE));

  CAPTURE(Pstream::myProcNo(), Pstream::nProcs(), runTime.caseName(),
          mesh.nCells(), balance, refiner);

  // Create AMR criterion field, 1 inside the refined box
  volScalarField test(IOobject("test", runTime.timeName(), mesh,
                               IOobject::NO_READ, IOobject::NO_WRITE, true),
                      mesh, dimensionedScalar("zero", dimless, 0.0));
  forAll(mesh.C(), ci) {
    const auto &center = mesh.C()[ci];
    if (center.x() >= boxBounds[0] && center.x() <= boxBounds[1] &&
        center.y() >= boxBounds[2] && center.y() <= boxBounds[3]) {
      test[ci] = 1;
    }
  }

  // topoChanging() must report a change exactly in the steps in which the
  // mesh changed; solvers use it (through changing()) to decide whether to
  // redo their mesh-change work, e.g. correctPhi
  bool changedBefore = false;
  label nUnchangedAfterChange = 0;
  for (label i = 0; i < 7; i++) {
    runTime++;
    bool changed = false;
    tryAndCatchAbortingCode([&]() { changed = mesh.update(); });
    CAPTURE(runTime.timeIndex(), changed);
    REQUIRE(mesh.topoChanging() == changed);
    if (changedBefore && !changed) {
      nUnchangedAfterChange++;
    }
    changedBefore = changedBefore || changed;
  }

  // The first step always refines; the check above is only meaningful if
  // steps without a change follow it
  REQUIRE(changedBefore);
  REQUIRE(nUnchangedAfterChange > 0);

  // Reset time for good mesure
  runTime.setTime(0.0, 0);
}

TEST_CASE("Check that the refiner's data is written with the mesh",
          "[hex2D][hex3D][poly2D][poly3D][serial][parallel][!throws]") {
  FatalError.throwExceptions();
  Time &runTime = *timePtr;

  // Refinement box
  const std::vector<scalar> boxBounds = {0.02, 0.04, 0.025, 0.035};

  // Tested variables' matrix
  word refiner = GENERATE("polyRefiner", "hexRefiner");
  if (refiner == "hexRefiner" &&
      runTime.caseName().find("poly") != string::npos) {
    REQUIRE(true);
    return;
  }
  word balance = Pstream::parRun() ? GENERATE("no", "yes") : GENERATE("no");

  IStringStream is("dynamicFvMesh   adaptiveFvMesh;"
                   "errorEstimator  fieldValue;"
                   "fieldName       test;"
                   "balance         " +
                   balance +
                   ";"
                   "refiner         " +
                   refiner +
                   ";"
                   "refineInterval  1;"
                   "unrefineInterval  1;"
                   "balanceInterval  1;"
                   "lowerRefineLevel 0.01;"
                   "unrefineLevel 0.01;"
                   "nBufferLayers   1;"
                   "maxRefinement   1;"
                   "dumpLevel       true;"
                   "protectedPatches ();"
                   "nPatchesBuffers 1;");

  // Reset time
  runTime.setTime(0.0, 0);

  // Create mesh object
  IOdictionary dynamicMeshDict(IOobject("dynamicMeshDict", runTime.constant(),
                                        runTime, IOobject::NO_READ,
                                        IOobject::NO_WRITE),
                               is);
  dynamicMeshDict.regIOobject::write();
  adaptiveFvMesh mesh(IOobject("", runTime.constant(), runTime,
                               IOobject::MUST_READ, IOobject::NO_WRITE));

  CAPTURE(Pstream::myProcNo(), Pstream::nProcs(), runTime.caseName(),
          mesh.nCells(), balance, refiner);

  // Create AMR criterion field, 1 inside the refined box
  volScalarField test(IOobject("test", runTime.timeName(), mesh,
                               IOobject::NO_READ, IOobject::NO_WRITE, true),
                      mesh, dimensionedScalar("zero", dimless, 0.0));
  forAll(mesh.C(), ci) {
    const auto &center = mesh.C()[ci];
    if (center.x() >= boxBounds[0] && center.x() <= boxBounds[1] &&
        center.y() >= boxBounds[2] && center.y() <= boxBounds[3]) {
      test[ci] = 1;
    }
  }

  // One refinement step
  runTime++;
  bool changed = false;
  tryAndCatchAbortingCode([&]() { changed = mesh.update(); });
  REQUIRE(changed);

  // Writing the mesh (as Time::writeNow does) must also write the refiner's
  // own data: the dumpLevel field, and for hexRefiner the refinement history
  // and level-0 edge length that a restart needs to unrefine cells refined
  // before it. cellLevel and pointLevel are written either way, as registered
  // objects of the mesh.
  REQUIRE(mesh.write());
  const fileName timeDir = runTime.timePath();
  const fileName meshDir =
      runTime.path() / mesh.facesInstance() / polyMesh::meshSubDir;
  CAPTURE(timeDir, meshDir);
  REQUIRE(isFile(timeDir / "cellLevel"));
  if (refiner == "hexRefiner") {
    REQUIRE(isFile(meshDir / "level0Edge"));
    REQUIRE(isFile(meshDir / "refinementHistory"));
  }

  // Remove the written time directory and reset time for good mesure
  rmDir(timeDir);
  runTime.setTime(0.0, 0);
}
