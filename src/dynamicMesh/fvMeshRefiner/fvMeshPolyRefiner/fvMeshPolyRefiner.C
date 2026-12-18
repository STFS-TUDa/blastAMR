/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2022
     \\/     M anipulation  | Synthetik Applied Technologies
-------------------------------------------------------------------------------
License
    This file is a derivative work of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "IOobject.H"
#include "dimensionedScalarFwd.H"
#include "fvMeshPolyRefiner.H"
#include "cloudSupport.H"
#include "polyTopoChange.H"
#include "prismatic2DRefinement.H"
#include "polyhedralRefinement.H"
#include "polyRefinementConstraint.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(fvMeshPolyRefiner, 0);
    addToRunTimeSelectionTable(fvMeshRefiner, fvMeshPolyRefiner, fvMesh);
    addToRunTimeSelectionTable(fvMeshRefiner, fvMeshPolyRefiner, dictionary);
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

Foam::labelList Foam::fvMeshPolyRefiner::selectUnrefinePoints
(
    const scalar unrefineLevel,
    const boolList& markedCell,
    const scalarField& pFld
) const
{
    DynamicList<label> candidates(mesh_.nPoints());
    forAll(mesh_.points(), pointI)
    {
        if (pFld[pointI] < unrefineLevel)
        {
            // Check that all cells are not marked
            const labelList& pCells = mesh_.pointCells()[pointI];

            bool hasMarked = false;

            forAll(pCells, pCelli)
            {
                if (markedCell[pCells[pCelli]])
                {
                    hasMarked = true;
                    break;
                }
            }

            if (!hasMarked)
            {
                candidates.append(pointI);
            }
        }
    }

    // Guarantee 2:1 refinement after refinement
    labelList consistentSet
    (
        refiner_->consistentUnrefinement
        (
            candidates.shrink(),
            false               // Add to set to guarantee 2:1
        )
    );

    Info<< "Selected " << returnReduce(consistentSet.size(), sumOp<label>())
        << " points to split " << mesh_.globalData().nTotalPoints()
        << "." << endl;

    return consistentSet;
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::fvMeshPolyRefiner::fvMeshPolyRefiner(fvMesh& mesh)
:
    fvMeshRefiner(mesh),

    refiner_(nullptr),

    baseCellLevel_
    (
        IOobject
        (
            "baseCellLevel",
            mesh_.facesInstance(),
            polyMesh::meshSubDir,
            mesh_,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        labelList(mesh_.nCells(), 0)
    ),
    basePointLevel_
    (
        IOobject
        (
            "basePointLevel",
            mesh_.facesInstance(),
            polyMesh::meshSubDir,
            mesh_,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        labelList(mesh_.nPoints(), 0)
    )
{
    // Added refinement history decomposition constraint to keep all
    // cells with the same parent together
    {
        dictionary refinementHistoryDict;
        refinementHistoryDict.add
        (
            "type",
            polyRefinementConstraint::typeName
        );
        balancer_.addConstraint("refinementHistory", refinementHistoryDict);
    }

    // Get number of valid geometric dimensions
    const label nGeometricDirs = mesh_.nGeometricD();

    switch(nGeometricDirs)
    {
        case 3:
            // Add the polyhedralRefinement engine for
            // 3D isotropic refinement
            Info<< "3D case detected. "
                << "Adding polyhedralRefinement topology modifier" << endl;
            refiner_.set
            (
                new polyhedralRefinement
                (
                    mesh,
                    dict_
                )
            );
            break;

        case 2:
            // Add the prismatic2DRefinement engine for
            // 2D isotropic refinement
            Info<< "2D case detected. "
                << "Adding prismatic2DRefinement topology modifier" << endl;
            refiner_.set
            (
                new prismatic2DRefinement
                (
                    mesh,
                    dict_
                )
            );
            break;

        case 1:
            FatalErrorInFunction
                << "1D case detected. No valid refinement strategy is"
                <<  " available for 1D cases."
                << abort(FatalError);
            break;

        default:
            FatalErrorInFunction
                << "Invalid number of geometric meshes detected: "
                << nGeometricDirs
                << nl << "It appears that this mesh is neither 1D, 2D or 3D."
                << abort(FatalError);

    }

    Info<< "Base cell levels for unrefinement floor."
        << " Min: " << gMin(baseCellLevel_)
        << " Max: " << gMax(baseCellLevel_)
        << endl;
}


Foam::fvMeshPolyRefiner::fvMeshPolyRefiner
(
    fvMesh& mesh,
    const dictionary& dict,
    const bool force,
    const bool read
)
:
    fvMeshRefiner(mesh, dict, force, read),

    refiner_(nullptr),

    baseCellLevel_
    (
        IOobject
        (
            "baseCellLevel",
            mesh_.facesInstance(),
            polyMesh::meshSubDir,
            mesh_,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        labelList(mesh_.nCells(), 0)
    ),
    basePointLevel_
    (
        IOobject
        (
            "basePointLevel",
            mesh_.facesInstance(),
            polyMesh::meshSubDir,
            mesh_,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        labelList(mesh_.nPoints(), 0)
    )
{
    // Added refinement history decomposition constraint to keep all
    // cells with the same parent together
    {
        dictionary refinementHistoryDict("refinementHistory");
        refinementHistoryDict.add
        (
            "type",
            polyRefinementConstraint::typeName
        );
        balancer_.addConstraint("refinementHistory", refinementHistoryDict);
    }

    readDict(dict);

    bool hexRefinementHistory =
        dict.lookupOrDefault<bool>("hexRefinementHistory", false);
    if (hexRefinementHistory)
    {
        Info<< "hexRefinementHistory enabled: will read hex mesh refinement "
            << "data if present" << endl;
    }

    // Get number of valid geometric dimensions
    const label nGeometricDirs = mesh_.nGeometricD();

    switch(nGeometricDirs)
    {
        case 3:
            // Add the polyhedralRefinement engine for
            // 3D isotropic refinement
            Info<< "3D case detected. "
                << "Adding polyhedralRefinement topology modifier" << endl;
            refiner_.set
            (
                new polyhedralRefinement
                (
                    mesh,
                    dict_,
                    read,
                    hexRefinementHistory
                )
            );
            break;

        case 2:
            // Add the prismatic2DRefinement engine for
            // 2D isotropic refinement
            Info<< "2D case detected. "
                << "Adding prismatic2DRefinement topology modifier" << endl;
            refiner_.set
            (
                new prismatic2DRefinement
                (
                    mesh,
                    dict_,
                    read,
                    hexRefinementHistory
                )
            );
            break;

        case 1:
            FatalErrorInFunction
                << "1D case detected. No valid refinement strategy is"
                <<  " available for 1D cases."
                << abort(FatalError);
            break;

        default:
            FatalErrorInFunction
                << "Invalid number of geometric meshes detected: "
                << nGeometricDirs
                << nl << "It appears that this mesh is neither 1D, 2D or 3D."
                << abort(FatalError);

    }

    Info<< "Base cell levels for unrefinement floor."
        << " Min: " << gMin(baseCellLevel_)
        << " Max: " << gMax(baseCellLevel_)
        << endl;
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::fvMeshPolyRefiner::~fvMeshPolyRefiner()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::fvMeshPolyRefiner::readDict(const dictionary& dict)
{
    fvMeshRefiner::readDict(dict);

    // Check whether the number of Refinement buffer layers is smaller than
    // 3 for 2D cases. Called on every refinement: warn once, raise always
    static bool hasWarnedRefine = false;
    if (nRefinementBufferLayers_ < 3 && mesh_.nGeometricD() == 2)
    {
        if (!hasWarnedRefine)
        {
            hasWarnedRefine = true;
            WarningInFunction
                << "Using " << nRefinementBufferLayers_
                << " refinement buffer layers" << nl
                << "Make sure that the number of refinement buffer layers is "
                << "at least 3 in order to avoid problems with edge level "
                << "in 2 dimensional cases"
                << endl;
        }
        nRefinementBufferLayers_ = 3;
    }

    // Check whether the number of unrefinement buffer layers is smaller than
    // number of refinement buffer layers + 2
    static bool hasWarnedUnrefine = false;
    if (nUnrefinementBufferLayers_ < 2)
    {
        if (!hasWarnedUnrefine)
        {
            hasWarnedUnrefine = true;
            WarningInFunction
                << "Using " << nUnrefinementBufferLayers_
                << " unrefinement buffer layers" << nl
                << "Make sure that the number of unrefinement buffer layers "
                << "is at least 2 in order to avoid problems with edge level "
                << "inconsistency when refinement and unrefinement are "
                << "performed in same iteration."
                << endl;
        }
        nUnrefinementBufferLayers_ = 2;
    }
}


bool Foam::fvMeshPolyRefiner::refine
(
    const scalarField& error,
    const labelList& maxCellLevel,
    const scalar lowerRefineLevel,
    const scalar upperRefineLevel,
    const scalar unrefineLevel
)
{
    readDict(this->dict_);
    bool hasChanged = false;

    if (preUpdate())
    {
        // Handle refinementHistory cellZone on first timestep
        if (protectRefinementHistory_)
        {
            const cellZoneMesh& cellZones = mesh_.cellZones();
            label zoneID = cellZones.findZoneID("refinementHistory");

            if (zoneID == -1)
            {
                // Zone doesn't exist, create it with cells that have cellLevel > 0
                const labelList& cellLevels = refiner_->cellLevel();
                DynamicList<label> zoneCells(mesh_.nCells());

                forAll(cellLevels, celli)
                {
                    if (cellLevels[celli] > 0)
                    {
                        zoneCells.append(celli);
                    }
                }

                if (zoneCells.size() > 0)
                {
                    Info<< "protectRefinementHistory: Creating refinementHistory cellZone with "
                        << returnReduce(zoneCells.size(), sumOp<label>())
                        << " cells" << endl;

                    cellZoneMesh& czm = const_cast<cellZoneMesh&>(cellZones);
                    czm.append
                    (
                        new cellZone
                        (
                            "refinementHistory",
                            zoneCells,
                            czm.size(),
                            czm
                        )
                    );
                }
            }
            else
            {
                Info<< "protectRefinementHistory: Found existing refinementHistory cellZone with "
                    << returnReduce(cellZones[zoneID].size(), sumOp<label>())
                    << " cells" << endl;
            }
        }

        // Cells marked for refinement or otherwise protected from unrefinement.
        boolList refineCell(mesh_.nCells());

        if (canRefine(true))
        {
            labelList maxRefinement(maxCellLevel);
            setMaxCellLevel(maxRefinement);

            // Determine candidates for refinement (looking at field only)
            selectRefineCandidates
            (
                lowerRefineLevel,
                upperRefineLevel,
                error,
                refineCell
            );

            // Extend with a buffer layer to refine neighbour cells
            for (label i = 0; i < nRefinementBufferLayers_; i++)
            {
                extendMarkedCells(refineCell, maxRefinement, i == 0, force_);
            }

            forAll(protectedPatches_, patchi)
            {
                const polyPatch& p =
                    mesh_.boundaryMesh()[protectedPatches_[patchi]];
                forAll(p.faceCells(), facei)
                {
                    label own = mesh_.faceOwner()[facei + p.start()];
                    refineCell.set(own, false);
                }
            }

            // Select subset of candidates. Take into account max allowable
            // cells, refinement level, protected cells.
            labelList cellsToRefine
            (
                refiner_->consistentRefinement
                (
                    selectRefineCells
                    (
                        maxCells_,
                        maxRefinement,
                        refineCell
                    ),
                    true
                )
            );

            // Splitting cells next to sliver-like cells can invert their
            // face pyramids: leave such cells unrefined, and with them the
            // cells whose refinement needed them for 2:1 consistency
            if (isA<polyhedralRefinement>(refiner_()))
            {
                label nUnsafe = 0;
                while (true)
                {
                    const labelList unsafe(unsafeSplits(cellsToRefine));
                    const label nNew =
                        returnReduce(unsafe.size(), sumOp<label>());
                    if (nNew == 0)
                    {
                        break;
                    }
                    nUnsafe += nNew;

                    boolList keep(mesh_.nCells(), false);
                    UIndirectList<bool>(keep, cellsToRefine) = true;
                    UIndirectList<bool>(keep, unsafe) = false;
                    cellsToRefine =
                        refiner_->consistentRefinement
                        (
                            findIndices(keep, true),
                            false
                        );
                }
                if (nUnsafe > 0)
                {
                    Info<< "Left " << nUnsafe << " cells unrefined: splitting"
                        << " them would invert a face pyramid" << endl;
                }
            }

            label nCellsToRefine = returnReduce
            (
                cellsToRefine.size(), sumOp<label>()
            );

            Info<< "Selected "
                << nCellsToRefine
                << " cells for refinement out of "
                << mesh_.globalData().nTotalCells()
                << "." << endl;

            if (nCellsToRefine > 0)
            {
                isRefining_ = true;
                autoPtr<mapPolyMesh> map = refiner_->refine
                (
                    mesh_,
                    cellsToRefine
                );

                // Update refineCell. Note that some of the marked ones have
                // not been refined due to constraints.
                {
                    const labelList& cellMap = map().cellMap();
                    const labelList& reverseCellMap = map().reverseCellMap();

                    // Create new refineCell
                    boolList newRefineCell(cellMap.size());

                    forAll(cellMap, celli)
                    {
                        label oldCelli = cellMap[celli];

                        if (oldCelli < 0)
                        {
                            newRefineCell.set(celli, true);
                        }
                        else if (reverseCellMap[oldCelli] != celli)
                        {
                            newRefineCell.set(celli, true);
                        }
                        else
                        {
                            newRefineCell.set(celli, refineCell.get(oldCelli));
                        }
                    }
                    refineCell.transfer(newRefineCell);
                }

                // Remap baseCellLevel_
                if (baseCellLevel_.size())
                {
                    const labelList& cellMap = map().cellMap();
                    labelList newBaseCellLevel(mesh_.nCells(), 0);
                    forAll(newBaseCellLevel, celli)
                    {
                        label oldCelli = cellMap[celli];
                        if (oldCelli >= 0)
                        {
                            newBaseCellLevel[celli] =
                                baseCellLevel_[oldCelli];
                        }
                    }
                    baseCellLevel_.transfer(newBaseCellLevel);
                }

                // Remap basePointLevel_
                if (basePointLevel_.size())
                {
                    const labelList& pointMap = map().pointMap();
                    labelList newBasePointLevel(mesh_.nPoints(), 0);
                    forAll(newBasePointLevel, pointi)
                    {
                        label oldPointi = pointMap[pointi];
                        if
                        (
                            oldPointi >= 0
                         && oldPointi < basePointLevel_.size()
                        )
                        {
                            newBasePointLevel[pointi] =
                                basePointLevel_[oldPointi];
                        }
                    }
                    basePointLevel_.transfer(newBasePointLevel);
                }

                hasChanged = true;
                isRefining_ = false;
            }
        }

        if (canUnrefine(true))
        {
            // Extend with a buffer layer to not unrefine neighbour cells
            for (label i = 0; i < nUnrefinementBufferLayers_; i++)
            {
                extendMarkedCellsAcrossPoints(refineCell);
            }

            forAll(protectedPatches_, patchi)
            {
                const polyPatch& p =
                    mesh_.boundaryMesh()[protectedPatches_[patchi]];
                forAll(p.faceCells(), facei)
                {
                    label own = mesh_.faceOwner()[facei + p.start()];
                    refineCell.set(own, true);
                }
            }

            // Protect cells in refinementHistory zone from unrefinement
            if (protectRefinementHistory_)
            {
                const cellZoneMesh& cellZones = mesh_.cellZones();
                label zoneID = cellZones.findZoneID("refinementHistory");

                if (zoneID != -1)
                {
                    const cellZone& zone = cellZones[zoneID];
                    forAll(zone, i)
                    {
                        refineCell.set(zone[i], true);
                    }
                }
            }

            // Prevent unrefinement below initial mesh (e.g. SHM) level
            {
                const labelList& curLevel = refiner_->cellLevel();
                forAll(curLevel, celli)
                {
                    if (curLevel[celli] <= baseCellLevel_[celli])
                    {
                        refineCell.set(celli, true);
                    }
                }
            }

            // Select unrefineable points that are not marked in refineCell
            labelList pointsToUnrefine
            (
                selectUnrefinePoints
                (
                    unrefineLevel,
                    refineCell,
                    maxCellField(error)
                )
            );

            label nSplitPoints = returnReduce
            (
                pointsToUnrefine.size(),
                sumOp<label>()
            );

            reduce(hasChanged, orOp<bool>());
            // Merging children next to cells that stay refined can invert a
            // face pyramid of the merged cell
            if (nSplitPoints > 0 && isA<polyhedralRefinement>(refiner_()))
            {
                const labelList unsafe(unsafeMerges(pointsToUnrefine));
                const label nUnsafe =
                    returnReduce(unsafe.size(), sumOp<label>());
                if (nUnsafe > 0)
                {
                    boolList keep(mesh_.nPoints(), false);
                    UIndirectList<bool>(keep, pointsToUnrefine) = true;
                    UIndirectList<bool>(keep, unsafe) = false;
                    pointsToUnrefine = findIndices(keep, true);
                    nSplitPoints -= nUnsafe;
                    Info<< "Left " << nUnsafe << " split points refined:"
                        << " merging their cells would invert a face pyramid"
                        << endl;
                }
            }

            if (nSplitPoints > 0)
            {
                // Refinement above remapped the clouds already
                cloudSupport::storeGlobalPositions(mesh_);
                isUnrefining_ = true;
                hasChanged = refiner_->unrefine
                (
                    mesh_,
                    pointsToUnrefine
                ) || hasChanged;
                isUnrefining_ = false;
            }
        }

        reduce(hasChanged, orOp<bool>());
        // Note: balance() is now called independently in adaptiveFvMesh::update()
        // to allow balanceInterval to differ from refineInterval
        mesh_.topoChanging(hasChanged);

        if (hasChanged)
        {
            // Reset moving flag (if any). If not using inflation we'll not
            // move, if are using inflation any follow on movePoints will set
            // it.
            mesh_.moving(false);
            mesh_.setInstance(mesh_.time().timeName());
        }
    }

    return hasChanged;
}

void Foam::fvMeshPolyRefiner::updateMesh(const mapPolyMesh& mpm)
{
    fvMeshRefiner::updateMesh(mpm);

    // Refinement data and base levels are moved by distribute when balancing
    if (isBalancing_)
    {
        return;
    }

    refiner_->updateMesh(mpm);

    // Remap baseCellLevel_ on topology change
    if (baseCellLevel_.size() && mpm.cellMap().size())
    {
        const labelList& cellMap = mpm.cellMap();
        labelList newBaseCellLevel(mesh_.nCells(), 0);
        forAll(newBaseCellLevel, celli)
        {
            label oldCelli = cellMap[celli];
            if (oldCelli >= 0 && oldCelli < baseCellLevel_.size())
            {
                newBaseCellLevel[celli] = baseCellLevel_[oldCelli];
            }
        }
        baseCellLevel_.transfer(newBaseCellLevel);
    }

    // Remap basePointLevel_ on topology change
    if (basePointLevel_.size() && mpm.pointMap().size())
    {
        const labelList& pointMap = mpm.pointMap();
        labelList newBasePointLevel(mesh_.nPoints(), 0);
        forAll(newBasePointLevel, pointi)
        {
            label oldPointi = pointMap[pointi];
            if (oldPointi >= 0 && oldPointi < basePointLevel_.size())
            {
                newBasePointLevel[pointi] = basePointLevel_[oldPointi];
            }
        }
        basePointLevel_.transfer(newBasePointLevel);
    }

    // Written with the mesh they belong to, never into its initial instance
    baseCellLevel_.instance() = mesh_.facesInstance();
    basePointLevel_.instance() = mesh_.facesInstance();
}


void Foam::fvMeshPolyRefiner::distribute(const mapDistributePolyMesh& map)
{
    fvMeshRefiner::distribute(map);
    refiner_->distribute(map);

    // Distribute base levels across processors
    if (baseCellLevel_.size())
    {
        map.distributeCellData(baseCellLevel_);
    }
    if (basePointLevel_.size())
    {
        map.distributePointData(basePointLevel_);
    }

    // Written with the mesh they belong to, never into its initial instance
    baseCellLevel_.instance() = mesh_.facesInstance();
    basePointLevel_.instance() = mesh_.facesInstance();
}


bool Foam::fvMeshPolyRefiner::writeObject
(
    IOstream::streamFormat fmt,
    IOstream::versionNumber ver,
    IOstream::compressionType cmp,
    const bool write
) const
{
    if (debug && mesh_.time().timeIndex() != 0 && write)
    {
        volScalarField clusters
        (
            volScalarField::New
            (
                "clusters",
                mesh_,
                dimensionedScalar(dimless, 0)
            )
        );
        // labelList cellClusters;
        // refiner_->getCellClusters(cellClusters);
        forAll(clusters, celli)
        {
            clusters[celli] = refiner_->parentCells()[celli];
            // clusters[celli] = cellClusters[celli];
        }
        clusters.write();
    }
    return
        fvMeshRefiner::writeObject(fmt, ver, cmp, write)
     && refiner_->write();
}


// ************************************************************************* //
