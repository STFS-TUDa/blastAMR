/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2011-2021 OpenFOAM Foundation
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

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

#include "refinement.H"
#include "polyTopoChanger.H"
#include "clearCodedRedirects.H"
#include "fvMesh.H"
#include "polyAddFace.H"
#include "polyAddPoint.H"
#include "polyModifyFace.H"
#include "polyMesh.H"
#include "polyTopoChange.H"
#include "dynMeshTools.H"
#include "syncTools.H"
#include "meshTools.H"
#include "hexRef.H"
#include "hexRefRefinementHistory.H"
#include "dynMeshTools.H"
#include "mapPolyMesh.H"
#include "mapDistributePolyMesh.H"
#include "globalIndex.H"
#include "addToRunTimeSelectionTable.H"
#include "volFields.H"
#include "volFieldsFwd.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(refinement, 0);

    // Note: do not add to run-time selection table since this is abstract base
}


// * * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * //

void Foam::refinement::setInstance(const fileName& inst) const
{
    if (debug)
    {
        Pout<< FUNCTION_NAME << nl
            << "Resetting file instance of refinement data to " << inst
            << endl;
    }

    cellLevel_.instance() = inst;
    pointLevel_.instance() = inst;
    parentCells_.instance() = inst;
}


void Foam::refinement::walkFaceToMid
(
    const labelList& edgeMidPoint,
    const label cLevel,
    const label faceI,
    const label startFp,
    DynamicList<label>& faceVerts
) const
{
    // Get the face and its edges
    const face& f = mesh_.faces()[faceI];
    const labelList& fEdges = mesh_.faceEdges()[faceI];

    label fp = startFp;

    // Starting from fp store all (1 or 2) vertices until where the face
    // gets split
    while (true)
    {
        if (edgeMidPoint[fEdges[fp]] > -1)
        {
            // Edge is split, append its mid point
            faceVerts.append(edgeMidPoint[fEdges[fp]]);
        }

        fp = f.fcIndex(fp);

        if (pointLevel_[f[fp]] <= cLevel)
        {
            // Found next anchor. Already appended the split point just above
            return;
        }
        else if (pointLevel_[f[fp]] == cLevel + 1)
        {
            // Mid level, append and return
            faceVerts.append(f[fp]);

            return;
        }
        else if (pointLevel_[f[fp]] == cLevel + 2)
        {
            // Store and continue to cLevel + 1
            faceVerts.append(f[fp]);
        }
    }
}


void Foam::refinement::walkFaceFromMid
(
    const labelList& edgeMidPoint,
    const label cLevel,
    const label faceI,
    const label startFp,
    DynamicList<label>& faceVerts
) const
{
    // Get the face and its edges
    const face& f = mesh_.faces()[faceI];
    const labelList& fEdges = mesh_.faceEdges()[faceI];

    label fp = f.rcIndex(startFp);

    while (true)
    {
        if (pointLevel_[f[fp]] <= cLevel)
        {
            // Anchor point, break
            break;
        }
        else if (pointLevel_[f[fp]] == cLevel + 1)
        {
            // Mid level, append and break
            faceVerts.append(f[fp]);
            break;
        }
        // Continue to next point
        fp = f.rcIndex(fp);
    }

    // Store
    while (true)
    {
        if (edgeMidPoint[fEdges[fp]] > -1)
        {
            // Edge is split, append its mid point
            faceVerts.append(edgeMidPoint[fEdges[fp]]);
        }

        fp = f.fcIndex(fp);

        if (fp == startFp)
        {
            break;
        }
        faceVerts.append(f[fp]);
    }
}


Foam::label Foam::refinement::findMinLevel(const labelList& f) const
{
    return findMin(labelField(pointLevel_, f));
}


Foam::label Foam::refinement::findMaxLevel(const labelList& f) const
{
    return findMax(labelField(pointLevel_, f));
}


Foam::label Foam::refinement::countAnchors
(
    const labelList& f,
    const label anchorLevel
) const
{
    label nAnchors = 0;

    forAll(f, fp)
    {
        if (pointLevel_[f[fp]] <= anchorLevel)
        {
            nAnchors++;
        }
    }
    return nAnchors;
}


Foam::label Foam::refinement::faceConsistentRefinement
(
    boolList& refineCell,
    const bool maxSet
) const
{
    // Count number of cells that will be changed
    label nChanged = 0;

    // Get necessary mesh data
    const label nFaces = mesh_.nFaces();
    const label nInternalFaces = mesh_.nInternalFaces();

    const labelList& owner = mesh_.faceOwner();
    const labelList& neighbour = mesh_.faceNeighbour();

    // Loop through internal faces and check consistency
    for (label faceI = 0; faceI < nInternalFaces; ++faceI)
    {
        // Get owner and neighbour labels
        const label& own = owner[faceI];
        const label& nei = neighbour[faceI];

        // Get owner and neighbour cell levels
        // Note: If the cell is marked for refinement, the level is current
        // level + 1, otherwise it is equal to the current level
        const label ownLevel = cellLevel_[own] + refineCell.get(own);
        const label neiLevel = cellLevel_[nei] + refineCell.get(nei);

        if (ownLevel > (neiLevel + 1))
        {
            if (maxSet)
            {
                nChanged += !refineCell.get(nei) && refineCell.set(nei);
            }
            else
            {
                nChanged += refineCell.unset(own);
            }
        }
        else if (neiLevel > (ownLevel + 1))
        {
            if (maxSet)
            {
                nChanged += !refineCell.get(own) && refineCell.set(own);
            }
            else
            {
                nChanged += refineCell.unset(nei);
            }
        }
    }

    // Create owner level for boundary faces to prepare for swapping on coupled
    // boundaries
    labelList neiLevel(nFaces - nInternalFaces);
    forAll (neiLevel, i)
    {
        // Get owner of the face and update owner cell levels
        const label& own = owner[i + nInternalFaces];
        neiLevel[i] = cellLevel_[own] + refineCell.get(own);
    }

    // Swap boundary face lists (coupled boundary update)
    syncTools::swapBoundaryFaceList(mesh_, neiLevel);

    // Loop through boundary faces
    forAll (neiLevel, i)
    {
        // Get owner of the face and owner level
        const label& own = owner[i + nInternalFaces];
        const label ownLevel = cellLevel_[own] + refineCell.get(own);

        // Note: we are using more stringent 1:1 consistency across coupled
        // boundaries in order to simplify handling of edge based consistency
        // checks for parallel runs
        // Bugfix related to PLB: Check whether owner is already marked for
        // refinement. Will allow 2:1 consistency across certain processor
        // faces where we have a new processor boundary. VV, 23/Jan/2019.
        if (ownLevel > (neiLevel[i] + 1))
        {
            if (!maxSet)
            {
                nChanged += refineCell.unset(own);
            }
        }
        else if (neiLevel[i] > (ownLevel + 1))
        {
            if (maxSet)
            {
                nChanged += !refineCell.get(own) && refineCell.set(own);
            }
        }

        // Note: other possibility (that owner level is higher than neighbour
        // level) is taken into account on the other side automatically
    }

    // Return number of changed cells
    return nChanged;
}


Foam::label Foam::refinement::edgeConsistentRefinement
(
    boolList& refineCell,
    const bool maxSet
) const
{
    // Count number of cells that will be added
    label nChanged = 0;

    // Algorithm: ensure 2:1 edge consistency between all cells sharing an
    // edge by comparing each cell against the extreme level (current level,
    // +1 if marked for refinement) of all cells of the edge. Edges on
    // processor boundaries have cells on several processors, hence the sync.
    // If maxSet, cells too coarse are marked for refinement; otherwise cells
    // too fine are unmarked.

    const labelListList& meshEdgeCells = mesh_.edgeCells();

    labelList edgeLevel(mesh_.nEdges(), maxSet ? labelMin : labelMax);
    forAll (meshEdgeCells, edgeI)
    {
        for (const label cellI : meshEdgeCells[edgeI])
        {
            const label cellILevel =
                cellLevel_[cellI] + int(refineCell.get(cellI));
            edgeLevel[edgeI] =
                maxSet
              ? max(edgeLevel[edgeI], cellILevel)
              : min(edgeLevel[edgeI], cellILevel);
        }
    }

    if (maxSet)
    {
        syncTools::syncEdgeList(mesh_, edgeLevel, maxEqOp<label>(), labelMin);
    }
    else
    {
        syncTools::syncEdgeList(mesh_, edgeLevel, minEqOp<label>(), labelMax);
    }

    forAll (meshEdgeCells, edgeI)
    {
        for (const label cellI : meshEdgeCells[edgeI])
        {
            const label cellILevel =
                cellLevel_[cellI] + int(refineCell.get(cellI));

            if (maxSet && cellILevel < edgeLevel[edgeI] - 1)
            {
                nChanged += !refineCell.get(cellI) && refineCell.set(cellI);
            }
            else if (!maxSet && cellILevel > edgeLevel[edgeI] + 1)
            {
                nChanged += refineCell.unset(cellI);
            }
        }
    }

    // Return number of changed cells
    return nChanged;
}


Foam::label Foam::refinement::faceConsistentUnrefinement
(
    boolList& unrefineCell,
    const bool maxSet
) const
{
    // Count number of removed cells from unrefinement
    label nChanged = 0;

    // Get necessary mesh data
    const label nFaces = mesh_.nFaces();
    const label nInternalFaces = mesh_.nInternalFaces();

    const labelList& owner = mesh_.faceOwner();
    const labelList& neighbour = mesh_.faceNeighbour();

    // Loop through internal faces and check consistency
    for (label faceI = 0; faceI < nInternalFaces; ++faceI)
    {
        // Get owner and neighbour labels
        const label& own = owner[faceI];
        const label& nei = neighbour[faceI];

        // Get owner and neighbour cell levels
        // Note: If the cell is marked for unrefinement, the level is current
        // level - 1, otherwise it is equal to the current level
        const label ownLevel = cellLevel_[own] - unrefineCell.get(own);
        const label neiLevel = cellLevel_[nei] - unrefineCell.get(nei);

        if (ownLevel < (neiLevel - 1))
        {
            // Since was 2:1 this can only occur if own is marked for
            // unrefinement.

            if (maxSet)
            {
                nChanged += !unrefineCell.get(nei) && unrefineCell.set(nei);
            }
            else
            {
                if (!unrefineCell.get(own))
                {
                    FatalErrorInFunction
                        << "problem" << abort(FatalError);
                }

                nChanged += unrefineCell.unset(own);
            }
        }
        else if (neiLevel < (ownLevel - 1))
        {
            if (maxSet)
            {
                nChanged += !unrefineCell.get(own) && unrefineCell.set(own);
            }
            else
            {
                if (!unrefineCell.get(nei))
                {
                    FatalErrorInFunction
                        << "problem" << abort(FatalError);
                }

                nChanged += unrefineCell.unset(nei);
            }
        }
    }

    // Create owner level for boundary faces to prepare for swapping on coupled
    // boundaries
    labelList neiLevel(nFaces - nInternalFaces);
    forAll (neiLevel, i)
    {
        // Get owner of the face and update owner cell levels
        const label& own = owner[i + nInternalFaces];
        neiLevel[i] = cellLevel_[own] - unrefineCell.get(own);
    }

    // Swap boundary face lists (coupled boundary update)
    syncTools::swapBoundaryFaceList(mesh_, neiLevel);

    // Loop through boundary faces
    forAll (neiLevel, i)
    {
        // Get owner of the face and owner level
        const label& own = owner[i + nInternalFaces];
        const label ownLevel = cellLevel_[own] - unrefineCell.get(own);

        if (ownLevel < (neiLevel[i] - 1))
        {
            if (!maxSet)
            {
                if (!unrefineCell.get(own))
                {
                    FatalErrorInFunction
                        << "problem" << abort(FatalError);
                }

                nChanged += unrefineCell.unset(own);
            }
        }
        else if (neiLevel[i] < (ownLevel - 1))
        {
            if (maxSet)
            {
                if (!unrefineCell.get(own))
                {
                    FatalErrorInFunction
                        << "problem" << abort(FatalError);
                }

                nChanged += !unrefineCell.get(own) && unrefineCell.set(own);
            }
        }
    }

    // Return number of local changed
    return nChanged;
}


Foam::label Foam::refinement::edgeConsistentUnrefinement
(
    boolList& unrefineCell,
    const bool maxSet
) const
{
    // Count number of cells that will be removed
    label nChanged = 0;

    // Algorithm: ensure 2:1 edge consistency between all cells sharing an
    // edge by comparing each cell against the extreme level (current level,
    // -1 if marked for unrefinement) of all cells of the edge. Edges on
    // processor boundaries have cells on several processors, hence the sync.
    // If maxSet, cells too fine are marked for unrefinement; otherwise cells
    // too coarse are protected from unrefinement.

    const labelListList& meshEdgeCells = mesh_.edgeCells();

    labelList edgeLevel(mesh_.nEdges(), maxSet ? labelMax : labelMin);
    forAll (meshEdgeCells, edgeI)
    {
        for (const label cellI : meshEdgeCells[edgeI])
        {
            const label cellILevel =
                cellLevel_[cellI] - unrefineCell.get(cellI);
            edgeLevel[edgeI] =
                maxSet
              ? min(edgeLevel[edgeI], cellILevel)
              : max(edgeLevel[edgeI], cellILevel);
        }
    }

    if (maxSet)
    {
        syncTools::syncEdgeList(mesh_, edgeLevel, minEqOp<label>(), labelMax);
    }
    else
    {
        syncTools::syncEdgeList(mesh_, edgeLevel, maxEqOp<label>(), labelMin);
    }

    forAll (meshEdgeCells, edgeI)
    {
        for (const label cellI : meshEdgeCells[edgeI])
        {
            const label cellILevel =
                cellLevel_[cellI] - unrefineCell.get(cellI);

            if (maxSet && cellILevel > edgeLevel[edgeI] + 1)
            {
                nChanged +=
                    !unrefineCell.get(cellI) && unrefineCell.set(cellI);
            }
            else if (!maxSet && cellILevel < edgeLevel[edgeI] - 1)
            {
                if (!unrefineCell.get(cellI))
                {
                    FatalErrorInFunction
                        << "problem" << abort(FatalError);
                }

                nChanged += unrefineCell.unset(cellI);
            }
        }
    }

    // Return number of changed cells
    return nChanged;
}


Foam::label Foam::refinement::getCellClusters
(
    const labelUList& parentCells,
    labelList& clusters
)
{
    // Count up the number of clusters that have been refined atleast once
    Map<label> count;
    forAll(parentCells, ci)
    {
        const label celli = parentCells[ci];
        if (celli == -1)
        {}
        else if (!count.found(celli))
        {
            count.insert(celli, 1);
        }
        else
        {
            count[celli]++;
        }
    }

    // Create a map from the parent index to the cluster number
    Map<label> map;
    label i = 0;
    forAllConstIter(Map<label>, count, iter)
    {
        if (iter() > 1)
        {
            map.insert(iter.key(), i++);
        }
    }

    // Return the list of clusters and their children cells
    clusters.setSize(parentCells.size(), -1);
    forAll(parentCells, celli)
    {
        if (map.found(parentCells[celli]))
        {
            clusters[celli] = map[parentCells[celli]];
        }
    }
    return i;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::refinement::refinement
(
    const polyMesh& mesh,
    const dictionary& dict,
    const bool read,
    const bool hexRefinementHistory
)
:
    mesh_(mesh),
    cellLevel_
    (
        IOobject
        (
            "cellLevel",
            mesh_.facesInstance(),
            polyMesh::meshSubDir,
            mesh_,
            read ? IOobject::READ_IF_PRESENT : IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        labelList(mesh_.nCells(), 0)
    ),
    pointLevel_
    (
        IOobject
        (
            "pointLevel",
            mesh_.facesInstance(),
            polyMesh::meshSubDir,
            mesh_,
            read ? IOobject::READ_IF_PRESENT : IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        labelList(mesh_.nPoints(), 0)
    ),
    parentCells_
    (
        IOobject
        (
            "parentCells",
            mesh_.facesInstance(),
            polyMesh::meshSubDir,
            mesh_,
            read ? IOobject::READ_IF_PRESENT : IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        identity(mesh_.nCells())
    ),
    faceRemover_(mesh_, GREAT),   // Merge boundary faces wherever possible
    edgeBasedConsistency_
    (
        dict.lookupOrDefault<Switch>("edgeBasedConsistency", true)
    ),
    locationMapper_(mesh_)
{
    if (!parentCells_.headerOk())
    {
        if (hexRefinementHistory)
        {
            IOobject historyIO
            (
                "refinementHistory",
                mesh_.facesInstance(),
                polyMesh::meshSubDir,
                mesh_,
                IOobject::READ_IF_PRESENT,
                IOobject::NO_WRITE
            );

            if (historyIO.typeHeaderOk<hexRefRefinementHistory>(true))
            {
                Info<< "Reading hex refinementHistory and converting to parentCells"
                    << endl;

                // Read the hex refinement history
                hexRefRefinementHistory history(historyIO);

                // Convert to parentCells format
                // Strategy: Find the root splitCell for each cell, and use that
                // as a cluster ID. All cells from the same root get the same ID.

                const labelList& visibleCells = history.visibleCells();
                const DynamicList<hexRefRefinementHistory::splitCell8>& splitCells =
                    history.splitCells();

                // First pass: map each splitCell index to its root
                labelList splitCellRoot(splitCells.size(), -1);
                forAll(splitCells, sci)
                {
                    label rootIdx = sci;
                    label currentIdx = sci;

                    // Traverse up to find root
                    while (currentIdx >= 0 && splitCells[currentIdx].parent_ >= 0)
                    {
                        currentIdx = splitCells[currentIdx].parent_;
                        rootIdx = currentIdx;
                    }
                    splitCellRoot[sci] = rootIdx;
                }

                // Second pass: assign cluster IDs to cells
                // Use the root splitCell index directly as cluster ID
                // These IDs must be globally consistent (not processor-dependent)
                globalIndex gI(mesh_.nCells());

                forAll(parentCells_, celli)
                {
                    label splitIdx = visibleCells[celli];

                    if (splitIdx >= 0)
                    {
                        // Cell has refinement history - use root splitCell as cluster ID
                        // Use negative values to distinguish from regular cell IDs
                        // and ensure global consistency
                        label rootIdx = splitCellRoot[splitIdx];
                        parentCells_[celli] = -(rootIdx + 1);
                    }
                    else
                    {
                        // Unrefined cell - it is its own parent (use global cell ID)
                        parentCells_[celli] = gI.toGlobal(celli);
                    }
                }

                Info<< "Converted hex refinementHistory to parentCells format" << nl
                    << "  Found " << splitCells.size() << " splitCells" << nl
                    << "  Mapped to " << mesh_.nCells() << " current cells" << endl;
            }
            else
            {
                // No history found, use identity mapping
                globalIndex gI(mesh_.nCells());
                forAll(parentCells_, celli)
                {
                    parentCells_[celli] = gI.toGlobal(parentCells_[celli]);
                }
            }
        }
        else
        {
            globalIndex gI(mesh_.nCells());
            forAll(parentCells_, celli)
            {
                parentCells_[celli] = gI.toGlobal(parentCells_[celli]);
            }
        }
    }
    DebugInfo<< "Created pointLevel and cellLevel" << endl;

    // Check consistency between cellLevel and number of cells and pointLevel
    // and number of points in the mesh
    if
    (
        cellLevel_.size() != mesh_.nCells()
     || pointLevel_.size() != mesh_.nPoints()
    )
    {
        FatalErrorInFunction
            << "Restarted from inconsistent cellLevel or pointLevel files."
            << endl
            << "Number of cells in mesh: " << mesh_.nCells()
            << " does not equal size of cellLevel: " << cellLevel_.size() << nl
            << "Number of points in mesh: " << mesh_.nPoints()
            << " does not equal size of pointLevel: " << pointLevel_.size()
            << abort(FatalError);
    }
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::refinement::~refinement()
{}


// * * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * //

Foam::labelList Foam::refinement::consistentRefinement
(
    const labelList& refinementCellCandidates,
    const bool maxSet
) const
{
    if (debug)
    {
        InfoInFunction<< "Setting cells to refine" << endl;
    }

    // Create a mark-up field for cells to refine
    boolList refineCell(mesh_.nCells(), false);
    forAll(refinementCellCandidates, i)
    {
        refineCell.set(refinementCellCandidates[i], true);
    }

    // Make sure that the refinement is face consistent (2:1 consistency) and
    // point consistent (4:1 consistency) if necessary

    // Counter for additional cells to refine due to consistency in each
    // iteration and number of iterations
    label nChanged = 0;

    while (true)
    {
        // Check for 2:1 face based consistent refinement. Updates cellsToRefine
        // and returns number of cells added in this iteration
        nChanged = 0;

        if (edgeBasedConsistency_)
        {
            // Check for 4:1 edge based consistent refinement. Updates
            // cellsToRefine and returns number of cells added in this iteration
            nChanged += edgeConsistentRefinement(refineCell, maxSet);
        }
        nChanged += faceConsistentRefinement(refineCell, maxSet);;

        // Global reduction
        reduce(nChanged, sumOp<label>());

        if (nChanged == 0)
        {
            break;
        }

    }

    // Convert back to labelList.
    label nRefined = std::count(refineCell.begin(), refineCell.end(), true);

    // Collect all cells to refine in a dynamic list
    labelList newCellsToRefine(nRefined);
    nRefined = 0;

    forAll (refineCell, cellI)
    {
        if (refineCell.get(cellI))
        {
            // Cell marked for refinement, append it
            newCellsToRefine[nRefined++] = cellI;
        }
    }

    return newCellsToRefine;
}


Foam::autoPtr<Foam::mapPolyMesh> Foam::refinement::refine
(
    polyMesh& mesh,
    const labelList& cellsToRefine
)
{
    polyTopoChange meshMod(mesh);
    this->setRefinement(meshMod, cellsToRefine);
    autoPtr<mapPolyMesh> map = meshMod.changeMesh(mesh, false);
    mesh.updateMesh(map());

    if (auto* fvm = dynamic_cast<fvMesh*>(&mesh))
    {
        clearCodedRedirectsAllVol(*fvm);

        // Motion solvers cache zone point labels; rebuild them if the
        // change renumbered points
        meshTools::reinitMotionSolvers(*fvm, map());
    }

    Info<< "Refined from "
        << returnReduce(map().nOldCells(), sumOp<label>())
        << " to " << mesh_.globalData().nTotalCells() << " cells." << endl;
    return map;
}


bool Foam::refinement::unrefine
(
    polyMesh& mesh,
    const labelList& splitPointsToUnrefine
)
{
    polyTopoChange meshMod(mesh);
    this->setUnrefinement(meshMod, splitPointsToUnrefine);
    autoPtr<mapPolyMesh> map = meshMod.changeMesh(mesh, false);
    mesh.updateMesh(map());

    if (auto* fvm = dynamic_cast<fvMesh*>(&mesh))
    {
        clearCodedRedirectsAllVol(*fvm);

        // Motion solvers cache zone point labels; rebuild them if the
        // change renumbered points
        meshTools::reinitMotionSolvers(*fvm, map());
    }

    Info<< "Unrefined from "
        << returnReduce(map().nOldCells(), sumOp<label>())
        << " to " << mesh_.globalData().nTotalCells() << " cells."
        << endl;

    return true;
}

void Foam::refinement::updateMesh(const mapPolyMesh& map)
{
    if (debug)
    {
        InfoInFunction
            << "Updating cell and point levels."
            << endl;

        Pout<< "hexRef::updateMesh :"
            << " reverseCellMap:" << map.reverseCellMap().size()
            << " cellMap:" << map.cellMap().size()
            << " nCells:" << mesh_.nCells()
            << " nOldCells:" << map.nOldCells()
            << " cellLevel_:" << cellLevel_.size()
            << " reversePointMap:" << map.reversePointMap().size()
            << " pointMap:" << map.pointMap().size()
            << " nPoints:" << mesh_.nPoints()
            << " nOldPoints:" << map.nOldPoints()
            << " pointLevel_:" << pointLevel_.size()
            << endl;
    }

    // Mesh has changed topologically, we need to update cell and point levels
    // and optionally face removal object
    {
        const labelList& reverseCellMap = map.reverseCellMap();
        if (reverseCellMap.size() == cellLevel_.size())
        {
            // Assume it is after hexRef that this routine is called.
            // Just account for reordering. We cannot use cellMap since
            // then cells created from cells would get cellLevel_ of
            // cell they were created from.
            hexRef::reorder(reverseCellMap, mesh_.nCells(), -1, cellLevel_);
        }
        else
        {
            // Map cellLevel data only. parentCells is handled in the
            // always-executed block below to avoid mismatched MPI
            // collectives (gMax) when not all processors enter this branch.
            const labelList& cellMap = map.cellMap();

            labelList newCellLevel(cellMap.size());
            forAll(cellMap, newCelli)
            {
                label oldCelli = cellMap[newCelli];

                if (oldCelli == -1)
                {
                    newCellLevel[newCelli] = -1;
                }
                else
                {
                    newCellLevel[newCelli] = cellLevel_[oldCelli];
                }
            }
            cellLevel_.transfer(newCellLevel);
        }

        // Update the parent cells
        {
            // Map data
            const labelList& cellMap = map.cellMap();

            label newParentIndex = gMax(parentCells_)+1;

            labelList newParentCells(cellMap.size(), -1);
            forAll(cellMap, newCelli)
            {
                label oldCelli = cellMap[newCelli];

                if (oldCelli == -1)
                {
                    newParentCells[newCelli] = newParentIndex++;
                }
                else
                {
                    newParentCells[newCelli] = parentCells_[oldCelli];
                }
            }
            parentCells_.transfer(newParentCells);
        }

        const labelList& reversePointMap = map.reversePointMap();
        if (reversePointMap.size() == pointLevel_.size())
        {
            // Assume it is after hexRef that this routine is called.
            hexRef::reorder(reversePointMap, mesh_.nPoints(), -1,  pointLevel_);
        }
        else
        {
            // Map data
            const labelList& pointMap = map.pointMap();

            labelList newPointLevel(pointMap.size());

            forAll(pointMap, newPointi)
            {
                label oldPointi = pointMap[newPointi];

                if (oldPointi == -1)
                {
                    FatalErrorInFunction
                       << "Problem : point " << newPointi
                       << " at " << mesh_.points()[newPointi]
                       << " does not originate from another point"
                       << " (i.e. is inflated)." << nl
                       << "Hence we cannot determine the new pointLevel"
                       << " for it." << abort(FatalError);
                    newPointLevel[newPointi] = -1;
                }
                else
                {
                    newPointLevel[newPointi] = pointLevel_[oldPointi];
                }
            }
            pointLevel_.transfer(newPointLevel);
        }
    }

    // Update face remover
    faceRemover_.updateMesh(map);

    // Mark files as changed
    setInstance(mesh_.facesInstance());
}


void Foam::refinement::distribute(const mapDistributePolyMesh& map)
{
    if (debug)
    {
        InfoInFunction
            << "Distributing cell and point levels."
            << endl;
    }

    // Update cell level
    map.distributeCellData(cellLevel_);

    // Update pointlevel
    map.distributePointData(pointLevel_);

    // Distribute the parent cells;
    map.distributeCellData(parentCells_);

    // Update face removal engine
    faceRemover_.distribute(map);

    // Mark files as changed
    setInstance(mesh_.facesInstance());
}


void Foam::refinement::add
(
    const polyMesh& mesh,
    const labelUList& parentCells,
    boolList& blockedFace,
    PtrList<labelList>& specifiedProcessorFaces,
    labelList& specifiedProcessor,
    List<labelPair>& explicitConnections
)
{
    blockedFace.setSize(mesh.nFaces(), true);

    // Find common parent for all cells
    labelList cellToCluster;
    getCellClusters(parentCells, cellToCluster);

    // Unblock all faces inbetween same cluster
    label nUnblocked = 0;

    forAll(mesh.faceNeighbour(), faceI)
    {
        label ownCluster = cellToCluster[mesh.faceOwner()[faceI]];
        label neiCluster = cellToCluster[mesh.faceNeighbour()[faceI]];

        if (ownCluster != -1 && ownCluster == neiCluster)
        {
            if (blockedFace[faceI])
            {
                blockedFace[faceI] = false;
                nUnblocked++;
            }
        }
    }

    if (debug)
    {
        reduce(nUnblocked, sumOp<label>());
        Info<< typeName << " : unblocked " << nUnblocked << " faces" << endl;
    }

    syncTools::syncFaceList(mesh, blockedFace, andEqOp<bool>());
}


void Foam::refinement::apply
(
    const polyMesh& mesh,
    const labelUList& parentCells,
    const boolList& blockedFace,
    const PtrList<labelList>& specifiedProcessorFaces,
    const labelList& specifiedProcessor,
    const List<labelPair>& explicitConnections,
    labelList& decomposition
)
{
    // Find common parent for all cells
    labelList cellToCluster;
    label nClusters = getCellClusters(parentCells, cellToCluster);

    // Unblock all faces inbetween same cluster
    labelList clusterToProc(nClusters, -1);

    label nChanged = 0;

    forAll(mesh.faceNeighbour(), faceI)
    {
        label own = mesh.faceOwner()[faceI];
        label nei = mesh.faceNeighbour()[faceI];

        label ownCluster = cellToCluster[own];
        label neiCluster = cellToCluster[nei];

        if (ownCluster != -1 && ownCluster == neiCluster)
        {
            if (clusterToProc[ownCluster] == -1)
            {
                clusterToProc[ownCluster] = decomposition[own];
            }

            if (decomposition[own] != clusterToProc[ownCluster])
            {
                decomposition[own] = clusterToProc[ownCluster];
                nChanged++;
            }
            if (decomposition[nei] != clusterToProc[ownCluster])
            {
                decomposition[nei] = clusterToProc[ownCluster];
                nChanged++;
            }
        }
    }

    if (debug)
    {
        reduce(nChanged, sumOp<label>());
        Info<< typeName << ": changed decomposition on " << nChanged
            << " cells" << endl;
    }
}


bool Foam::refinement::write() const
{
    // Mark files as changed
    setInstance(mesh_.facesInstance());

    // Write necessary data before writing dictionary
    return cellLevel_.write() && pointLevel_.write();
}


// ************************************************************************* //
