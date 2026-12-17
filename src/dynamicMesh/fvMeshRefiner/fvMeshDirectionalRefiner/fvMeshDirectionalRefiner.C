/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2014 Tyler Voskuilen
     \\/     M anipulation  |
-------------------------------------------------------------------------------
21-05-2020 Synthetik Applied Technologies: |    Modified original
                            dynamicRefineBalanceBlastFvMesh class
                            to be more appilcable to compressible flows.
                            Improved compatibility with snappyHexMesh.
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

#include "fvMeshDirectionalRefiner.H"
//#include "RefineBalanceMeshObject.H"
#include "newRefinementIterator.H"
#include "hexRef.H"
#include "hexMatcher.H"
#include "faceIOList.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(fvMeshDirectionalRefiner, 0);
    addToRunTimeSelectionTable(fvMeshRefiner, fvMeshDirectionalRefiner, fvMesh);
    addToRunTimeSelectionTable(fvMeshRefiner, fvMeshDirectionalRefiner, dictionary);
}


void Foam::fvMeshDirectionalRefiner::addCells
(
    const Map<label>& splitMap,
    List<refineCell>& refCells
)
{
    label newRefI = refCells.size();

    label oldSize = refCells.size();

    refCells.setSize(newRefI + splitMap.size());

    for (label refI = 0; refI < oldSize; refI++)
    {
        const refineCell& refCell = refCells[refI];

        Map<label>::const_iterator iter = splitMap.find(refCell.cellNo());

        if (iter == splitMap.end())
        {
            FatalErrorInFunction
                << "Problem : cannot find added cell for cell "
                << refCell.cellNo() << abort(FatalError);
        }

        refCells[newRefI++] = refineCell(iter(), refCell.direction());
    }
}


void Foam::fvMeshDirectionalRefiner::update
(
    const Map<label>& splitMap,
    vectorField& field
)
{
    field.setSize(field.size() + splitMap.size());

    forAllConstIter(Map<label>, splitMap, iter)
    {
        field[iter()] = field[iter.key()];
    }
}


void Foam::fvMeshDirectionalRefiner::addCells
(
    const Map<label>& splitMap,
    labelList& labels
)
{
    label newCelli = labels.size();

    labels.setSize(labels.size() + splitMap.size());

    forAllConstIter(Map<label>, splitMap, iter)
    {
        labels[newCelli++] = iter();
    }
}

Foam::vector Foam::fvMeshDirectionalRefiner::getDirection(const word& d)
{
    if (d == "x")
    {
        return vector(1, 0, 0);
    }
    else if (d == "y")
    {
        return vector(0, 1, 0);
    }
    else if (d == "z")
    {
        return vector(0, 0, 1);
    }
    else
    {
        FatalErrorInFunction
            << "Unknown direction " << d << ". Valid direction are x, y, or z" << endl
            << abort(FatalError);
    }
    return vector::zero;
}


// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //


void Foam::fvMeshDirectionalRefiner::addCells
(
    const Map<label>& splitMap,
    labelListList& addedCells
)
{
    // Construct inverse addressing: from new to original cell.
    labelList origCell(mesh_.nCells(), -1);

    forAll(addedCells, celli)
    {
        const labelList& added = addedCells[celli];

        forAll(added, i)
        {
            label slave = added[i];

            if (origCell[slave] == -1)
            {
                origCell[slave] = celli;
            }
            else if (origCell[slave] != celli)
            {
                FatalErrorInFunction
                    << "Added cell " << slave << " has two different masters:"
                    << origCell[slave] << " , " << celli
                    << abort(FatalError);
            }
        }
    }


    forAllConstIter(Map<label>, splitMap, iter)
    {
        label masterI = iter.key();
        label newCelli = iter();

        while (origCell[masterI] != -1 && origCell[masterI] != masterI)
        {
            masterI = origCell[masterI];
        }

        if (masterI >= addedCells.size())
        {
            FatalErrorInFunction
                << "Map of added cells contains master cell " << masterI
                << " which is not a valid cell number" << endl
                << "This means that the mesh is not consistent with the"
                << " done refinement" << endl
                << "newCell:" << newCelli << abort(FatalError);
        }

        labelList& added = addedCells[masterI];

        if (added.empty())
        {
            added.setSize(2);
            added[0] = masterI;
            added[1] = newCelli;
        }
        else if (findIndex(added, newCelli) == -1)
        {
            label sz = added.size();
            added.setSize(sz + 1);
            added[sz] = newCelli;
        }
    }
}


Foam::labelListList Foam::fvMeshDirectionalRefiner::refineDirections
(
    List<vectorField>& cellDirections,
    List<labelList>& cellsToRefine
)
{
    labelListList addedCells(mesh_.nCells());

    // Iterator
    newRefinementIterator refiner(mesh_, cutter_(), cellWalker_());

    forAll(cellDirections, dirI)
    {
        if (debug)
        {
            Pout<< "multiDirRefinement : Refining " << cellsToRefine[dirI].size()
                << " cells in direction " << dirI << endl
                << endl;
        }

        const vectorField& dirField = cellDirections[dirI];

        // Combine cell to be cut with direction to cut in.
        // If dirField is only one element use this for all cells.

        List<refineCell> refCells(cellsToRefine[dirI].size());

        if (dirField.size() == 1)
        {
            // Uniform directions.
            if (debug)
            {
                Pout<< "fvMeshDirectionalRefiner : Uniform refinement:"
                    << dirField[0] << endl;
            }

            forAll(refCells, refI)
            {
                label celli = cellsToRefine[dirI][refI];

                refCells[refI] = refineCell(celli, dirField[0]);
            }
        }
        else
        {
            // Non uniform directions.
            forAll(refCells, refI)
            {
                const label celli = cellsToRefine[dirI][refI];

                refCells[refI] = refineCell(celli, dirField[refI]);
            }
        }

        // Do refine mesh (multiple iterations). Remember added cells.
        Map<label> splitMap = refiner.setRefinement(refCells);

        // Update overall map of added cells
        addCells(splitMap, addedCells);

        // Add added cells to list of cells to refine in next iteration
        addCells(splitMap, cellsToRefine[dirI]);

        // Update refinement direction for added cells.
        if (dirField.size() != 1)
        {
            forAll(cellDirections, i)
            {
                update(splitMap, cellDirections[i]);
            }
        }

        if (debug)
        {
            Pout<< "fvMeshDirectionalRefiner : Done refining direction " << dirI
                << " resulting in " << cellsToRefine[dirI].size() << " cells" << nl
                << endl;
        }
    }
    return addedCells;
}


Foam::labelListList
Foam::fvMeshDirectionalRefiner::refine(const labelList& origCellsToRefine)
{
    List<labelList> cellsToRefine(1, origCellsToRefine);
    List<vectorField> cellDirections(1, vectorField(1, refinementDirection_));

    return refineDirections(cellDirections, cellsToRefine);
}


void Foam::fvMeshDirectionalRefiner::checkParallelSupport() const
{
    if (!Pstream::parRun())
    {
        return;
    }

    label nNonHex = 0;
    if (returnReduce(max(cellLevel_), maxOp<label>()) == 0)
    {
        hexMatcher hex;
        for (label celli = 0; celli < mesh_.nCells(); celli++)
        {
            if (!hex.isA(mesh_, celli))
            {
                nNonHex++;
            }
        }
    }
    else
    {
        // Refinement leaves hexes with split faces: check the mesh the run
        // started from, where a hex is six quads on eight points
        auto io = [&](const word& name)
        {
            return IOobject
            (
                name,
                mesh_.time().constant(),
                mesh_.dbDir()/polyMesh::meshSubDir,
                mesh_.time(),
                IOobject::MUST_READ,
                IOobject::NO_WRITE,
                IOobject::NO_REGISTER
            );
        };
        const faceCompactIOList faces(io("faces"));
        const labelIOList owner(io("owner"));
        const labelIOList neighbour(io("neighbour"));

        const label nCells =
            max(max(owner), neighbour.empty() ? -1 : max(neighbour)) + 1;
        labelList nFaces(nCells, 0);
        List<labelHashSet> cellPoints(nCells);
        labelList nQuads(nCells, 0);
        forAll(faces, facei)
        {
            const bool quad = faces[facei].size() == 4;
            for
            (
                const label celli
              : {owner[facei], facei < neighbour.size() ? neighbour[facei] : -1}
            )
            {
                if (celli < 0)
                {
                    continue;
                }
                nFaces[celli]++;
                nQuads[celli] += quad;
                cellPoints[celli].insert(faces[facei]);
            }
        }
        forAll(nFaces, celli)
        {
            if
            (
                nFaces[celli] != 6
             || nQuads[celli] != 6
             || cellPoints[celli].size() != 8
            )
            {
                nNonHex++;
            }
        }
    }

    reduce(nNonHex, sumOp<label>());
    if (nNonHex)
    {
        FatalErrorInFunction
            << "directionalRefiner runs in parallel on hex meshes only: "
            << nNonHex << " cells of the initial mesh are not hexes"
            << exit(FatalError);
    }
}


void Foam::fvMeshDirectionalRefiner::updatePointLevel()
{
    pointLevel_.resize(mesh_.nPoints());
    forAll(pointLevel_, pointi)
    {
        label newPointLevel = 0;
        for (const label celli : mesh_.pointCells()[pointi])
        {
            newPointLevel = max(newPointLevel, cellLevel_[celli]);
        }
        pointLevel_[pointi] = newPointLevel;
    }

    cellLevel_.instance() = mesh_.facesInstance();
    pointLevel_.instance() = mesh_.facesInstance();
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::fvMeshDirectionalRefiner::fvMeshDirectionalRefiner(fvMesh& mesh)
:
    fvMeshRefiner(mesh),

    cellLevel_
    (
        IOobject
        (
            "cellLevel",
            mesh_.facesInstance(),
            polyMesh::meshSubDir,
            mesh_,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        labelList(mesh.nCells(), 0)
    ),

    pointLevel_
    (
        IOobject
        (
            "pointLevel",
            mesh_.facesInstance(),
            polyMesh::meshSubDir,
            mesh_,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        labelList(mesh.nPoints(), 0)
    ),

    cellWalker_(new geomCellLooper(mesh)),
    cutter_(new undoableMeshCutter(mesh, false)),
    locationMapper_(mesh)
{
    Vector<label> geoD(mesh.geometricD());
    forAll(geoD, cmpti)
    {
        if (geoD[cmpti] > 0)
        {
            vector v(Zero);
            v[cmpti] = 1.0;
            refinementDirection_ = v;
            break;
        }
    }

    checkParallelSupport();
}


Foam::fvMeshDirectionalRefiner::fvMeshDirectionalRefiner
(
    fvMesh& mesh,
    const dictionary& dict,
    const bool force,
    const bool read
)
:
    fvMeshRefiner(mesh, dict, force, read),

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
        labelList(mesh.nCells(), 0)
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
        labelList(mesh.nPoints(), 0)
    ),

    cellWalker_(),
    cutter_(new undoableMeshCutter(mesh, false)),
    locationMapper_(mesh)
{
    Vector<label> geoD(mesh.geometricD());
    forAll(geoD, cmpti)
    {
        if (geoD[cmpti] > 0)
        {
            vector v(Zero);
            v[cmpti] = 1.0;
            refinementDirection_ = v;
            break;
        }
    }

    checkParallelSupport();

    // Read static part of dictionary
    readDict(dict);
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::fvMeshDirectionalRefiner::~fvMeshDirectionalRefiner()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::fvMeshDirectionalRefiner::readDict(const dictionary& dict)
{
    fvMeshRefiner::readDict(dict);

    if (dict_.lookupOrDefault<Switch>("useGeoCut", false))
    {
        cellWalker_.reset(new geomCellLooper(mesh_));
    }
    else
    {
        cellWalker_.reset(new hexCellLooper(mesh_));
    }

    if (mesh_.nGeometricD() != 1)
    {
        refinementDirection_ = getDirection(word(dict_.lookup("direction")));
    }
}

bool Foam::fvMeshDirectionalRefiner::refine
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

            // Extend with a buffer layer to prevent neighbouring points
            // being unrefined.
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
                selectRefineCells
                (
                    maxCells_,
                    maxRefinement,
                    refineCell
                )
            );

            label nCellsToRefine = returnReduce
            (
                cellsToRefine.size(), sumOp<label>()
            );

            if (nCellsToRefine > 0)
            {
                Info<<"Selected " << nCellsToRefine << " cells to refine" << endl;

                const label nOldCells = mesh_.nCells();
                labelListList oldToNew(refine(cellsToRefine));

                const labelList oldCellLevel(cellLevel_);
                cellLevel_.resize(mesh_.nCells());
                forAll(oldToNew, oldCelli)
                {
                    const labelList& added = oldToNew[oldCelli];

                    if (added.size())
                    {
                        forAll(added, i)
                        {
                            cellLevel_[added[i]] = oldCellLevel[oldCelli] + 1;
                        }
                    }
                    else
                    {
                        // Unrefined cell
                        cellLevel_[oldCelli] = oldCellLevel[oldCelli];
                    }
                }

                updatePointLevel();

                hasChanged = true;
                Info<< "Refined from " << nOldCells << " cells to "
                    << mesh_.nCells() << " cells" << endl;
            }
        }

        reduce(hasChanged, orOp<bool>());
        if (balance())
        {
            hasChanged = true;
        }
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

void Foam::fvMeshDirectionalRefiner::updateMesh(const mapPolyMesh& map)
{
    fvMeshRefiner::updateMesh(map);

    // Levels are moved by distribute when balancing
    if (!isRefining_ && !isBalancing_)
    {
        const labelList& reverseCellMap = map.reverseCellMap();

        if (debug)
        {
            Pout<< "hexRef::updateMesh :"
                << " reverseCellMap:" << map.reverseCellMap().size()
                << " cellMap:" << map.cellMap().size()
                << " nCells:" << mesh_.nCells()
                << " nOldCells:" << map.nOldCells()
                << " cellLevel_:" << cellLevel_.size()
                << endl;
        }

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
            // Map data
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
        updatePointLevel();
    }
}


void Foam::fvMeshDirectionalRefiner::distribute(const mapDistributePolyMesh& map)
{
    fvMeshRefiner::distribute(map);
    map.distributeCellData(cellLevel_);
    updatePointLevel();
}


bool Foam::fvMeshDirectionalRefiner::writeObject
(
    IOstream::streamFormat fmt,
    IOstream::versionNumber ver,
    IOstream::compressionType cmp,
    const bool write
) const
{
    // Force refinement data to go to the current time directory.
    const_cast<labelIOList&>(cellLevel_).instance() = mesh_.facesInstance();
    const_cast<labelIOList&>(pointLevel_).instance() = mesh_.facesInstance();

    return
        fvMeshRefiner::writeObject(fmt, ver, cmp, write)
     && cellLevel_.write()
     && pointLevel_.write();
}


// ************************************************************************* //
