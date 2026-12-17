/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2019-2022
     \\/     M anipulation  | Synthetik Applied Technologies
-------------------------------------------------------------------------------
License
    This file is derivative work of OpenFOAM.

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

#include "error.H"
#include "errorEstimator.H"
#include "coupledMaxErrorFvPatchScalarField.H"
#include "mappedPatchBase.H"
#include "timeControlFunctionObject.H"
#include "probes.H"
//#include "blastProbes.H"
#include "meshSizeObject.H"
#include "syncTools.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(errorEstimator, 0);
    defineRunTimeSelectionTable(errorEstimator, dictionary);
}


// * * * * * * * * * * * * * Protected Member Function * * * * * * * * * * * //

Foam::volScalarField& Foam::errorEstimator::lookupOrConstructError
(
    const fvMesh& mesh
) const
{
    word errorName(IOobject::groupName("error", name_));

    if (!mesh.foundObject<volScalarField>(errorName))
    {
        wordList boundaryTypes(mesh.boundaryMesh().size(), "zeroGradient");
        forAll(boundaryTypes, patchi)
        {
            if
            (
                isA<mappedPatchBase>(mesh.boundary()[patchi])
            )
            {
                boundaryTypes[patchi] = coupledMaxErrorFvPatchScalarField::typeName;
            }
            if (debug)
            {
                Pout<< "Patch:" << mesh.boundary()[patchi].patch().name() <<nl
                    << " cellType:" << boundaryTypes[patchi] << endl;
            }
        }

        volScalarField* fPtr =
            new volScalarField
            (
                IOobject
                (
                    errorName,
                    mesh.time().timeName(),
                    mesh
                ),
                mesh,
                0.0,
                boundaryTypes
            );
        fPtr->store(fPtr);
    }
    return mesh.lookupObjectRef<volScalarField>(errorName);
}

bool Foam::errorEstimator::updateCurTimeIndex(const bool unset) const
{
    if (force_)
    {
        return false;
    }
    if (unset)
    {
        curTimeIndex_--;
        return false;
    }
    if (curTimeIndex_ != mesh_.time().timeIndex())
    {
        curTimeIndex_ = mesh_.time().timeIndex();
        return false;
    }
    return true;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::errorEstimator::errorEstimator
(
    const fvMesh& mesh,
    const dictionary& dict,
    const word& name
)
:
    regIOobject
    (
        IOobject
        (
            IOobject::groupName(typeName, name),
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            debug ? IOobject::AUTO_WRITE : IOobject::NO_WRITE,
            name == word::null ? true : false
        )
    ),
    mesh_(mesh),
    name_(name),
    dict_(dict),
    error_(lookupOrConstructError(mesh)),
    lowerRefine_(0.0),
    lowerUnrefine_(0.0),
    upperRefine_(0.0),
    upperUnrefine_(0.0),
    maxLevel_(-1),
    minDx_(-1),
    refineProbes_(dict.lookupOrDefault("refineProbes", true)),
    force_(false),
    curTimeIndex_(-1),
    protectedPatches_(dict.lookupOrDefault("protectedPatches", wordList{})),
    nPatchesBuffers_(dict.lookupOrDefault("nPatchesBuffers", 1)),
    maxRefinementLevel_(dict.lookupOrDefault("maxRefinement", 1))
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::errorEstimator::~errorEstimator()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::errorEstimator::read(const dictionary& dict)
{
    dict_ = dict;
    lowerRefine_ = readScalar(dict.lookup("lowerRefineLevel"));
    lowerUnrefine_ = readScalar(dict.lookup("unrefineLevel"));
    upperRefine_ = dict.lookupOrDefault("upperRefineLevel", GREAT);
    upperUnrefine_ = dict.lookupOrDefault("upperUnrefineLevel", GREAT);

    if (dict.found("maxRefinement"))
    {
        maxLevel_ = readLabel(dict.lookup("maxRefinement"));
        minDx_ = -1;
    }
    else if (dict.found("minDx"))
    {
        minDx_ = readScalar(dict.lookup("minDx"));
        maxLevel_ = -1;
    }
    else
    {
        FatalIOErrorInFunction(dict)
            << "Either maxRefinement or minDx must be specified" << endl
            << abort(FatalIOError);
    }
}


void Foam::errorEstimator::getFieldValue(const word& name, volScalarField& f) const
{
    this->getFieldValueType<scalar>(name, f);
    this->getFieldValueType<vector>(name, f);
    this->getFieldValueType<symmTensor>(name, f);
    this->getFieldValueType<sphericalTensor>(name, f);
    this->getFieldValueType<tensor>(name, f);
}


void Foam::errorEstimator::normalize(volScalarField& error)
{
    forAll(error, celli)
    {
        if
        (
            error[celli] < lowerUnrefine_
         || error[celli] > upperUnrefine_
        )
        {
            error[celli] = -1.0;
        }
        else if
        (
            error[celli] > lowerRefine_
         && error[celli] < upperRefine_
        )
        {
            error[celli] = 1.0;
        }
        else
        {
            error[celli] = 0.0;
        }
    }

    if (!refineProbes_)
    {
        return;
    }

    const functionObjectList& funcs(mesh_.time().functionObjects());
    labelList map;
    forAll(funcs, i)
    {
        vectorField pts;
        if (isA<probes>(funcs[i]))
        {
            const probes& p(refCast<const probes>(funcs[i]));
            #if OPENFOAM >= 2512
            pts = p.probeModel().probeLocations();
            #else
            pts = p;
            #endif
        }
        //if (isA<blastProbes>(funcs[i]))
        //{
        //    const blastProbes& p(refCast<const blastProbes>(funcs[i]));
        //    pts = p;
        //}
        forAll(pts, j)
        {
            label celli = mesh_.findCell(pts[j], polyMesh::FACE_PLANES);
            if (celli >= 0)
            {
                error[celli] = 1.0;
            }
        }
    }
}

Foam::labelList Foam::errorEstimator::maxRefinement() const
{
    if (maxLevel_ >= 0 || !mesh_.foundObject<labelIOList>("cellLevel"))
    {
        return labelList(mesh_.nCells(), maxLevel_);
    }

    const labelIOList& cellLevel
    (
        mesh_.lookupObject<labelIOList>("cellLevel")
    );
    labelList maxLevel(cellLevel);
    vector validD(mesh_.geometricD());
    for (label cmpti = 0; cmpti < 3; cmpti++)
    {
        if (validD[cmpti] < 0)
        {
            validD[cmpti] = GREAT;
        }
    }
    const scalarField& dx(meshSizeObject::New(mesh_).dx());

    forAll(dx, celli)
    {
        if (dx[celli] > minDx_ && error_[celli] > 0)
        {
            maxLevel[celli]++;
        }
    };
    return maxLevel;
}


bool Foam::errorEstimator::writeData(Ostream&) const
{
    if (debug)
    {
        const_cast<errorEstimator&>(*this).update();
        volScalarField maxLevel
        (
            volScalarField::New
            (
                "maxLevel",
                mesh_,
                0.0
            )
        );
        labelList mr(maxRefinement());
        forAll(mr, celli)
        {
            maxLevel[celli] = mr[celli];
        }
        maxLevel.write();

        // if (minDx_ > 0)
        {
            const meshSizeObject& mso = meshSizeObject::New(mesh_);
            const_cast<meshSizeObject&>(mso).movePoints();
            mso.dx(mesh_)().write();
            mso.dX(mesh_)().write();
        }

        return error_.write();
    }
    return true;
}

Foam::label Foam::errorEstimator::protectPatches
(
    const label nRefinementBufferLayers
)
{
    if (protectedPatches_.size() == 0)
    {
        return 0;
    }
    boolList protectedCells(mesh_.nCells(), false);
    // Get cells at the patch
    for(label i=mesh_.nInternalFaces(); i<mesh_.nFaces(); i++)
    {
        const label patch = mesh_.boundaryMesh().whichPatch(i);
        const label celli = mesh_.owner()[i];
        if (protectedPatches_.find(mesh_.boundary()[patch].name()) != -1)
        {
            protectedCells[celli] = true;
        }
    }
    // Extend selected cells so that nPatchesBuffers_ layers stay unrefined:
    // refinement buffers reach nRefinementBufferLayers into the protected
    // cells, and each level beyond the first makes the refiners' consistency
    // refine one more layer of cells sharing a point with refined ones
    for
    (
        label i=0;
        i<nPatchesBuffers_+nRefinementBufferLayers+maxRefinementLevel_-2;
        i++
    )
    //for(label i=0; i<nPatchesBuffers_; i++)
    {
        extendMarkedCellsAcrossPoints(protectedCells);
    }

    // Protected cells are never asked for refinement, and are asked for
    // unrefinement so that cells the refinement buffer layers refined in there
    // coarsen again (not below the base mesh level, the refiners ensure that)
    label nProtectedCells = 0;
    forAll(protectedCells, celli)
    {
        if (protectedCells[celli])
        {
            error_[celli] = -1.0;
            nProtectedCells++;
        }
    }

    // Do not returnReduce here, because some procs could early-return
    return nProtectedCells;
}

Foam::label Foam::errorEstimator::protectCells
(
    boolList& protectedCells,
    const label nRefinementBufferLayers
)
{
    // As for patches with one protected layer: the marked cells
    for (label i=0; i<nRefinementBufferLayers+maxRefinementLevel_-1; i++)
    {
        extendMarkedCellsAcrossPoints(protectedCells);
    }

    label nProtectedCells = 0;
    forAll(protectedCells, celli)
    {
        if (protectedCells[celli])
        {
            error_[celli] = -1.0;
            nProtectedCells++;
        }
    }
    return nProtectedCells;
}


void Foam::errorEstimator::extendMarkedCellsAcrossPoints
(
    boolList& markedCell
) const
{
    boolList markedPoint(mesh_.nPoints(), false);

    const labelListList& cellPoints = mesh_.cellPoints();
    forAll(markedCell, celli)
    {
        if (markedCell[celli])
        {
            for (const label pointi : cellPoints[celli])
            {
                markedPoint[pointi] = true;
            }
        }
    }

    // Sync the point list across processor boundaries
    syncTools::syncPointList(mesh_, markedPoint, orEqOp<bool>(), false);

    const labelListList& pointCells = mesh_.pointCells();
    forAll(markedPoint, pointi)
    {
        if (markedPoint[pointi])
        {
            for (const label celli : pointCells[pointi])
            {
                markedCell[celli] = true;
            }
        }
    }
}

// ************************************************************************* //
