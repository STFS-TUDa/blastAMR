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

#include "Lohner.H"
#include "fvc.H"
#include "cubic.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace errorEstimators
{
    defineTypeNameAndDebug(Lohner, 0);
    addToRunTimeSelectionTable(errorEstimator, Lohner, dictionary);
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::errorEstimators::Lohner::Lohner
(
    const fvMesh& mesh,
    const dictionary& dict,
    const word& name
)
:
    errorEstimator(mesh, dict, name),
    fieldName_
    (
        dict.lookup("deltaField")
    ),
    epsilon_(readScalar(dict.lookup("epsilon")))
{
    this->read(dict);
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::errorEstimators::Lohner::~Lohner()
{}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

Foam::scalar Foam::errorEstimators::Lohner::indicator
(
    const scalar xo,
    const scalar xf,
    const scalar xn
) const
{
    const scalar den =
        mag(xn - xf) + mag(xf - xo)
      + epsilon_*(mag(xn) + 2.0*mag(xf) + mag(xo));

    // Zero where the field is zero around the face
    return den > VSMALL ? sqrt(mag(xn - 2.0*xf + xo)/den) : 0.0;
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::errorEstimators::Lohner::update(const bool scale)
{
    if (updateCurTimeIndex(!scale))
    {
        return;
    }

    const volScalarField& x = mesh_.lookupObject<volScalarField>(fieldName_);
    surfaceScalarField xf
    (
        cubic<scalar>(mesh_).interpolate(x)
    );

    const labelUList& owner = mesh_.owner();
    const labelUList& neighbour = mesh_.neighbour();
    const label nInternalFaces = mesh_.nInternalFaces();
    error_ = 0.0;

    for (label facei = 0; facei < nInternalFaces; facei++)
    {
        label own = owner[facei];
        label nei = neighbour[facei];

        scalar eT =
            indicator(x[own], xf[facei], x[nei]);
        error_[own] = Foam::max(error_[own], eT);
        error_[nei] = Foam::max(error_[nei], eT);
    }

    forAll(error_.boundaryField(), patchi)
    {
        if (error_.boundaryField()[patchi].coupled())
        {
            const fvPatch& patch = x.boundaryField()[patchi].patch();

            const labelUList& faceCells = patch.faceCells();
            scalarField xp
            (
                x.boundaryField()[patchi].patchInternalField()
            );
            scalarField xn
            (
                x.boundaryField()[patchi].patchNeighbourField()
            );
            const scalarField& xbf = xf.boundaryField()[patchi];

            forAll(faceCells, facei)
            {
               scalar eT = indicator(xp[facei], xbf[facei], xn[facei]);
                error_[faceCells[facei]] =
                    Foam::max(error_[faceCells[facei]], eT);
            }
        }
    }
    if (scale)
    {
        normalize(error_);
    }
}

// ************************************************************************* //
