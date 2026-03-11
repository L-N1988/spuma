/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2019-2021 OpenCFD Ltd.
    Copyright (C) 2026 Cineca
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

#include "Kays.H"
#include "fvOptions.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace algebraicModels
{

// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

template<class BasicTurbulenceModel>
tmp<volScalarField> Kays<BasicTurbulenceModel>::k
(
    const tmp<volTensorField>& gradU
) const
{
    return tmp<volScalarField>
    (
        new volScalarField
        (
            IOobject
            (
                IOobject::groupName("k", this->alphaRhoPhi_.group()),
                this->runTime_.timeName(),
                this->mesh_
            ),
            this->mesh_
        )
    );
}


template<class BasicTurbulenceModel>
void Kays<BasicTurbulenceModel>::correctAlphat()
{
    const volScalarField& alphat = this->alphat_;
    const volScalarField& alpha = this->transport_.alpha();
    //const volScalarField& T = this->transport_.T();
    const volScalarField& nu = this->transport_.nu();
    const volScalarField& rho = this->transport_.rho();

    // /Kays correlation
    // Inverse of Kays turbulent Prandtl number −
    // IkaysPrt_ = ( nut ∗ Pr ( ) ) / ( t h i s −>P r t ∗ nut ∗ Pr ( ) + 0 . 7 ∗ nu ) ;
    // t h i s −>a l p h a t = t h i s −>m o m e n t u m T r a n s p o r t ( ) . rho ( ) ∗ nut ∗ IkaysPrt_ ;

    this->alphat_.correctBoundaryConditions();
    fv::options::New(this->mesh_).correct(this->alphat_);

    BasicTurbulenceModel::correctAlphat();
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class BasicTurbulenceModel>
Kays<BasicTurbulenceModel>::Kays
(
    const alphaField& alpha,
    const rhoField& rho,
    const volVectorField& U,
    const surfaceScalarField& alphaRhoPhi,
    const surfaceScalarField& phi,
    const transportModel& transport,
    const word& propertiesName,
    const word& type
)
:
    algebraicThermalEddyViscosity<BasicTurbulenceModel>
    (
        type,
        alpha,
        rho,
        U,
        alphaRhoPhi,
        phi,
        transport,
        propertiesName
    ),

    PrtInfty_
    (
        dimensioned<scalar>::getOrAddToDict
        (
            "PrtInfty",
            this->coeffDict_,
            0.85
        )
    )
{
    if (type == typeName)
    {
        this->printCoeffs(type);
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class BasicTurbulenceModel>
bool Kays<BasicTurbulenceModel>::read()
{
    if (algebraicThermalEddyViscosity<BasicTurbulenceModel>::read())
    {
        PrtInfty_.readIfPresent(this->coeffDict());

        return true;
    }

    return false;
}


template<class BasicTurbulenceModel>
void Kays<BasicTurbulenceModel>::correct()
{
    if (!this->turbulence_)
    {
        return;
    }

    algebraicThermalEddyViscosity<BasicTurbulenceModel>::correct();
    correctAlphat();
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace algebraicModels
} // End namespace Foam

// ************************************************************************* //
