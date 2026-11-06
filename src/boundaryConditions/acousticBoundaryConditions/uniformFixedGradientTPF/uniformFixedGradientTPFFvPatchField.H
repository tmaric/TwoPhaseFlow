/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2013-2016 OpenFOAM Foundation
    Copyright (C) 2020-2023 OpenCFD Ltd.
    Modified for TwoPhaseFlow (2026): uniformFixedGradientTPF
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

Class
    Foam::uniformFixedGradientTPFFvPatchField

Description
    Copy of the OpenFOAM v2606 uniformFixedGradient condition whose mapping
    and copy constructors rebind the gradient function to the new patch.

    The original clones the PatchFunction1 without the new patch, so the
    function keeps the size of the source patch. reconstructPar maps from
    processor 0, and when processor 0 holds none of the patch faces the
    copy constructor evaluates a zero-size gradient on the full patch and
    crashes. Use this type for cases that are decomposed and reconstructed;
    the condition is otherwise identical.

Usage
    \table
        Property        | Description              | Required | Default
        uniformGradient | uniform gradient         | yes      |
        value           | initial field value      | optional |
    \endtable

    Example (load libacousticBoundaryConditions in system/controlDict):
    \verbatim
    libs (acousticBoundaryConditions);
    \endverbatim
    \verbatim
    <patchName>
    {
        type            uniformFixedGradientTPF;
        uniformGradient constant 0.2;
    }
    \endverbatim

SourceFiles
    uniformFixedGradientTPFFvPatchField.C

\*---------------------------------------------------------------------------*/

#ifndef Foam_uniformFixedGradientTPFFvPatchField_H
#define Foam_uniformFixedGradientTPFFvPatchField_H

#include "fixedGradientFvPatchFields.H"
#include "PatchFunction1.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*            Class uniformFixedGradientTPFFvPatchField Declaration
\*---------------------------------------------------------------------------*/

template<class Type>
class uniformFixedGradientTPFFvPatchField
:
    public fixedGradientFvPatchField<Type>
{
    typedef uniformFixedGradientTPFFvPatchField<Type> this_bctype;
    typedef fixedGradientFvPatchField<Type> parent_bctype;

    // Private Data

        //- Function providing the gradient
        autoPtr<PatchFunction1<Type>> refGradFunc_;


public:

    //- Runtime type information
    TypeName("uniformFixedGradientTPF");


    // Constructors

        //- Construct from patch and internal field
        uniformFixedGradientTPFFvPatchField
        (
            const fvPatch&,
            const DimensionedField<Type, volMesh>&
        );

        //- Construct from patch, internal field and dictionary
        uniformFixedGradientTPFFvPatchField
        (
            const fvPatch&,
            const DimensionedField<Type, volMesh>&,
            const dictionary&
        );

        //- Construct by mapping onto a new patch
        uniformFixedGradientTPFFvPatchField
        (
            const this_bctype&,
            const fvPatch&,
            const DimensionedField<Type, volMesh>&,
            const fvPatchFieldMapper&
        );

        //- Construct as copy setting internal field reference
        uniformFixedGradientTPFFvPatchField
        (
            const this_bctype&,
            const DimensionedField<Type, volMesh>&
        );

        //- No copy without an internal field
        uniformFixedGradientTPFFvPatchField(const this_bctype&) = delete;

        //- Clone with an internal field reference
        virtual tmp<fvPatchField<Type>> clone
        (
            const DimensionedField<Type, volMesh>& iF
        ) const
        {
            return fvPatchField<Type>::Clone(*this, iF);
        }


    // Member Functions

        // Mapping

            //- Map (and resize as needed) from self given a mapping object
            virtual void autoMap(const fvPatchFieldMapper&);

            //- Reverse map the given fvPatchField onto this fvPatchField
            virtual void rmap(const fvPatchField<Type>&, const labelList&);


        //- Update the coefficients associated with the patch field
        virtual void updateCoeffs();

        //- Write
        virtual void write(Ostream& os) const;


    // Member Operators

        //- Inherit assignment
        using parent_bctype::operator=;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "uniformFixedGradientTPFFvPatchField.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
