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

\*---------------------------------------------------------------------------*/

#include "uniformFixedGradientTPFFvPatchField.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class Type>
Foam::uniformFixedGradientTPFFvPatchField<Type>::
uniformFixedGradientTPFFvPatchField
(
    const fvPatch& p,
    const DimensionedField<Type, volMesh>& iF
)
:
    parent_bctype(p, iF),
    refGradFunc_(nullptr)
{}


template<class Type>
Foam::uniformFixedGradientTPFFvPatchField<Type>::
uniformFixedGradientTPFFvPatchField
(
    const fvPatch& p,
    const DimensionedField<Type, volMesh>& iF,
    const dictionary& dict
)
:
    parent_bctype(p, iF),  // Bypass dictionary constructor
    refGradFunc_
    (
        PatchFunction1<Type>::New(p.patch(), "uniformGradient", dict)
    )
{
    fvPatchFieldBase::readDict(dict);

    if (!this->readValueEntry(dict))
    {
        // Ensure field has initialised values
        this->extrapolateInternal();

        // Evaluate to assign a value
        this->evaluate();
    }
}


template<class Type>
Foam::uniformFixedGradientTPFFvPatchField<Type>::
uniformFixedGradientTPFFvPatchField
(
    const this_bctype& ptf,
    const fvPatch& p,
    const DimensionedField<Type, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    parent_bctype(ptf, p, iF, mapper),
    // Rebind to the new patch (the original keeps the source patch)
    refGradFunc_(ptf.refGradFunc_.clone(p.patch()))
{}


template<class Type>
Foam::uniformFixedGradientTPFFvPatchField<Type>::
uniformFixedGradientTPFFvPatchField
(
    const this_bctype& ptf,
    const DimensionedField<Type, volMesh>& iF
)
:
    parent_bctype(ptf, iF),
    refGradFunc_(ptf.refGradFunc_.clone(this->patch().patch()))
{
    // Evaluate the profile if defined
    if (refGradFunc_)
    {
        this->evaluate();
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class Type>
void Foam::uniformFixedGradientTPFFvPatchField<Type>::autoMap
(
    const fvPatchFieldMapper& mapper
)
{
    this->parent_bctype::autoMap(mapper);

    if (refGradFunc_)
    {
        refGradFunc_().autoMap(mapper);
    }
}


template<class Type>
void Foam::uniformFixedGradientTPFFvPatchField<Type>::rmap
(
    const fvPatchField<Type>& ptf,
    const labelList& addr
)
{
    this->parent_bctype::rmap(ptf, addr);

    const auto& tiptf = refCast<const this_bctype>(ptf);

    if (refGradFunc_ && tiptf.refGradFunc_)
    {
        refGradFunc_().rmap(tiptf.refGradFunc_(), addr);
    }
}


template<class Type>
void Foam::uniformFixedGradientTPFFvPatchField<Type>::updateCoeffs()
{
    if (this->updated())
    {
        return;
    }

    const scalar t = this->db().time().timeOutputValue();
    // Extra safety on the evaluation
    if (refGradFunc_)
    {
        this->gradient() = refGradFunc_->value(t);
    }
    else
    {
        this->gradient() = Zero;
    }

    this->parent_bctype::updateCoeffs();
}


template<class Type>
void Foam::uniformFixedGradientTPFFvPatchField<Type>::write(Ostream& os) const
{
    this->parent_bctype::write(os);
    if (refGradFunc_)
    {
        refGradFunc_->writeData(os);
    }
    fvPatchField<Type>::writeValueEntry(os);
}


// ************************************************************************* //
