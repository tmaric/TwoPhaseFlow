/*---------------------------------------------------------------------------*\
            Copyright (c) 2017-2019, German Aerospace Center (DLR)
-------------------------------------------------------------------------------
License
    This file is part of the VoFLibrary source code library, which is an
	unofficial extension to OpenFOAM.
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

#include "surfaceTensionForceModel.H"
#include "regionSplit.H"
#include "syncTools.H"
#include "wedgePolyPatch.H"
#include "emptyPolyPatch.H"
#include "symmetryPlanePolyPatch.H"
#include "symmetryPolyPatch.H"
#include "processorPolyPatch.H"
#include "processorCyclicPolyPatch.H"
#include "scalarMatrices.H"
#include "fvcReconstruct.H"
#include "surfaceInterpolate.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(surfaceTensionForceModel, 0);
    defineRunTimeSelectionTable(surfaceTensionForceModel, components);
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::surfaceTensionForceModel::surfaceTensionForceModel
(
    const word& type,
    const dictionary& dict,
    const volScalarField& alpha1,
    const surfaceScalarField& phi,
    const volVectorField& U
)
:
    alpha1_(alpha1),
    phi_(phi),
    U_(U),
    surfTenModel_(nullptr),
    deltaFunctionModel_(nullptr),
    nHatf_
    (
        IOobject
        (
            "nHatf_",
            alpha1_.time().timeName(),
            alpha1_.mesh()
        ),
        alpha1_.mesh(),
        dimensionedScalar("nHatf", dimArea, 0.0)
    ),
    K_
    (
        IOobject
        (
            "K_",
            alpha1_.time().timeName(),
            alpha1_.mesh(),
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        alpha1_.mesh(),
        dimensionedScalar("K", dimless/dimLength, 0.0),
        "zeroGradient"
    ),
    Kf_
    (
        IOobject
        (
            "Kf_",
            alpha1_.time().timeName(),
            alpha1_.mesh()
        ),
        alpha1_.mesh(),
        dimensionedScalar("Kf", dimless/dimLength, 0.0)
    ),
    zeroNetForce_(dict.getOrDefault<Switch>("zeroNetForce", false))

{

    surfTenModel_ = surfaceTensionModel::New(dict,alpha1.mesh());
    word deltaFunctionType =
        dict.lookupOrDefault<word>("deltaFunctionModel","alphaCSF");
    deltaFunctionModel_ = deltaFunctionModel::New(deltaFunctionType,dict,alpha1);

    if (zeroNetForce_)
    {
        // With non-uniform sigma the normal force alone has a net part
        // (balanced by the Marangoni force)
        if (surfTenModel_->type() != "constant")
        {
            FatalIOErrorInFunction(dict)
                << "zeroNetForce needs a uniform surface tension "
                << "(surfaceTensionModel constant), not "
                << surfTenModel_->type() << exit(FatalIOError);
        }
        Info<< "Surface tension: zero net force of each free drop" << endl;
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::surfaceTensionForceModel::correctNetForce()
{
    if (!zeroNetForce_)
    {
        return;
    }

    const fvMesh& mesh = alpha1_.mesh();
    const polyBoundaryMesh& patches = mesh.boundaryMesh();
    const labelUList& own = mesh.faceOwner();
    const labelUList& nei = mesh.faceNeighbour();
    const label nInternal = mesh.nInternalFaces();
    const scalarField& V = mesh.V();
    const vectorField& C = mesh.C();

    // Cells that carry surface-tension force: liquid above the isoAdvector
    // interface tolerance (advection leaves alpha down to 1e-300 across the
    // gas, and gradAlpha leaves K != 0 there, either of which would join
    // all drops), grown by one face layer (the reconstructed force reaches
    // the face neighbours of the interface cells)
    labelList band(mesh.nCells(), 0);
    forAll(band, celli)
    {
        if (alpha1_[celli] > 1e-8)
        {
            band[celli] = 1;
        }
    }
    labelList grown(band);
    {
        labelList nbr;
        syncTools::swapBoundaryCellList(mesh, band, nbr);
        forAll(nei, facei)
        {
            if (band[own[facei]] || band[nei[facei]])
            {
                grown[own[facei]] = 1;
                grown[nei[facei]] = 1;
            }
        }
        forAll(nbr, bFacei)
        {
            if (nbr[bFacei])
            {
                grown[own[nInternal + bFacei]] = 1;
            }
        }
    }

    // Drops: connected regions of grown cells (global numbering)
    boolList blockedFace(mesh.nFaces(), false);
    {
        labelList nbr;
        syncTools::swapBoundaryCellList(mesh, grown, nbr);
        forAll(nei, facei)
        {
            blockedFace[facei] = grown[own[facei]] != grown[nei[facei]];
        }
        forAll(nbr, bFacei)
        {
            const label facei = nInternal + bFacei;
            blockedFace[facei] = grown[own[facei]] != nbr[bFacei];
        }
    }
    const regionSplit regions(mesh, blockedFace);
    const label nRegions = regions.nRegions();

    // Bodies of bulk liquid (alpha > 0.5): a region holding more than one
    // is several drops joined through their bands, which no single
    // correction about a common centroid represents
    labelList bulkMin(nRegions, labelMax);
    labelList bulkMax(nRegions, -1);
    {
        labelList bulk(mesh.nCells(), 0);
        forAll(bulk, celli)
        {
            bulk[celli] = alpha1_[celli] > 0.5;
        }
        labelList nbr;
        syncTools::swapBoundaryCellList(mesh, bulk, nbr);
        boolList bulkFace(mesh.nFaces(), false);
        forAll(nei, facei)
        {
            bulkFace[facei] = bulk[own[facei]] != bulk[nei[facei]];
        }
        forAll(nbr, bFacei)
        {
            const label facei = nInternal + bFacei;
            bulkFace[facei] = bulk[own[facei]] != nbr[bFacei];
        }
        const regionSplit bodies(mesh, bulkFace);
        forAll(bulk, celli)
        {
            if (bulk[celli])
            {
                const label r = regions[celli];
                bulkMin[r] = min(bulkMin[r], bodies[celli]);
                bulkMax[r] = max(bulkMax[r], bodies[celli]);
            }
        }
        Pstream::listCombineReduce(bulkMin, minEqOp<label>());
        Pstream::listCombineReduce(bulkMax, maxEqOp<label>());
    }

    // Wedge: the drops are axisymmetric about the axis, the line where the
    // planes of the two wedge patches meet
    bool wedge = false;
    vector axis(Zero);
    point axisPoint(Zero);
    {
        DynamicList<label> wedgePatches;
        forAll(patches, patchi)
        {
            if (isA<wedgePolyPatch>(patches[patchi]))
            {
                wedgePatches.append(patchi);
            }
        }
        if (wedgePatches.size() == 2)
        {
            wedge = true;
            const wedgePolyPatch& w0 =
                refCast<const wedgePolyPatch>(patches[wedgePatches[0]]);
            const wedgePolyPatch& w1 =
                refCast<const wedgePolyPatch>(patches[wedgePatches[1]]);
            axis = w0.axis()/mag(w0.axis());
            const vector n0(w0.n()/mag(w0.n()));
            const vector n1(w1.n()/mag(w1.n()));
            const scalar d0 =
                n0 & (gSum(w0.faceCentres()*w0.magFaceAreas())
                     /gSum(w0.magFaceAreas()));
            const scalar d1 =
                n1 & (gSum(w1.faceCentres()*w1.magFaceAreas())
                     /gSum(w1.magFaceAreas()));
            const scalar c = n0 & n1;
            axisPoint = ((d0 - d1*c)*n0 + (d1 - d0*c)*n1)/(1 - sqr(c));
        }
        else if (wedgePatches.size())
        {
            FatalErrorInFunction
                << "zeroNetForce needs two wedge patches, found "
                << wedgePatches.size() << exit(FatalError);
        }
    }

    // Symmetry planes (non-wedge): a drop cut by one is half a drop
    labelList symPatches;
    {
        DynamicList<label> sp;
        forAll(patches, patchi)
        {
            if (!wedge && isA<symmetryPlanePolyPatch>(patches[patchi]))
            {
                sp.append(patchi);
            }
        }
        symPatches.transfer(sp);
    }
    List<labelList> onSym(symPatches.size(), labelList(nRegions, 0));

    // Per drop: liquid volume and moment, largest alpha, and the last
    // boundary patch where the drop cannot be corrected: liquid
    // (alpha > 0.5) on a wall, open, cyclic or non-planar symmetry patch
    // (a contact line or an open interface carries a real net force), or
    // on a symmetry plane of a wedge that is not the axis
    scalarList Vl(nRegions, Zero);
    vectorList Ml(nRegions, Zero);
    scalarList alphaMax(nRegions, Zero);
    labelList isBand(nRegions, 0);
    labelList blocked(nRegions, -1);
    forAll(V, celli)
    {
        const label r = regions[celli];
        isBand[r] = max(isBand[r], grown[celli]);
        Vl[r] += alpha1_[celli]*V[celli];
        Ml[r] += alpha1_[celli]*V[celli]*C[celli];
        alphaMax[r] = max(alphaMax[r], alpha1_[celli]);
    }
    forAll(patches, patchi)
    {
        const polyPatch& pp = patches[patchi];
        if
        (
            isA<wedgePolyPatch>(pp)
         || isA<emptyPolyPatch>(pp)
         || (isA<processorPolyPatch>(pp) && !isA<processorCyclicPolyPatch>(pp))
        )
        {
            continue;
        }
        const label symi = symPatches.find(patchi);
        const bool symmetry =
            isA<symmetryPlanePolyPatch>(pp) || isA<symmetryPolyPatch>(pp);
        forAll(pp, i)
        {
            const label celli = pp.faceCells()[i];
            if (alpha1_[celli] <= 0.5)
            {
                continue;
            }
            const label r = regions[celli];
            if (symi >= 0)
            {
                onSym[symi][r] = 1;
            }
            else if (!(wedge && symmetry && mag(pp.faceNormals()[i] & axis) < 0.1))
            {
                blocked[r] = max(blocked[r], patchi);
            }
        }
    }
    Pstream::listCombineReduce(Vl, plusEqOp<scalar>());
    Pstream::listCombineReduce(Ml, plusEqOp<vector>());
    Pstream::listCombineReduce(alphaMax, maxEqOp<scalar>());
    Pstream::listCombineReduce(isBand, maxEqOp<label>());
    Pstream::listCombineReduce(blocked, maxEqOp<label>());
    forAll(onSym, s)
    {
        Pstream::listCombineReduce(onSym[s], maxEqOp<label>());
    }

    // Centroid and orthonormal free directions of each drop to correct
    // (drops of bulk liquid only: alpha > 0.5 somewhere)
    vectorList xc(nRegions, Zero);
    List<FixedList<vector, 3>> dirs(nRegions, FixedList<vector, 3>(Zero));
    labelList nDirs(nRegions, 0);
    forAll(xc, r)
    {
        if (!isBand[r] || alphaMax[r] <= 0.5 || Vl[r] <= VSMALL)
        {
            continue;
        }
        xc[r] = Ml[r]/Vl[r];
        if (blocked[r] >= 0 || bulkMin[r] != bulkMax[r])
        {
            continue;
        }
        DynamicList<vector> d;
        if (wedge)
        {
            xc[r] = axisPoint + ((xc[r] - axisPoint) & axis)*axis;
            d.append(axis);
        }
        else
        {
            const Vector<label>& D = mesh.geometricD();
            for (direction k = 0; k < vector::nComponents; ++k)
            {
                if (D[k] == 1)
                {
                    vector e(Zero);
                    e[k] = 1;
                    d.append(e);
                }
            }
            forAll(symPatches, s)
            {
                if (onSym[s][r])
                {
                    const symmetryPlanePolyPatch& sp =
                        refCast<const symmetryPlanePolyPatch>
                        (
                            patches[symPatches[s]]
                        );
                    const vector n(sp.n()/mag(sp.n()));
                    const point p0
                    (
                        gSum(sp.faceCentres()*sp.magFaceAreas())
                       /gSum(sp.magFaceAreas())
                    );
                    xc[r] -= ((xc[r] - p0) & n)*n;
                    for (vector& e : d)
                    {
                        e -= (e & n)*n;
                    }
                }
            }
        }
        for (vector e : d)
        {
            for (label k = 0; k < nDirs[r]; ++k)
            {
                e -= (e & dirs[r][k])*dirs[r][k];
            }
            if (mag(e) > 1e-6)
            {
                dirs[r][nDirs[r]++] = e/mag(e);
            }
        }
    }
    const label maxDirs = returnReduce(max(nDirs), maxOp<label>());
    if (!maxDirs)
    {
        return;
    }

    // Basis per free direction: (x - xc).e/|x - xc| on the band of the drop
    PtrList<volScalarField> w(maxDirs);
    forAll(w, k)
    {
        w.set(k, new volScalarField("zeroNetForceW" + Foam::name(k), K_*0.0));
        volScalarField& wk = w[k];
        forAll(wk, celli)
        {
            const label r = regions[celli];
            if (K_[celli] != 0 && k < nDirs[r])
            {
                const vector d(C[celli] - xc[r]);
                wk[celli] = (d & dirs[r][k])/max(mag(d), SMALL);
            }
        }
        wk.correctBoundaryConditions();
    }

    // Net force of each drop for a face curvature, as the solver applies it
    const surfaceScalarField sd
    (
        fvc::interpolate(sigma())*deltaFunctionModel_->deltaFunction()
       *mesh.magSf()
    );
    auto netForce = [&](const surfaceScalarField& faceCurvature)
    {
        const volVectorField F(fvc::reconstruct(faceCurvature*sd));
        vectorList sum(nRegions, Zero);
        forAll(V, celli)
        {
            sum[regions[celli]] += V[celli]*F[celli];
        }
        Pstream::listCombineReduce(sum, plusEqOp<vector>());
        return sum;
    };
    const vectorList F0(netForce(Kf_));
    List<vectorList> Fw(maxDirs);
    forAll(Fw, k)
    {
        Fw[k] = netForce(fvc::interpolate(w[k]));
    }

    // lambda of each drop: sum_k lambda_k (e_j & Fw_k) = -(e_j & F0)
    List<FixedList<scalar, 3>> lambda(nRegions, FixedList<scalar, 3>(Zero));
    forAll(nDirs, r)
    {
        const label n = nDirs[r];
        if (!n)
        {
            continue;
        }
        scalarSquareMatrix A(n, Zero);
        scalarList b(n, Zero);
        for (label j = 0; j < n; ++j)
        {
            b[j] = -(dirs[r][j] & F0[r]);
            for (label k = 0; k < n; ++k)
            {
                A(j, k) = dirs[r][j] & Fw[k][r];
            }
        }
        LUsolve(A, b);
        bool ok = true;
        forAll(b, k)
        {
            ok = ok && std::isfinite(b[k]);
        }
        for (label k = 0; ok && k < n; ++k)
        {
            lambda[r][k] = b[k];
        }
        if (!ok)
        {
            nDirs[r] = 0;
        }
    }

    volScalarField dK("zeroNetForceDK", K_*0.0);
    forAll(dK, celli)
    {
        const label r = regions[celli];
        for (label k = 0; k < nDirs[r]; ++k)
        {
            dK[celli] += lambda[r][k]*w[k][celli];
        }
    }
    dK.correctBoundaryConditions();
    K_ += dK;
    K_.correctBoundaryConditions();
    Kf_ += fvc::interpolate(dK);

    const vectorList F1(netForce(Kf_));
    forAll(xc, r)
    {
        if (!isBand[r] || alphaMax[r] <= 0.5 || Vl[r] <= VSMALL)
        {
            continue;
        }
        Info<< "Zero net surface-tension force: drop at " << xc[r]
            << " volume " << Vl[r];
        if (blocked[r] >= 0)
        {
            Info<< " on patch " << patches[blocked[r]].name()
                << ", not corrected" << endl;
        }
        else if (bulkMin[r] != bulkMax[r])
        {
            Info<< ", drops joined through their bands, not corrected"
                << endl;
        }
        else if (!nDirs[r])
        {
            Info<< ", no free direction, not corrected" << endl;
        }
        else
        {
            Info<< " net force " << F0[r] << " lambda (";
            for (label k = 0; k < nDirs[r]; ++k)
            {
                Info<< (k ? " " : "") << lambda[r][k];
            }
            Info<< ") after " << F1[r] << endl;
        }
    }
}





// ************************************************************************* //
