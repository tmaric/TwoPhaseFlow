{
    // Face force of the acoustic radiation, used like the surface tension
    // force in UEqn.H and pEqn.H.
    if (acousticForceModel == "maskedGradient")
    {
        if (acousticForceSource == "prescribed")
        {
            pr = Prad*alpha1;
            pr.correctBoundaryConditions();
        }
        radiationForce = -fvc::snGrad(pr)*beta;
    }
    else if (acousticForceSource == "prescribed")
    {
        radiationForce = -fvc::interpolate(Prad)*fvc::snGrad(alpha1);
    }
    else
    {
        // Face value from the adjoining cells that carry Prad. An interface
        // on a face between two pure cells has no interface cell; there
        // Prad is evaluated at the face centre with the face normal s (the
        // squared terms do not depend on its orientation). P is
        // the mean of the extrapolations from both cells, each with the
        // normal slope rho_side*a_s of its phase, where a_s =
        // invRhof*snGrad(P) is the face flux of the legacy operator.
        // plicTransmission zeroes invRhof on its faces, so the coefficient is
        // rebuilt here; on such a face the transmission flux equals this
        // two-point flux when the owner-neighbour line is normal to the face.
        surfaceScalarField PradF
        (
            IOobject
            (
                "PradF",
                runTime.timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh,
            dimensionedScalar(dimPressure, Zero)
        );

        const scalar omega = twoPi()*f.value();
        const surfaceScalarField invRhoFace
        (
            IOobject
            (
                invRhof.name(),
                runTime.timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::NO_WRITE,
                IOobject::NO_REGISTER
            ),
            1/(alphaf*rhol + (1 - alphaf)*rhog)
        );
        const surfaceScalarField accRe
        (
            acoustic::laplacianFaceFlux(invRhoFace, Pre)/mesh.magSf()
        );
        const surfaceScalarField accIm
        (
            acoustic::laplacianFaceFlux(invRhoFace, Pim)/mesh.magSf()
        );
        const surfaceVectorField gradPreF(fvc::interpolate(fvc::grad(Pre)));
        const surfaceVectorField gradPimF(fvc::interpolate(fvc::grad(Pim)));

        const auto rhoOf = [&](const scalar alpha)
        {
            return alpha > 0.5 ? rhol.value() : rhog.value();
        };

        // P at the face centre from a cell at offset d = Cf - Cc
        const auto extrapolate =
        [&]
        (
            const scalar Pc,
            const vector& d,
            const vector& s,
            const tensor& T,
            const scalar rhoSide,
            const scalar acc,
            const vector& g
        )
        {
            return Pc + (d & (T & g)) + (d & s)*rhoSide*acc;
        };

        const auto faceTraction =
        [&]
        (
            const vector& s,
            const scalar PreO, const scalar PimO, const vector& dO, const scalar rhoO,
            const scalar PreN, const scalar PimN, const vector& dN, const scalar rhoN,
            const scalar aRe, const scalar aIm,
            const vector& gRe, const vector& gIm
        ) -> scalar
        {
            const tensor T(I - sqr(s));
            const scalar pRe =
                0.5*
                (
                    extrapolate(PreO, dO, s, T, rhoO, aRe, gRe)
                  + extrapolate(PreN, dN, s, T, rhoN, aRe, gRe)
                );
            const scalar pIm =
                0.5*
                (
                    extrapolate(PimO, dO, s, T, rhoO, aIm, gIm)
                  + extrapolate(PimN, dN, s, T, rhoN, aIm, gIm)
                );
            return tractionCoeffs
            (
                sqr(pRe) + sqr(pIm),
                (sqr(aRe) + sqr(aIm))/sqr(omega),
                magSqr(T & gRe) + magSqr(T & gIm)
            );
        };

        const labelUList& owner = mesh.owner();
        const labelUList& neighbour = mesh.neighbour();
        const volVectorField& C = mesh.C();
        const surfaceVectorField& Cf = mesh.Cf();
        const surfaceVectorField& Sf = mesh.Sf();
        const surfaceScalarField& magSf = mesh.magSf();

        forAll(neighbour, facei)
        {
            const label own = owner[facei];
            const label nei = neighbour[facei];
            const scalar w = PradSet[own] + PradSet[nei];
            if (w > 0)
            {
                PradF[facei] =
                    (PradSet[own]*Prad[own] + PradSet[nei]*Prad[nei])/w;
            }
            else if (mag(alpha1[own] - alpha1[nei]) > 0.5)
            {
                PradF[facei] = faceTraction
                (
                    Sf[facei]/magSf[facei],
                    Pre[own], Pim[own], Cf[facei] - C[own], rhoOf(alpha1[own]),
                    Pre[nei], Pim[nei], Cf[facei] - C[nei], rhoOf(alpha1[nei]),
                    accRe[facei], accIm[facei],
                    gradPreF[facei], gradPimF[facei]
                );
            }
        }

        forAll(mesh.boundary(), patchi)
        {
            const fvPatch& patch = mesh.boundary()[patchi];
            if (!patch.coupled())
            {
                continue;
            }

            const labelUList& faceCells = patch.faceCells();
            const scalarField setNbr
            (
                PradSet.boundaryField()[patchi].patchNeighbourField()
            );
            const scalarField PradNbr
            (
                Prad.boundaryField()[patchi].patchNeighbourField()
            );
            const scalarField alphaNbr
            (
                alpha1.boundaryField()[patchi].patchNeighbourField()
            );
            const scalarField PreNbr
            (
                Pre.boundaryField()[patchi].patchNeighbourField()
            );
            const scalarField PimNbr
            (
                Pim.boundaryField()[patchi].patchNeighbourField()
            );
            // Owner-to-neighbour cell-centre vector across the coupled face
            const vectorField delta(patch.delta());
            fvsPatchScalarField& pPradF = PradF.boundaryFieldRef()[patchi];

            forAll(faceCells, facei)
            {
                const label celli = faceCells[facei];
                const scalar w = PradSet[celli] + setNbr[facei];
                if (w > 0)
                {
                    pPradF[facei] =
                        (PradSet[celli]*Prad[celli] + setNbr[facei]*PradNbr[facei])
                       /w;
                }
                else if (mag(alpha1[celli] - alphaNbr[facei]) > 0.5)
                {
                    const vector dO
                    (
                        Cf.boundaryField()[patchi][facei] - C[celli]
                    );
                    pPradF[facei] = faceTraction
                    (
                        Sf.boundaryField()[patchi][facei]
                       /magSf.boundaryField()[patchi][facei],
                        Pre[celli], Pim[celli], dO, rhoOf(alpha1[celli]),
                        PreNbr[facei], PimNbr[facei], dO - delta[facei],
                        rhoOf(alphaNbr[facei]),
                        accRe.boundaryField()[patchi][facei],
                        accIm.boundaryField()[patchi][facei],
                        gradPreF.boundaryField()[patchi][facei],
                        gradPimF.boundaryField()[patchi][facei]
                    );
                }
            }
        }

        radiationForce = -PradF*fvc::snGrad(alpha1);

        if (acousticNetForce == "momentumFlux")
        {
            #include "radiationNetForce.H"
        }
    }

    acousticForceDensity = fvc::reconstruct(radiationForce*mesh.magSf());
}
