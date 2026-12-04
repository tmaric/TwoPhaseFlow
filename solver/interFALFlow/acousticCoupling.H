{
    // Acoustic coupling sequence for each outer flow iteration:
    // 1) Recompute the interface areas (and the plicTransmission operators)
    //    and formulation-specific PML coefficients from the sigma field
    //    prepared by setPMLFields.
    // 2) Assemble distributed 2x2 block Helmholtz system with the
    //    acousticHelmholtzFoam helpers:
    //      [ A  -(B1 + B2) ] [Pim] = [bPim]
    //      [ (B1 + B2)  A ] [Pre]   [bPre]
    // 3) Solve with PETSc in distributed mode, check the solution and
    //    scatter it to the fields.
    // 4) Recover the velocity and recompute pr/momFlux to feed the flow-side
    //    forcing terms.
    globalCells.reset(mesh.nCells());
    interfaceModel.computeAreas(alpha1, alphaf, phi, cutFace);
    #include "computePMLCoefs.H"
    interfaceModel.build(sigma, rhol.value(), rhog.value());

    rhoAcoustic == alpha1*rhol + (1 - alpha1)*rhog;
    rhoAcoustic.correctBoundaryConditions();
    compressibility == alpha1*kl + (1 - alpha1)*kg;
    compressibility.correctBoundaryConditions();
    invRhof == 1/(alphaf*rhol + (1 - alphaf)*rhog);
    // Zeroing this coefficient removes both the old implicit face term and
    // its explicit nonorthogonal correction on replaced faces.
    interfaceModel.mask(invRhof);

    volScalarField k2
    (
        IOobject
        (
            "k2",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        // With plicTransmission and mixedCellReaction merge, the off-centre phase
        // of mixed cells acts on neighbours centred in that phase
        sqr(twoPi()*f)*rhoAcoustic
       *interfaceModel.reactionCompressibility(compressibility, kl.value(), kg.value())
    );

    ensurePetscSystem(mesh, globalCells, interfaceModel.operators(), acousticSystem);

    const label nNonOrthogonalCorrectors = pimple.nNonOrthCorr();

    for
    (
        label acousticNonOrthCorr = 0;
        acousticNonOrthCorr <= nNonOrthogonalCorrectors;
        ++acousticNonOrthCorr
    )
    {
        PetscCallAbort(PETSC_COMM_WORLD, MatZeroEntries(acousticSystem.M));
        PetscCallAbort(PETSC_COMM_WORLD, VecSet(acousticSystem.b, 0.0));

        fvScalarMatrix AopPre
        (
            rhoAcoustic*fvm::laplacian(invRhof, Pre)
          + fvm::laplacian(T0, Pre)
          + fvm::Sp(k2 - C0, Pre)
        );

        fvScalarMatrix AopPim
        (
            rhoAcoustic*fvm::laplacian(invRhof, Pim)
          + fvm::laplacian(T0, Pim)
          + fvm::Sp(k2 - C0, Pim)
        );

        fvScalarMatrix B1Pre(fvm::laplacian(T1, Pre));
        fvScalarMatrix B2Pre(fvm::Sp(C1, Pre));
        fvScalarMatrix B1Pim(fvm::laplacian(T1, Pim));
        fvScalarMatrix B2Pim(fvm::Sp(C1, Pim));

        assembleBlockSystem
        (
            acousticSystem.M,
            globalCells,
            AopPim,
            AopPre,
            B1Pre,
            B2Pre,
            B1Pim,
            B2Pim
        );

        insertTransmissionOperators
        (
            acousticSystem.M,
            globalCells,
            interfaceModel.operators(),
            rhoAcoustic
        );

        scalarField bPim;
        scalarField bPre;
        buildRhs
        (
            AopPim,
            AopPre,
            B1Pre,
            B2Pre,
            B1Pim,
            B2Pim,
            bPim,
            bPre
        );

        setBlockRhs(acousticSystem.b, bPim, bPre);

        PetscCallAbort(PETSC_COMM_WORLD, MatAssemblyBegin(acousticSystem.M, MAT_FINAL_ASSEMBLY));
        PetscCallAbort(PETSC_COMM_WORLD, MatAssemblyEnd(acousticSystem.M, MAT_FINAL_ASSEMBLY));
        PetscCallAbort(PETSC_COMM_WORLD, VecAssemblyBegin(acousticSystem.b));
        PetscCallAbort(PETSC_COMM_WORLD, VecAssemblyEnd(acousticSystem.b));

        const scalarField previousPre(Pre.primitiveField());
        const scalarField previousPim(Pim.primitiveField());
        PetscCallAbort
        (
            PETSC_COMM_WORLD,
            KSPSolve(acousticSystem.ksp, acousticSystem.b, acousticSystem.x)
        );
        verifyPetscSolution
        (
            acousticSystem.M, acousticSystem.x, acousticSystem.b, acousticSystem.ksp
        );
        scatterBlockSolution(acousticSystem.x, globalCells, Pim, Pre);

        Pre.correctBoundaryConditions();
        Pim.correctBoundaryConditions();
        const scalar change = Foam::sqrt
        (
            gSum(sqr(Pre.primitiveField()-previousPre)+sqr(Pim.primitiveField()-previousPim))
           /max(gSum(sqr(Pre.primitiveField())+sqr(Pim.primitiveField())),scalar(VSMALL))
        );
        Info<< "Acoustic nonorthogonal change=" << change << nl;
    }

    // Velocity recovery as in acousticHelmholtzFoam. The recovered cells are
    // reselected at every solve because the interface moves.
    volVectorField Ure
    (
        "Ure",
        1/(twoPi()*f*rhoAcoustic)*fvc::grad(Pim)
    );
    volVectorField Uim
    (
        "Uim",
       -1/(twoPi()*f*rhoAcoustic)*fvc::grad(Pre)
    );
    if (faceFluxRecovery)
    {
        const boolList recoveryCells
        (
            velocityRecovery == "interfaceCells"
          ? acoustic::interfaceVelocityCells(alpha1, alphaf, mixedTol)
          : boolList(mesh.nCells(), true)
        );
        const volVectorField recoveredRe
        (
            acoustic::reconstructPressureAcceleration
            (
                acoustic::laplacianFaceFlux(invRhof, Pim)(), invRhof, alpha1, mixedTol
            )/(twoPi()*f)
        );
        const volVectorField recoveredIm
        (
           -acoustic::reconstructPressureAcceleration
            (
                acoustic::laplacianFaceFlux(invRhof, Pre)(), invRhof, alpha1, mixedTol
            )/(twoPi()*f)
        );
        forAll(recoveryCells, celli)
        {
            if (recoveryCells[celli])
            {
                Ure[celli] = recoveredRe[celli];
                Uim[celli] = recoveredIm[celli];
            }
        }
        // Boundary faces of recovered cells take the recovered value
        forAll(Ure.boundaryField(), patchi)
        {
            const labelUList& faceCells = mesh.boundary()[patchi].faceCells();
            fvPatchVectorField& pRe = Ure.boundaryFieldRef()[patchi];
            fvPatchVectorField& pIm = Uim.boundaryFieldRef()[patchi];
            forAll(faceCells, facei)
            {
                if (recoveryCells[faceCells[facei]])
                {
                    pRe[facei] = recoveredRe.boundaryField()[patchi][facei];
                    pIm[facei] = recoveredIm.boundaryField()[patchi][facei];
                }
            }
        }
    }

    const volScalarField pSq("pSq", Pre*Pre + Pim*Pim);
    const volScalarField uSq("uSq", (Ure & Ure) + (Uim & Uim));

    Pa == Foam::sqrt(pSq);
    Ua == Foam::sqrt(uSq);

    pr == 0.25*compressibility*pSq
        - 0.25*rhoAcoustic*uSq;
    momFlux == 0.5*rhoAcoustic*(Ure*Ure + Uim*Uim);

    if (acousticForceModel == "interfaceTraction")
    {
        #include "computeRadiationTraction.H"
    }
}
