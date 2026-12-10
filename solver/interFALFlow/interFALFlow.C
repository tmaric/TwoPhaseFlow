/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2019-2020 OpenCFD Ltd.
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

Application
   interFALFlow

Description
    Two-phase VOF solver coupled to a frequency-domain acoustic block solve.
    Flow equations run on the decomposed mesh; the acoustic block is also
    assembled/solved with PETSc in distributed form using processor-interface
    contributions from the decomposed OpenFOAM operators.

Author
    Chuanchao Xu  MMA, TU Darmstadt
    Email: xu@mma.tu-darmstadt.de
SourceFiles
    interFALFlow.C
\*---------------------------------------------------------------------------*/

#include "advectionSchemes.H"
#include <petscksp.h>
#include "fvCFD.H"
#include "dynamicFvMesh.H"
#include "isoAdvection.H"
#include "EulerDdtScheme.H"
#include "localEulerDdtScheme.H"
#include "CrankNicolsonDdtScheme.H"
#include "subCycle.H"
#include "immiscibleIncompressibleTwoPhaseMixture.H"
#include "turbulentTransportModel.H"
#include "pimpleControl.H"
#include "fvOptions.H"
#include "CorrectPhi.H"
#include "fvcSmooth.H"
#include "surfaceForces.H"
#include "cutFaceAdvect.H"
#include "surfaceIteratorPLIC.H"
#include "reconstructionSchemes.H"
#include "upwind.H"
#include "emptyPolyPatch.H"
#include "wedgePolyPatch.H"
#include "processorPolyPatch.H"
#include "processorLduInterface.H"
#include "processorCyclicPolyPatch.H"
#include "symmetryPlanePolyPatch.H"
#include "symmetryPolyPatch.H"
#include "syncTools.H"
#include "regionSplit.H"
#include "scalarMatrices.H"
#include "acousticBlockPetsc.H"
#include "reconstructPressureAcceleration.H"
#include "interpolationCellPoint.H"
#include "radiationTraction.H"
#include "indexedOctree.H"
#include "treeDataPoint.H"
#include "SVD.H"
#include "radiationTractionFit.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Solver for two incompressible, isothermal immiscible fluids"
        " using isoAdvector phase-fraction based interface capturing.\n"
        "With optional mesh motion and mesh topology changes including"
        " adaptive re-meshing.\n"
        "Acoustic-flow coupling for interFALFlow.\n"
        "Acoustics are assembled/solved in distributed PETSc mode."
    );

    Foam::argList::addBoolOption
    (
        "overwrite",
        "Update and overwrite the existing mesh useful for adaptive mesh refinement"
    );

    #include "postProcess.H"

    #include "addCheckCaseOptions.H"
    #include "setRootCaseLists.H"
    #include "createTime.H"
    #include "createDynamicFvMesh.H"
    #include "initContinuityErrs.H"
    #include "createDyMControls.H"
    #include "createFields.H"
    
    #include "initCorrectPhi.H"
    #include "createUfIfPresent.H"

    const bool overwrite = args.found("overwrite");

    turbulence->validate();

    #include "CourantNo.H"
    #include "setInitialDeltaT.H"

    // Interface method of the acoustic operator, selected as in
    // acousticHelmholtzFoam by the acousticInterface dictionary of
    // system/fvSchemes (default legacy/legacy). Areas and transmission
    // operators are rebuilt at every acoustic solve because the interface
    // moves.
    globalIndex globalCells(mesh.nCells());
    acoustic::acousticInterface interfaceModel(mesh, globalCells);

    // Velocity recovery, as in acousticHelmholtzFoam. The cell-centred Gauss
    // gradient divided by the cell density is wrong beside a gas-liquid
    // interface; there the velocity is reconstructed from the face fluxes of
    // the solved pressure operator, with density weights in mixed cells.
    //   gaussGradient:  Gauss gradient everywhere
    //   interfaceCells: face-flux recovery in mixed cells and cells beside the
    //                   interface, Gauss gradient elsewhere (default)
    //   allCells:       face-flux recovery everywhere
    // Mixed cells are those the PLIC reconstruction treats as interface cells.
    // plicTransmission carries the flux of its interface faces in a separate
    // operator and keeps the Gauss gradient.
    const word velocityRecovery
    (
        transportProperties.getOrDefault<word>("velocityRecovery", "interfaceCells")
    );
    if
    (
        velocityRecovery != "gaussGradient"
     && velocityRecovery != "interfaceCells"
     && velocityRecovery != "allCells"
    )
    {
        FatalIOErrorInFunction(transportProperties)
            << "velocityRecovery " << velocityRecovery << " unknown; valid: "
            << "gaussGradient interfaceCells allCells" << exit(FatalIOError);
    }
    const scalar mixedTol =
        advector->surf().modelDict().getOrDefault<scalar>("surfCellTol", 1e-8);
    const bool faceFluxRecovery =
        velocityRecovery != "gaussGradient" && !interfaceModel.transmission();
    if (interfaceModel.transmission() && velocityRecovery != "gaussGradient")
    {
        WarningInFunction
            << "flux plicTransmission: the velocity is the Gauss gradient "
            << "divided by the cell density, not the face-flux recovery."
            << nl << endl;
    }
    Info<< "Velocity recovery: " << velocityRecovery
        << (faceFluxRecovery ? "" : " (Gauss gradient)") << nl << endl;

    #include "createAcousticForce.H"

    PetscCallAbort(PETSC_COMM_WORLD, PetscInitialize(&argc, &argv, nullptr, nullptr));
    AcousticPetscSystem acousticSystem;

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
    Info<< "\nStarting time loop\n" << endl;

    while (runTime.run())
    {
        #include "readDyMControls.H"
        #include "CourantNo.H"
        #include "alphaCourantNo.H"
        #include "setDeltaT.H"

        ++runTime;

        if(overwrite)
        {
            runTime.setTime(runTime.value() - runTime.deltaTValue(), 1);
            runTime.writeAndEnd();
        }

        Info<< "Time = " << runTime.timeName() << nl << endl;
        // --- Pressure-velocity PIMPLE corrector loop
        while (pimple.loop())
        {
            if (pimple.firstIter() || moveMeshOuterCorrectors)
            {
                advector->surf().reconstruct();

                mesh.update();

                if (mesh.changing())
                {
                    // Update mapped interface and dependent material fields
                    advector->surf().mapAlphaField();
                    alpha2 = 1.0 - alpha1;
                    alpha2.correctBoundaryConditions();
                    rho == alpha1*rho1 + alpha2*rho2;
                    rho.correctBoundaryConditions();
                    rho.oldTime() = rho;
                    alpha2.oldTime() = alpha2;

                    MRF.update();

                    if (correctPhi)
                    {
                        // Calculate absolute flux from mapped surface velocity
                        phi = mesh.Sf() & Uf();

                        #include "correctPhi.H"

                        // Make the flux relative to the mesh motion
                        fvc::makeRelative(phi, U);

                        mixture.correct();
                    }

                    if (checkMeshCourantNo)
                    {
                        #include "meshCourantNo.H"
                    }
                }
            }

            if (overwrite)
            {
                continue;
            }

            #include "alphaControls.H"
            #include "alphaEqnSubCycle.H"
            #include "computeBeta.H"

            mixture.correct();

            surfForces.correct();

            if (pimple.frozenFlow())
            {
                continue;
            }

            if (acousticForceSource == "acoustic")
            {
                #include "acousticCoupling.H"
            }

            #include "radiationForce.H"

            #include "UEqn.H"

            // Pressure corrector loop
            while (pimple.correct())
            {
                #include "pEqn.H"
            }

            if (pimple.turbCorr())
            {
                turbulence->correct();
            }
        }

        runTime.write();

        runTime.printExecutionTime(Info);
    }

    destroyPetscSystem(acousticSystem);
    PetscCallAbort(PETSC_COMM_WORLD, PetscFinalize());

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
