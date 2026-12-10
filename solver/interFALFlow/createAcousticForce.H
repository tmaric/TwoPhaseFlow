// Acoustic radiation force on the flow, from transportProperties:
//   acousticForce
//   {
//       model               maskedGradient;  // or interfaceTraction
//       normalMomentumFlux  on;              // interfaceTraction only
//       source              acoustic;        // or prescribed
//       netForce            traction;        // or momentumFlux
//       netForceBox         (0 1.6e-3 -1) (2e-3 5.6e-3 1); // momentumFlux
//   }
// maskedGradient:    -beta*snGrad(pr) on the faces of interface cells.
// interfaceTraction: -Prad*snGrad(alpha), with the normal traction Prad of
//                    radiationTraction.H, placed like surface tension.
// prescribed:        Prad is read from the start time and the acoustic
//                    solve is skipped; maskedGradient then uses
//                    pr = Prad*alpha.
// netForce:          net force of the interface traction on the drop:
//                    as the traction gives it (traction), or the flux of
//                    the mean acoustic momentum through the surface of
//                    netForceBox, a box in the gas around the drop
//                    (momentumFlux; interfaceTraction, source acoustic;
//                    radiationNetForce.H). The box flux is the small
//                    difference of large fluxes through opposite sides
//                    and depends on where the box surface lies: keep it
//                    in the fine cells around the drop, well away from
//                    coarser cells, and check that a second box gives the
//                    same force.
const dictionary acousticForceDict
(
    transportProperties.subOrEmptyDict("acousticForce")
);
const word acousticForceModel
(
    acousticForceDict.getOrDefault<word>("model", "maskedGradient")
);
const bool normalMomentumFlux
(
    acousticForceDict.getOrDefault<bool>("normalMomentumFlux", true)
);
const word acousticForceSource
(
    acousticForceDict.getOrDefault<word>("source", "acoustic")
);
if
(
    acousticForceModel != "maskedGradient"
 && acousticForceModel != "interfaceTraction"
)
{
    FatalIOErrorInFunction(transportProperties)
        << "acousticForce model " << acousticForceModel << " unknown; valid: "
        << "maskedGradient interfaceTraction" << exit(FatalIOError);
}
if (acousticForceSource != "acoustic" && acousticForceSource != "prescribed")
{
    FatalIOErrorInFunction(transportProperties)
        << "acousticForce source " << acousticForceSource << " unknown; "
        << "valid: acoustic prescribed" << exit(FatalIOError);
}
const word acousticNetForce
(
    acousticForceDict.getOrDefault<word>("netForce", "traction")
);
if (acousticNetForce != "traction" && acousticNetForce != "momentumFlux")
{
    FatalIOErrorInFunction(transportProperties)
        << "acousticForce netForce " << acousticNetForce << " unknown; "
        << "valid: traction momentumFlux" << exit(FatalIOError);
}
boundBox netForceBox;
if (acousticNetForce == "momentumFlux")
{
    if
    (
        acousticForceModel != "interfaceTraction"
     || acousticForceSource != "acoustic"
    )
    {
        FatalIOErrorInFunction(transportProperties)
            << "acousticForce netForce momentumFlux needs model "
            << "interfaceTraction and source acoustic" << exit(FatalIOError);
    }
    netForceBox = acousticForceDict.get<boundBox>("netForceBox");
    if (!netForceBox.good())
    {
        FatalIOErrorInFunction(transportProperties)
            << "acousticForce netForceBox " << netForceBox << " is empty"
            << exit(FatalIOError);
    }
}
Info<< "Acoustic force: " << acousticForceModel << ", source "
    << acousticForceSource;
if (acousticForceModel == "interfaceTraction")
{
    Info<< ", normalMomentumFlux " << normalMomentumFlux;
}
if (acousticNetForce == "momentumFlux")
{
    Info<< ", net force momentumFlux through the box " << netForceBox;
}
Info<< nl << endl;

#include "createRadiationNetForce.H"

const radiationTractionCoeffs tractionCoeffs
(
    rhol.value(),
    rhog.value(),
    kl.value(),
    kg.value(),
    twoPi()*f.value(),
    normalMomentumFlux
);

IOobject PradIO
(
    "Prad",
    runTime.timeName(),
    mesh,
    IOobject::READ_IF_PRESENT,
    IOobject::AUTO_WRITE
);
if
(
    acousticForceSource == "prescribed"
 && !PradIO.typeHeaderOk<volScalarField>(true)
)
{
    FatalErrorInFunction
        << "acousticForce source prescribed needs the field Prad in "
        << runTime.timeName() << exit(FatalError);
}
volScalarField Prad(PradIO, mesh, dimensionedScalar(dimPressure, Zero));

// 1 in the cells that carry an interface traction
volScalarField PradSet
(
    IOobject
    (
        "PradSet",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar(dimless, Zero)
);

surfaceScalarField radiationForce
(
    IOobject
    (
        "radiationForce",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar(dimPressure/dimLength, Zero)
);

// Force density passed to the momentum equation, for diagnostics
volVectorField acousticForceDensity
(
    IOobject
    (
        "acousticForceDensity",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedVector(dimPressure/dimLength, Zero)
);
