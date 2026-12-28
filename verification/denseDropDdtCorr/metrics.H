// Read-only diagnostics for the serial, uniform, x-fastest blockMesh case.
// Observe the solver's existing PLIC polygons. A fresh reconstruction here
// would change the initial guess used by the next advection step.
if (Pstream::parRun())
{
    FatalErrorInFunction << "This diagnostic requires the original serial mesh."
        << exit(FatalError);
}
const scalarField initialAlpha(alpha1.primitiveField());
const label halfMesh = mesh.nCells()/2;
for (label i = 0; i < halfMesh; ++i)
{
    if (mag(mesh.C()[i+halfMesh] - mesh.C()[i] - vector(0,0,1)) > 1e-10)
    {
        FatalErrorInFunction << "Expected two matching halves along z"
            << exit(FatalError);
    }
}
OFstream metrics("metrics.tsv");
metrics.precision(17);
metrics << "time\tvolume\tmass\tpx\tpy\tpz\tarea\tz\tmaxSpeed\tminAlpha\tmaxAlpha\tL1end" << endl;
auto observe = [&]()
{
    const auto& normals = mesh.lookupObject<volVectorField>("interfaceNormal.water");
    const auto& volumes = mesh.V();
    scalar vol=0, mass=0, area=0, zMoment=0, maxSpeed=0, lo=1, hi=0, l1=0;
    vector mom(Zero);
    const bool finalSample = mag(runTime.value() - 0.1) < 1e-10;
    forAll(initialAlpha, i)
    {
        const scalar a = alpha1[i];
        const scalar v = volumes[i];
        vol += a*v;
        mass += rho[i]*v;
        mom += rho[i]*v*U[i];
        area += mag(normals[i]);
        zMoment += a*v*mesh.C()[i].z();
        maxSpeed = max(maxSpeed, mag(U[i]));
        lo = min(lo,a);
        hi = max(hi,a);
        if (finalSample)
        {
            l1 += v*mag(a-initialAlpha[(i+halfMesh)%mesh.nCells()]);
        }
    }
    metrics << runTime.value() << tab << vol << tab << mass << tab
        << mom.x() << tab << mom.y() << tab << mom.z() << tab
        << area << tab << zMoment/max(vol, VSMALL) << tab << maxSpeed
        << tab << lo << tab << hi << tab;
    if (finalSample) metrics << l1;
    else metrics << "NA";
    metrics << endl;
};
observe();
