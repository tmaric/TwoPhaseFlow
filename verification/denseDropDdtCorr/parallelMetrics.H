// Rebuild the 1 m translation of the discrete initial field once. Use
// physical cell centres so the comparison is independent of processor order.
scalarField translatedAlpha(mesh.nCells(), Zero);
{
    const label total = returnReduce(mesh.nCells(), sumOp<label>());
    const label n = label(std::lround(std::cbrt(0.5*total)));
    if (total != 2*n*n*n)
    {
        FatalErrorInFunction << "Expected an N x N x 2N mesh" << exit(FatalError);
    }
    scalarField start(total, Zero);
    labelList owners(total, Zero);
    labelList slot(mesh.nCells());
    forAll(slot, i)
    {
        const vector x = n*mesh.C()[i];
        const label a = label(x.x()), b = label(x.y()), c = label(x.z());
        if (a<0 || a>=n || b<0 || b>=n || c<0 || c>=2*n
         || mag(x-vector(a+0.5,b+0.5,c+0.5))>1e-7)
        {
            FatalErrorInFunction << "Unexpected cell centre " << x << exit(FatalError);
        }
        slot[i] = a+n*(b+n*c);
        ++owners[slot[i]];
        start[slot[i]] = alpha1[i];
    }
    reduce(owners.data(), total, sumOp<label>(), UPstream::msgType());
    if (min(owners)!=1 || max(owners)!=1)
    {
        FatalErrorInFunction << "Invalid ownership for translated field" << exit(FatalError);
    }
    reduce(start.data(), total, sumOp<scalar>(), UPstream::msgType());
    forAll(slot, i) translatedAlpha[i]=start[(slot[i]+total/2)%total];
    Info<< "denseDrop grid=" << n << " ranks=" << Pstream::nProcs() << endl;
}
autoPtr<OFstream> metricsStream;
if (Pstream::master())
{
    metricsStream.reset(new OFstream("metrics.tsv"));
    metricsStream().precision(17);
    metricsStream()<< "time\tvolume\tmass\tpx\tpy\tpz\tarea\tz\tmaxSpeed\tminAlpha\tmaxAlpha\tL1end" << endl;
}
auto observe = [&]()
{
    const auto& normals = mesh.lookupObject<volVectorField>("interfaceNormal.water");
    const auto& volumes = mesh.V();
    scalar vol=0, mass=0, area=0, zMoment=0, maxSpeed=0, lo=1, hi=0, l1=0;
    vector mom(Zero);
    const bool finalSample = mag(runTime.value() - 0.1) < 1e-10;
    forAll(translatedAlpha, i)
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
            l1 += v*mag(a-translatedAlpha[i]);
        }
    }
    reduce(vol, sumOp<scalar>());
    reduce(mass, sumOp<scalar>());
    reduce(mom, sumOp<vector>());
    reduce(area, sumOp<scalar>());
    reduce(zMoment, sumOp<scalar>());
    reduce(maxSpeed, maxOp<scalar>());
    reduce(lo, minOp<scalar>());
    reduce(hi, maxOp<scalar>());
    if (finalSample) reduce(l1, sumOp<scalar>());
    if (!Pstream::master()) return;
    OFstream& metrics = metricsStream();
    metrics << runTime.value() << tab << vol << tab << mass << tab
        << mom.x() << tab << mom.y() << tab << mom.z() << tab
        << area << tab << zMoment/max(vol, VSMALL) << tab << maxSpeed
        << tab << lo << tab << hi << tab;
    if (finalSample) metrics << l1;
    else metrics << "NA";
    metrics << endl;
};
observe();
