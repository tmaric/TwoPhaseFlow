{
    // netForce momentumFlux: set the net force of the interface traction on
    // the drop in netForceBox, in its free directions
    // (createRadiationNetForce.H), to the flux of the mean acoustic
    // momentum through the box surface,
    //     F = -sum_box V div(pr I + momFlux)
    // (inner faces cancel). The box flux moves smoothly with the drop; the
    // traction's own net force jumps as the interface crosses cells. Adds
    // lambda.(x - xc)/|x - xc| to the face traction of the box, xc the
    // liquid centroid. The box surface must lie in the gas; a box holding
    // several drops is left as it is.
    const scalarField& V = mesh.V();
    const volVectorField& C = mesh.C();
    const labelUList& owner = mesh.owner();
    const labelUList& neighbour = mesh.neighbour();
    const label nInternal = mesh.nInternalFaces();
    const polyBoundaryMesh& patches = mesh.boundaryMesh();

    labelList inBox(mesh.nCells(), 0);
    labelList bulk(mesh.nCells(), 0);
    forAll(inBox, celli)
    {
        inBox[celli] = netForceBox.contains(C[celli]);
        bulk[celli] = inBox[celli] && alpha1[celli] > 0.5;
    }
    labelList inBoxNbr;
    labelList bulkNbr;
    scalarList alphaNbr;
    syncTools::swapBoundaryCellList(mesh, inBox, inBoxNbr);
    syncTools::swapBoundaryCellList(mesh, bulk, bulkNbr);
    syncTools::swapBoundaryCellList(mesh, alpha1.primitiveField(), alphaNbr);

    // Liquid on the box surface, and the faces between bulk liquid and the
    // rest for the bodies of bulk liquid (alpha > 0.5) in the box
    label nSurface = 0;
    boolList bulkFace(mesh.nFaces(), false);
    forAll(neighbour, facei)
    {
        const label own = owner[facei];
        const label nei = neighbour[facei];
        if
        (
            inBox[own] != inBox[nei]
         && max(alpha1[own], alpha1[nei]) > 1e-8
        )
        {
            ++nSurface;
        }
        bulkFace[facei] = bulk[own] != bulk[nei];
    }
    forAll(inBoxNbr, bFacei)
    {
        const label facei = nInternal + bFacei;
        const label own = owner[facei];
        if
        (
            inBox[own] != inBoxNbr[bFacei]
         && max(alpha1[own], alphaNbr[bFacei]) > 1e-8
        )
        {
            ++nSurface;
        }
        bulkFace[facei] = bulk[own] != bulkNbr[bFacei];
    }
    if (returnReduce(nSurface, sumOp<label>()))
    {
        FatalErrorInFunction
            << "acousticForce netForce momentumFlux: liquid (alpha > 1e-8) "
            << "on the surface of netForceBox " << netForceBox
            << "; the box must contain the whole drop" << exit(FatalError);
    }

    const regionSplit bodies(mesh, bulkFace);
    label bodyMin = labelMax;
    label bodyMax = -1;
    scalar Vl = 0;
    vector Ml(Zero);
    forAll(V, celli)
    {
        if (inBox[celli])
        {
            Vl += alpha1[celli]*V[celli];
            Ml += alpha1[celli]*V[celli]*C[celli];
        }
        if (bulk[celli])
        {
            bodyMin = min(bodyMin, bodies[celli]);
            bodyMax = max(bodyMax, bodies[celli]);
        }
    }
    reduce(Vl, sumOp<scalar>());
    reduce(Ml, sumOp<vector>());
    reduce(bodyMin, minOp<label>());
    reduce(bodyMax, maxOp<label>());
    if (bodyMax < 0)
    {
        FatalErrorInFunction
            << "acousticForce netForce momentumFlux: no liquid (alpha > 0.5) "
            << "in netForceBox " << netForceBox << exit(FatalError);
    }

    // Centroid of the whole drop: on the axis of a wedge, on a symmetry
    // plane that cuts the drop
    point xc(Ml/Vl);
    if (netForceWedge)
    {
        xc = netForceAxisPoint
           + ((xc - netForceAxisPoint) & netForceAxis)*netForceAxis;
    }
    for (const label patchi : netForceSymPatches)
    {
        const symmetryPlanePolyPatch& sp =
            refCast<const symmetryPlanePolyPatch>(patches[patchi]);
        label cut = 0;
        forAll(sp, i)
        {
            if (bulk[sp.faceCells()[i]])
            {
                cut = 1;
            }
        }
        if (returnReduce(cut, maxOp<label>()))
        {
            const vector n(sp.n()/mag(sp.n()));
            const point p0
            (
                gSum(sp.faceCentres()*sp.magFaceAreas())
               /gSum(sp.magFaceAreas())
            );
            xc -= ((xc - p0) & n)*n;
        }
    }

    Info<< "Acoustic net force: drop at " << xc << " volume " << Vl;
    if (bodyMin != bodyMax)
    {
        Info<< ", several drops in netForceBox, not corrected" << endl;
    }
    else
    {
        // Net force of the box cells for a face force, as the momentum
        // equation applies it
        auto boxForce = [&](const surfaceScalarField& faceForce)
        {
            const volVectorField F
            (
                fvc::reconstruct(faceForce*mesh.magSf())
            );
            vector sum(Zero);
            forAll(V, celli)
            {
                if (inBox[celli])
                {
                    sum += V[celli]*F[celli];
                }
            }
            return returnReduce(sum, sumOp<vector>());
        };

        const volVectorField divT
        (
            fvc::surfaceIntegrate
            (
                mesh.Sf()*fvc::interpolate(pr)
              + (mesh.Sf() & fvc::interpolate(momFlux))
            )
        );
        vector Fmf(Zero);
        forAll(V, celli)
        {
            if (inBox[celli])
            {
                Fmf -= V[celli]*divT[celli];
            }
        }
        reduce(Fmf, sumOp<vector>());
        const vector F0(boxForce(radiationForce));

        // Traction per free direction: (x - xc).e/|x - xc| in the box
        const label nDirs = netForceDirs.size();
        PtrList<surfaceScalarField> tw(nDirs);
        scalarSquareMatrix A(nDirs, Zero);
        scalarList lambda(nDirs, Zero);
        forAll(tw, k)
        {
            volScalarField w
            (
                IOobject
                (
                    "netForceW" + Foam::name(k),
                    runTime.timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE,
                    IOobject::NO_REGISTER
                ),
                mesh,
                dimensionedScalar(dimless, Zero)
            );
            forAll(w, celli)
            {
                if (inBox[celli])
                {
                    const vector d(C[celli] - xc);
                    w[celli] = (d & netForceDirs[k])/max(mag(d), SMALL);
                }
            }
            w.correctBoundaryConditions();
            tw.set
            (
                k,
                new surfaceScalarField
                (
                    -fvc::interpolate(w)*fvc::snGrad(alpha1)
                )
            );
            const vector Fw(boxForce(tw[k]));
            forAll(lambda, j)
            {
                A(j, k) = netForceDirs[j] & Fw;
            }
        }
        forAll(lambda, j)
        {
            lambda[j] = netForceDirs[j] & (Fmf - F0);
        }
        LUsolve(A, lambda);
        bool ok = true;
        forAll(lambda, k)
        {
            ok = ok && std::isfinite(lambda[k]);
        }

        Info<< " traction " << F0 << " momentum flux " << Fmf;
        if (ok)
        {
            forAll(tw, k)
            {
                radiationForce +=
                    dimensionedScalar(dimPressure, lambda[k])*tw[k];
            }
            Info<< " lambda " << lambda << " after "
                << boxForce(radiationForce) << endl;
        }
        else
        {
            Info<< ", singular, not corrected" << endl;
        }
    }
}
