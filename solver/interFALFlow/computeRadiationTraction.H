{
    // Prad in the interface cells, at the PLIC centroid x_G with the normal
    // n from the liquid into the gas. The reconstruction is current
    // (acousticInterface::computeAreas); its normal is an area vector pointing into the
    // liquid.
    //
    // P has a kink at the interface: its normal slope rho_side*a_n, with the
    // continuous normal acceleration a_n = (1/rho) dP/dn, differs between the
    // phases, and the discrete field may place the kink slightly off the PLIC
    // plane. Cell gradients taken across it are spoilt, which matters most
    // near a nearly rigid drop, where V_n is a small fraction of the gas
    // tangential velocity. Each phase is therefore fitted on its own: the
    // pure cells of the phase within 3 cell sizes of x_G, by a quadratic in
    // the local frame (s, t_k), s = (x - x_G).n, extrapolated to x_G. The
    // continuous quantities of radiationTraction.H are combined from both
    // sides by their sensitivity: an offset d of the kink changes the value
    // and tangential gradient of a side by rho_side*a_n*d, so P and grad_t P
    // are weighted by 1/rho_side^2; a gradient error e changes
    // a_n = G_n/rho_side by e/rho_side, so a_n is weighted by rho_side^2.
    // For equal densities this is the mean of both sides. A phase whose
    // cells do not determine a quadratic well is fitted linearly; without
    // well-posed fits of both phases the cell evaluation is kept (P
    // extrapolated with the slope of the phase of the cell centre, V_n and
    // grad_t P from the cell). In the velocity convention of
    // acousticCoupling.H (1/rho) grad Pre = -omega Uim and
    // (1/rho) grad Pim = omega Ure.
    const reconstructionSchemes& surf = advector->surf();
    const volVectorField& plicNormal = surf.normal();
    const volVectorField& plicCentre = surf.centre();
    const volVectorField& C = mesh.C();
    const scalar omega = twoPi()*f.value();
    const labelUList& owner = mesh.owner();
    const labelUList& neighbour = mesh.neighbour();

    const volVectorField gradPre(fvc::grad(Pre));
    const volVectorField gradPim(fvc::grad(Pim));

    // Data cells: pure cells within four face layers of an interface cell,
    // here and on the neighbouring processors
    volScalarField band
    (
        IOobject
        (
            "radiationTractionBand",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar(dimless, Zero)
    );
    forAll(band, celli)
    {
        if (mag(plicNormal[celli]) > 0)
        {
            band[celli] = 1;
        }
    }
    for (label layer = 0; layer < 4; ++layer)
    {
        band.correctBoundaryConditions();
        scalarField next(band.primitiveField());
        forAll(neighbour, facei)
        {
            if (band[owner[facei]] > 0 || band[neighbour[facei]] > 0)
            {
                next[owner[facei]] = 1;
                next[neighbour[facei]] = 1;
            }
        }
        forAll(mesh.boundary(), patchi)
        {
            if (!mesh.boundary()[patchi].coupled())
            {
                continue;
            }
            const scalarField bandNbr
            (
                band.boundaryField()[patchi].patchNeighbourField()
            );
            const labelUList& faceCells = mesh.boundary()[patchi].faceCells();
            forAll(faceCells, facei)
            {
                if (bandNbr[facei] > 0)
                {
                    next[faceCells[facei]] = 1;
                }
            }
        }
        band.primitiveFieldRef() = next;
    }

    DynamicField<point> dataC;
    DynamicField<scalar> dataPre;
    DynamicField<scalar> dataPim;
    DynamicField<scalar> dataLiquid;
    forAll(band, celli)
    {
        if
        (
            band[celli] > 0
         && (alpha1[celli] < mixedTol || alpha1[celli] > 1 - mixedTol)
        )
        {
            dataC.append(C[celli]);
            dataPre.append(Pre[celli]);
            dataPim.append(Pim[celli]);
            dataLiquid.append(alpha1[celli] > 0.5 ? 1 : 0);
        }
    }
    if (Pstream::parRun())
    {
        const labelList procs(radiationTractionFit::neighbourProcs(mesh));
        radiationTractionFit::appendFromNeighbours(procs, dataC);
        radiationTractionFit::appendFromNeighbours(procs, dataPre);
        radiationTractionFit::appendFromNeighbours(procs, dataPim);
        radiationTractionFit::appendFromNeighbours(procs, dataLiquid);
    }

    autoPtr<indexedOctree<treeDataPoint>> dataTree;
    if (dataC.size())
    {
        treeBoundBox bb(dataC);
        bb.min() -= point::uniform(1e-8);
        bb.max() += point::uniform(1e-8);
        dataTree.reset
        (
            new indexedOctree<treeDataPoint>
            (
                treeDataPoint(dataC),
                bb,
                8,
                10,
                3.0
            )
        );
    }

    const List<vector> basis(radiationTractionFit::activeBasis(mesh));

    Prad = dimensionedScalar(dimPressure, Zero);
    PradSet = dimensionedScalar(dimless, Zero);
    label nInterface = 0;
    label nCellEvaluation = 0;

    forAll(Prad, celli)
    {
        const scalar area = mag(plicNormal[celli]);
        if (area == 0)
        {
            continue;
        }
        ++nInterface;
        PradSet[celli] = 1;

        const point& xG = plicCentre[celli];

        // Normal and tangents in the directions of the solution
        vector n(Zero);
        for (const vector& b : basis)
        {
            n -= (plicNormal[celli] & b)*b;
        }
        n /= mag(n) + VSMALL;
        DynamicList<vector> tangents(2);
        for (const vector& b : basis)
        {
            vector t(b - (b & n)*n);
            for (const vector& u : tangents)
            {
                t -= (t & u)*u;
            }
            if (mag(t) > 1e-6)
            {
                tangents.append(t/mag(t));
            }
        }

        // Cell size: twice the largest centre-to-face distance in the
        // directions of the solution
        scalar h = 0;
        for (const label facei : mesh.cells()[celli])
        {
            const vector d(mesh.faceCentres()[facei] - C[celli]);
            scalar dActive = 0;
            for (const vector& b : basis)
            {
                dActive += sqr(d & b);
            }
            h = max(h, Foam::sqrt(dActive));
        }
        h *= 2;

        labelList points;
        if (dataTree)
        {
            points = dataTree->findSphere(xG, sqr(3*h));
        }

        // Fit of one phase: value and gradient (s, t_k components) at x_G
        const label nDim = 1 + tangents.size();
        const label nQuad = nDim*(nDim + 1)/2;
        const auto fitSide =
        [&]
        (
            const bool liquid,
            scalar& pRe,
            scalar& pIm,
            scalarList& gRe,
            scalarList& gIm
        ) -> bool
        {
            DynamicList<label> rows(points.size());
            for (const label pointi : points)
            {
                if ((dataLiquid[pointi] > 0) == liquid)
                {
                    rows.append(pointi);
                }
            }
            // Quadratic if the cells determine it well, else linear
            for (const bool quad : {true, false})
            {
                const label nCols = 1 + nDim + (quad ? nQuad : 0);
                if (rows.size() < nCols + 2)
                {
                    continue;
                }

                scalarRectangularMatrix A(rows.size(), nCols, Zero);
                scalarField bRe(rows.size());
                scalarField bIm(rows.size());
                forAll(rows, rowi)
                {
                    const label pointi = rows[rowi];
                    const vector delta(dataC[pointi] - xG);
                    scalarList xi(nDim);
                    xi[0] = (delta & n)/h;
                    forAll(tangents, k)
                    {
                        xi[k + 1] = (delta & tangents[k])/h;
                    }
                    const scalar w =
                        Foam::sqrt(1/(0.25 + magSqr(delta)/sqr(h)));

                    label col = 0;
                    A(rowi, col++) = w;
                    for (label a = 0; a < nDim; ++a)
                    {
                        A(rowi, col++) = w*xi[a];
                    }
                    if (quad)
                    {
                        for (label a = 0; a < nDim; ++a)
                        {
                            for (label b = a; b < nDim; ++b)
                            {
                                A(rowi, col++) = w*xi[a]*xi[b];
                            }
                        }
                    }
                    bRe[rowi] = w*dataPre[pointi];
                    bIm[rowi] = w*dataPim[pointi];
                }

                const SVD svd(A);
                const scalar sMin = min(svd.S());
                if (sMin <= 1e-4*max(svd.S()))
                {
                    continue;
                }
                const scalarRectangularMatrix Ainv(svd.VSinvUt());
                scalarField xRe(nCols, Zero);
                scalarField xIm(nCols, Zero);
                for (label coli = 0; coli < nCols; ++coli)
                {
                    forAll(bRe, rowi)
                    {
                        xRe[coli] += Ainv(coli, rowi)*bRe[rowi];
                        xIm[coli] += Ainv(coli, rowi)*bIm[rowi];
                    }
                }
                pRe = xRe[0];
                pIm = xIm[0];
                gRe.setSize(nDim);
                gIm.setSize(nDim);
                for (label a = 0; a < nDim; ++a)
                {
                    gRe[a] = xRe[a + 1]/h;
                    gIm[a] = xIm[a + 1]/h;
                }
                return true;
            }
            return false;
        };

        scalar pReL = 0, pImL = 0, pReG = 0, pImG = 0;
        scalarList gReL, gImL, gReG, gImG;
        if
        (
            fitSide(true, pReL, pImL, gReL, gImL)
         && fitSide(false, pReG, pImG, gReG, gImG)
        )
        {
            const scalar rl = rhol.value();
            const scalar rg = rhog.value();
            const scalar wl = 1/sqr(rl);
            const scalar wg = 1/sqr(rg);
            const scalar pRe = (wl*pReL + wg*pReG)/(wl + wg);
            const scalar pIm = (wl*pImL + wg*pImG)/(wl + wg);
            scalar gradtPSqr = 0;
            for (label a = 1; a < nDim; ++a)
            {
                gradtPSqr +=
                    sqr((wl*gReL[a] + wg*gReG[a])/(wl + wg))
                  + sqr((wl*gImL[a] + wg*gImG[a])/(wl + wg));
            }
            const scalar anRe = (rl*gReL[0] + rg*gReG[0])/(sqr(rl) + sqr(rg));
            const scalar anIm = (rl*gImL[0] + rg*gImG[0])/(sqr(rl) + sqr(rg));
            Prad[celli] = tractionCoeffs
            (
                sqr(pRe) + sqr(pIm),
                (sqr(anRe) + sqr(anIm))/sqr(omega),
                gradtPSqr
            );
            continue;
        }

        // Cell evaluation
        ++nCellEvaluation;
        const tensor T(I - sqr(n));
        const vector d(xG - C[celli]);
        const scalar rhoSide = (d & n) > 0 ? rhol.value() : rhog.value();
        const scalar pRe =
            Pre[celli] + (d & (T & gradPre[celli]))
          - (d & n)*rhoSide*omega*(n & Uim[celli]);
        const scalar pIm =
            Pim[celli] + (d & (T & gradPim[celli]))
          + (d & n)*rhoSide*omega*(n & Ure[celli]);
        Prad[celli] = tractionCoeffs
        (
            sqr(pRe) + sqr(pIm),
            sqr(n & Ure[celli]) + sqr(n & Uim[celli]),
            magSqr(T & gradPre[celli]) + magSqr(T & gradPim[celli])
        );
    }

    Info<< "Radiation traction: " << returnReduce(nInterface, sumOp<label>())
        << " interface cells, "
        << returnReduce(nCellEvaluation, sumOp<label>())
        << " without fits of both phases" << endl;

    Prad.correctBoundaryConditions();
    PradSet.correctBoundaryConditions();

    // Face neighbours of interface cells take the mean of their interface
    // neighbours, so that every face of an interface cell carries Prad.
    scalarField sum(mesh.nCells(), Zero);
    scalarField count(mesh.nCells(), Zero);

    forAll(neighbour, facei)
    {
        const label own = owner[facei];
        const label nei = neighbour[facei];
        if (PradSet[nei] > 0 && PradSet[own] == 0)
        {
            sum[own] += Prad[nei];
            count[own] += 1;
        }
        if (PradSet[own] > 0 && PradSet[nei] == 0)
        {
            sum[nei] += Prad[own];
            count[nei] += 1;
        }
    }

    forAll(mesh.boundary(), patchi)
    {
        if (!mesh.boundary()[patchi].coupled())
        {
            continue;
        }

        const labelUList& faceCells = mesh.boundary()[patchi].faceCells();
        const scalarField setNbr
        (
            PradSet.boundaryField()[patchi].patchNeighbourField()
        );
        const scalarField PradNbr
        (
            Prad.boundaryField()[patchi].patchNeighbourField()
        );
        forAll(faceCells, facei)
        {
            const label celli = faceCells[facei];
            if (setNbr[facei] > 0 && PradSet[celli] == 0)
            {
                sum[celli] += PradNbr[facei];
                count[celli] += 1;
            }
        }
    }

    forAll(Prad, celli)
    {
        if (count[celli] > 0)
        {
            Prad[celli] = sum[celli]/count[celli];
            PradSet[celli] = 1;
        }
    }

    Prad.correctBoundaryConditions();
    PradSet.correctBoundaryConditions();
}
