// Free directions of the drop in netForceBox for netForce momentumFlux
// (radiationNetForce.H). Wedge: the axis, the line where the planes of the
// two wedge patches meet. Otherwise the solution directions less the
// normals of the symmetry planes with faces in the box. Faces of other
// patches in the box (walls, open boundaries; the axis patch of a wedge
// excepted) would carry a force that the box flux does not separate.
bool netForceWedge = false;
vector netForceAxis(Zero);
point netForceAxisPoint(Zero);
labelList netForceSymPatches;
DynamicList<vector> netForceDirs;
if (acousticNetForce == "momentumFlux")
{
    const polyBoundaryMesh& patches = mesh.boundaryMesh();
    const volVectorField& C = mesh.C();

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
        netForceWedge = true;
        const wedgePolyPatch& w0 =
            refCast<const wedgePolyPatch>(patches[wedgePatches[0]]);
        const wedgePolyPatch& w1 =
            refCast<const wedgePolyPatch>(patches[wedgePatches[1]]);
        netForceAxis = w0.axis()/mag(w0.axis());
        const vector n0(w0.n()/mag(w0.n()));
        const vector n1(w1.n()/mag(w1.n()));
        const scalar d0 =
            n0 & (gSum(w0.faceCentres()*w0.magFaceAreas())
                 /gSum(w0.magFaceAreas()));
        const scalar d1 =
            n1 & (gSum(w1.faceCentres()*w1.magFaceAreas())
                 /gSum(w1.magFaceAreas()));
        const scalar c = n0 & n1;
        netForceAxisPoint =
            ((d0 - d1*c)*n0 + (d1 - d0*c)*n1)/(1 - sqr(c));
    }
    else if (wedgePatches.size())
    {
        FatalErrorInFunction
            << "acousticForce netForce momentumFlux needs two wedge patches, "
            << "found " << wedgePatches.size() << exit(FatalError);
    }

    DynamicList<label> symPatches;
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
        const bool symmetry =
            isA<symmetryPlanePolyPatch>(pp) || isA<symmetryPolyPatch>(pp);
        label nIn = 0;
        forAll(pp, i)
        {
            if
            (
                netForceBox.contains(C[pp.faceCells()[i]])
             && !(
                    netForceWedge && symmetry
                 && mag(pp.faceNormals()[i] & netForceAxis) < 0.1
                 )
            )
            {
                ++nIn;
            }
        }
        if (!returnReduce(nIn, sumOp<label>()))
        {
            continue;
        }
        if (!netForceWedge && isA<symmetryPlanePolyPatch>(pp))
        {
            symPatches.append(patchi);
        }
        else
        {
            FatalErrorInFunction
                << "acousticForce netForceBox " << netForceBox
                << " contains faces of patch " << pp.name() << " ("
                << pp.type() << ")" << exit(FatalError);
        }
    }
    netForceSymPatches.transfer(symPatches);

    DynamicList<vector> d;
    if (netForceWedge)
    {
        d.append(netForceAxis);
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
        for (const label patchi : netForceSymPatches)
        {
            const symmetryPlanePolyPatch& sp =
                refCast<const symmetryPlanePolyPatch>(patches[patchi]);
            const vector n(sp.n()/mag(sp.n()));
            for (vector& e : d)
            {
                e -= (e & n)*n;
            }
        }
    }
    for (vector e : d)
    {
        for (const vector& f : netForceDirs)
        {
            e -= (e & f)*f;
        }
        if (mag(e) > 1e-6)
        {
            netForceDirs.append(e/mag(e));
        }
    }
    if (netForceDirs.empty())
    {
        FatalErrorInFunction
            << "acousticForce netForce momentumFlux: no free direction in "
            << "netForceBox " << netForceBox << exit(FatalError);
    }
    Info<< "Acoustic net force: free directions " << netForceDirs << nl
        << endl;
}
