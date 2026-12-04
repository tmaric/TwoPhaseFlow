// Helpers for the two-sided interface fit of computeRadiationTraction.H.

namespace radiationTractionFit
{

// Orthonormal basis of the directions in which the solution varies. Empty
// directions are excluded; wedges additionally constrain the solution to
// their centre plane (as in acousticInterface).
inline List<vector> activeBasis(const fvMesh& mesh)
{
    vector wedgeNormal(Zero);
    forAll(mesh.boundaryMesh(), patchi)
    {
        if (isA<wedgePolyPatch>(mesh.boundaryMesh()[patchi]))
        {
            wedgeNormal =
                refCast<const wedgePolyPatch>(mesh.boundaryMesh()[patchi])
               .centreNormal();
            break;
        }
    }

    DynamicList<vector> basis(3);
    for (direction d = 0; d < vector::nComponents; ++d)
    {
        if (mesh.geometricD()[d] < 0)
        {
            continue;
        }
        vector e(Zero);
        e[d] = 1;
        e -= (e & wedgeNormal)*wedgeNormal;
        for (const vector& b : basis)
        {
            e -= (e & b)*b;
        }
        if (mag(e) > 1e-10)
        {
            basis.append(e/mag(e));
        }
    }
    return List<vector>(std::move(basis));
}


// Processors sharing a point with this one, excluding this one
inline labelList neighbourProcs(const fvMesh& mesh)
{
    Map<labelList> procMap;
    const labelList myProc(1, Pstream::myProcNo());
    for (const polyPatch& pp : mesh.boundaryMesh())
    {
        if (isA<processorPolyPatch>(pp))
        {
            for (const label pointi : pp.meshPoints())
            {
                procMap.set(pointi, myProc);
            }
        }
    }
    syncTools::syncPointMap(mesh, procMap, ListOps::uniqueEqOp<label>());

    labelHashSet procs;
    forAllConstIters(procMap, iter)
    {
        procs.insert(iter.val());
    }
    procs.erase(Pstream::myProcNo());
    return procs.sortedToc();
}


// Append the field of every neighbour processor to the local one
template<class T>
void appendFromNeighbours(const labelList& procs, DynamicField<T>& field)
{
    const Field<T> local(field);
    Field<Field<T>> sendFields(Pstream::nProcs());
    for (const label proci : procs)
    {
        sendFields[proci] = local;
    }
    Field<Field<T>> recvFields(Pstream::nProcs());
    Pstream::exchange<Field<T>, T>(sendFields, recvFields);
    forAll(recvFields, proci)
    {
        field.append(recvFields[proci]);
    }
}

} // End namespace radiationTractionFit
