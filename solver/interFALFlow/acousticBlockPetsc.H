static inline scalar twoPi() { return constant::mathematical::twoPi; }

// NOTE:
// This is the MPI acoustic backend used by interFALFlow. The block assembly
// and solve are the headers of acousticHelmholtzFoam, included unchanged so
// that both solvers build and solve the same operator. Interleaved ordering:
//   cell g -> Pim row 2*g, Pre row 2*g + 1.
// The interface areas and transmission operators come from the same
// acousticInterface library. interFALFlow adds only the lifecycle of the PETSc
// objects, which are rebuilt when the mesh or the stencil of the transmission
// operators changes.

#include "acousticInterface.H"
#include "petscBlockAssembly.H"
#include "petscBlockSolve.H"

struct AcousticPetscSystem
{
    Mat M = nullptr;
    Vec x = nullptr;
    Vec b = nullptr;
    KSP ksp = nullptr;
    PetscInt nLocal = -1;
    PetscInt N = -1;
    // Owner, neighbour and columns of each transmission operator in the
    // preallocation
    List<labelList> operatorStencil;
};

static void destroyPetscSystem
(
    AcousticPetscSystem& system
)
{
    if (system.ksp) PetscCallAbort(PETSC_COMM_WORLD, KSPDestroy(&system.ksp));
    if (system.x) PetscCallAbort(PETSC_COMM_WORLD, VecDestroy(&system.x));
    if (system.b) PetscCallAbort(PETSC_COMM_WORLD, VecDestroy(&system.b));
    if (system.M) PetscCallAbort(PETSC_COMM_WORLD, MatDestroy(&system.M));

    system.nLocal = -1;
    system.N = -1;
    system.operatorStencil.clear();
}

static List<labelList> operatorStencil
(
    const std::vector<Foam::acoustic::FaceOperator>& interfaceOps
)
{
    List<labelList> stencil(interfaceOps.size());
    forAll(stencil, i)
    {
        const Foam::acoustic::FaceOperator& op = interfaceOps[i];
        stencil[i].resize(op.cells.size() + 2);
        stencil[i][0] = op.owner;
        stencil[i][1] = op.neighbour;
        forAll(op.cells, k)
        {
            stencil[i][k + 2] = op.cells[k];
        }
    }
    return stencil;
}

// The preallocation follows the mesh topology and the stencil of the
// transmission operators, which moves with the interface. The system is
// rebuilt whenever one of them or the cell distribution changes; otherwise the
// direct solver reuses its symbolic factorisation.
static void ensurePetscSystem
(
    const fvMesh& mesh,
    const globalIndex& globalCells,
    const std::vector<Foam::acoustic::FaceOperator>& interfaceOps,
    AcousticPetscSystem& system
)
{
    const PetscInt nLocal = (PetscInt)mesh.nCells();
    const PetscInt N = (PetscInt)globalCells.size();

    List<labelList> stencil(operatorStencil(interfaceOps));
    const bool stencilChanged =
        returnReduce(stencil != system.operatorStencil, orOp<bool>());

    if
    (
        system.M
     && !stencilChanged
     && !mesh.topoChanging()
     && system.nLocal == nLocal
     && system.N == N
    )
    {
        return;
    }

    destroyPetscSystem(system);

    if (Pstream::parRun())
    {
        // Exact MUMPS LU with parallel ParMETIS ordering gave the best
        // measured direct-solver scaling. User PETSc options still override.
        setDefaultPetscOption("-mat_mumps_icntl_28", "2");
        setDefaultPetscOption("-mat_mumps_icntl_29", "2");
    }

    initializePetscSystem
    (
        mesh, globalCells, interfaceOps, nLocal, N,
        system.M, system.x, system.b, system.ksp
    );

    system.nLocal = nLocal;
    system.N = N;
    system.operatorStencil.transfer(stencil);
}
