# Source from the frozen study with ROOT set to the absolute campaign directory.
# The same environment is used for compilation, initialization and both solvers.
module purge || return 1
# Lichtenberg changed the default stack in December 2026. Match libPstream.
stack=/shared/spmodules_2026_01/linux-rhel9-x86_64/Core
if [[ -d "$stack" ]]; then
    module use "$stack" || return 1
fi
module load gcc/11.5.0-z7mc openmpi/4.1.8-6xzv || return 1
export WM_COMPILER_TYPE=system WM_MPLIB=SYSTEMOPENMPI
source "$HOME/OpenFOAM/OpenFOAM-v2512/etc/bashrc" || return 1
[[ "$WM_PROJECT_VERSION" == v2512 && "$WM_OPTIONS" == linux64GccDPInt32Opt ]] || return 1
export WM_PROJECT_USER_DIR="$ROOT/foam"
export FOAM_USER_LIBBIN="$WM_PROJECT_USER_DIR/platforms/$WM_OPTIONS/lib"
export FOAM_USER_APPBIN="$WM_PROJECT_USER_DIR/platforms/$WM_OPTIONS/bin"
export PATH="$FOAM_USER_APPBIN:$PATH" LD_LIBRARY_PATH="$FOAM_USER_LIBBIN:$LD_LIBRARY_PATH"
export OMP_NUM_THREADS=1
export OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,vader,tcp OMPI_MCA_mtl=^ofi,psm2
