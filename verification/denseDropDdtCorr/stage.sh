#!/usr/bin/env bash
# Build and initialize once, without starting either solver.
set -eo pipefail
cd "$(dirname "$0")"
mode=${2:-paper}
n=${3:-32}
baseline=${4:-}
[[ $# -ge 1 && $# -le 4 && "$n" =~ ^(32|48|64|96|128)$ && "$1" =~ ^[a-zA-Z0-9][a-zA-Z0-9._-]*$ &&
   ( "$mode" == paper || "$mode" == shared-flux ) ]] ||
    { echo "Usage: $0 CAMPAIGN [paper|shared-flux] [32|48|64|96|128] [REUSE_BUILD]" >&2; exit 2; }
if (( n > 64 )); then
    [[ "$mode" == shared-flux && -n "$baseline" ]] ||
        { echo "Fine grids require shared-flux and a frozen build" >&2; exit 2; }
fi
if [[ -n "$baseline" ]]; then
    [[ "$mode" == shared-flux && "$baseline" =~ ^[a-zA-Z0-9][a-zA-Z0-9._-]*$ ]]
    base="/work/scratch/$USER/TwoPhaseFlow-density-ratio/$baseline"
    (cd "$base"; sha256sum --quiet -c manifest.sha256 frozen.sha256)
    [[ "$(cat "$base/mode")" == shared-flux ]]
    cmp "$base/study/metrics.H" metrics.H
    cmp "$base/study/environment.sh" environment.sh
    git diff --quiet "$(cat "$base/revision")" HEAD -- ../../solver/interIsoRhoFoam ../../src/VoF
fi
[[ -d "/work/scratch/$USER" ]] || { echo "Use a Lichtenberg login node" >&2; exit 1; }
[[ -z "$(git status --porcelain)" ]] || { echo "Commit or set aside local edits first" >&2; exit 1; }
ROOT="/work/scratch/$USER/TwoPhaseFlow-density-ratio/$1"
mkdir -p "$(dirname "$ROOT")"
mkdir "$ROOT"
echo "$ROOT"
git rev-parse HEAD > "$ROOT/revision"
mkdir "$ROOT/study"
echo "$mode" > "$ROOT/mode"
echo "$n" > "$ROOT/study/resolution"
if [[ "$mode" == shared-flux ]]; then
    grep '^interIsoRhoFoam[[:space:]]' cases.tsv > "$ROOT/cases.tsv"
else
    cp cases.tsv "$ROOT/"
fi
cp prepare.py metrics.H environment.sh run.sbatch submit.sh review.py "$ROOT/study/"
if (( n > 64 )); then
    cp parallelMetrics.H pin_rank.py "$ROOT/study/"
fi
source "$ROOT/study/environment.sh"
set -eu
mkdir -p "$FOAM_USER_LIBBIN" "$FOAM_USER_APPBIN"
{
    date -Is
    hostname
    module list 2>&1
    echo "$WM_PROJECT_DIR $WM_OPTIONS $WM_PROJECT_USER_DIR"
    if [[ -e "$WM_PROJECT_DIR/.git" ]]; then
        git -C "$WM_PROJECT_DIR" rev-parse HEAD
    fi
    blockMesh -help 2>&1 | grep -E '^(Using|Build|Arch):'
    sha256sum "$FOAM_LIBBIN/libOpenFOAM.so" "$FOAM_LIBBIN/sys-openmpi/libPstream.so"
    g++ --version
    python3 --version
    command -v wmake blockMesh setAlphaField setFields setExprFields srun sbatch
} > "$ROOT/environment"
if (( n > 64 )); then
    command -v mpirun decomposePar reconstructPar >> "$ROOT/environment"
    sha256sum "$WM_PROJECT_DIR/src/finiteVolume/cfdTools/general/CorrectPhi/CorrectPhi.C" >> "$ROOT/environment"
    python3 prepare.py shared-mpi "$ROOT/src-paper"
    mkdir "$ROOT/study/overlay"
    cp "$ROOT"/src-paper/solver/interIsoRhoFoam/{denseDropProject.H,initCorrectPhi.H,interIsoRhoFoam.cpp,pEqn.H} "$ROOT/study/overlay/"
else
    python3 prepare.py "$mode" "$ROOT/src-paper"
fi
python3 prepare.py case "$ROOT/initial" "$n"
cd "$ROOT"
(
    cd src-paper
    if [[ -n "$baseline" ]]; then
        diff -u <(grep -E 'libOpenFOAM|libPstream' "$base/environment") \
                <(grep -E 'libOpenFOAM|libPstream' "$ROOT/environment")
        # Reuse the original VoF library. Only the diagnostic and one-time
        # pressure gauge change in the first MPI build. Reuse it for both grids.
        if (( n > 64 )) && [[ ! -e "$base/study/parallelMetrics.H" ]]; then
            cp -a "$base/foam/." "$ROOT/foam/"
            find src/VoF solver/interIsoRhoFoam -type f -print0 |
                while IFS= read -r -d '' file; do
                    case "$file" in
                        solver/interIsoRhoFoam/denseDropMetrics.H|solver/interIsoRhoFoam/denseDropProject.H|solver/interIsoRhoFoam/initCorrectPhi.H|solver/interIsoRhoFoam/interIsoRhoFoam.cpp) continue ;;
                    esac
                    cmp "$file" "$base/src-paper/$file"
                done
            wmakeLnInclude src/VoF
            wmake solver/interIsoRhoFoam
            echo "MPI build with VoF from $base revision $(cat "$base/revision")" >> "$ROOT/environment"
        else
            find src/VoF solver/interIsoRhoFoam -type f -print0 |
                while IFS= read -r -d '' file; do cmp "$file" "$base/src-paper/$file"; done
            cp -a "$base/foam/." "$ROOT/foam/"
            echo "Reused build from $base revision $(cat "$base/revision")" >> "$ROOT/environment"
        fi
        if (( n > 64 )); then
            utility="$(dirname "$ROOT")/area-check-60019582"
            cp "$utility/bin/snapshotArea" "$FOAM_USER_APPBIN/"
            cp "$utility/snapshotArea.C" "$ROOT/study/"
            ldd "$FOAM_USER_APPBIN/snapshotArea" > "$ROOT/ldd.snapshotArea"
            grep -F "libVoF.so => $FOAM_USER_LIBBIN/" "$ROOT/ldd.snapshotArea"
        fi
    else
        wmake -j 4 libso src/VoF
        wmake -j 4 libso src/surfaceForces
    fi
    for solver in $(cut -f1 ../cases.tsv | sort -u); do
        if [[ -z "$baseline" ]]; then wmake "solver/$solver"; fi
        bin="$FOAM_USER_APPBIN/$solver"
        if (( n > 64 )); then grep -aFq "denseDrop grid=" "$bin"; fi
        "$bin" -help > "../help.$solver"
        grep -q 'noDdtCorr' "../help.$solver"
        ldd "$bin" > "../ldd.$solver"
        grep -F "libVoF.so => $FOAM_USER_LIBBIN/" "../ldd.$solver"
        if grep -F 'not found' "../ldd.$solver"; then exit 1; fi
    done
    if [[ "$mode" == paper ]]; then
        grep -F "libsurfaceForces.so => $FOAM_USER_LIBBIN/" ../ldd.interFlow
    else
        grep -q 'monitorRhoConsistency' ../help.interIsoRhoFoam
    fi
) > log.build 2>&1
(
    cd initial
    for cmd in blockMesh setAlphaField setFields setExprFields; do
        "$cmd" > "../log.$cmd" 2>&1
    done
    patches=$(foamDictionary constant/polyMesh/boundary -entry entry0 -keywords | sort | xargs)
    [[ "$patches" == "back bottom front left right top" ]]
    [[ "$(foamDictionary system/fvSchemes -entry 'divSchemes/div(rhoPhi,U)' -value)" == 'Gauss upwind' ]]
    [[ "$(foamDictionary system/fvSchemes -entry ddtSchemes/default -value)" == Euler ]]
    case "$n" in
        32) core=480; shell=608; volume=0.01377942 ;;
        48) core=1568; shell=1448; volume=0.01397343 ;;
        64) core=3648; shell=2360; volume=0.01404666 ;;
        96) core=12568; shell=5024; volume=0.01409656 ;;
        128) core=29464; shell=8888; volume=0.01411443 ;;
    esac
    cells=$((2*n*n*n))
    grep -Eq "nCells: +$cells$" ../log.blockMesh
    grep -Fq "Selected $core/$cells cells" ../log.setFields
    grep -Fq "Set $shell of $cells values" ../log.setExprFields
    grep -Fq "sum(alpha*V):$volume" ../log.setAlphaField
)
find initial foam study -type f -print0 | sort -z | xargs -0 sha256sum > frozen.sha256
sha256sum mode revision environment cases.tsv frozen.sha256 > manifest.sha256
bash study/submit.sh plan
