#!/usr/bin/env bash
# Build and initialize once, without starting either solver.
set -eo pipefail
cd "$(dirname "$0")"
mode=${2:-paper}
[[ $# -ge 1 && $# -le 2 && "$1" =~ ^[a-zA-Z0-9][a-zA-Z0-9._-]*$ &&
   ( "$mode" == paper || "$mode" == shared-flux ) ]] ||
    { echo "Usage: $0 CAMPAIGN [paper|shared-flux]" >&2; exit 2; }
[[ -d "/work/scratch/$USER" ]] || { echo "Use a Lichtenberg login node" >&2; exit 1; }
[[ -z "$(git status --porcelain)" ]] || { echo "Commit or set aside local edits first" >&2; exit 1; }
ROOT="/work/scratch/$USER/TwoPhaseFlow-density-ratio/$1"
mkdir -p "$(dirname "$ROOT")"
mkdir "$ROOT"
echo "$ROOT"
git rev-parse HEAD > "$ROOT/revision"
mkdir "$ROOT/study"
echo "$mode" > "$ROOT/mode"
if [[ "$mode" == shared-flux ]]; then
    grep '^interIsoRhoFoam[[:space:]]' cases.tsv > "$ROOT/cases.tsv"
else
    cp cases.tsv "$ROOT/"
fi
cp prepare.py metrics.H environment.sh run.sbatch submit.sh review.py "$ROOT/study/"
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
python3 prepare.py "$mode" "$ROOT/src-paper"
python3 prepare.py case "$ROOT/initial"
cd "$ROOT"
(
    cd src-paper
    wmake -j 4 libso src/VoF
    wmake -j 4 libso src/surfaceForces
    for solver in $(cut -f1 ../cases.tsv | sort -u); do
        wmake "solver/$solver"
        bin="$FOAM_USER_APPBIN/$solver"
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
    grep -q 'nCells: *65536' ../log.blockMesh
    grep -q 'Selected 480/65536 cells' ../log.setFields
    grep -q 'Set 608 of 65536 values' ../log.setExprFields
    grep -q 'sum(alpha\*V):0.01377942' ../log.setAlphaField
)
find initial foam study -type f -print0 | sort -z | xargs -0 sha256sum > frozen.sha256
sha256sum mode revision environment cases.tsv frozen.sha256 > manifest.sha256
bash study/submit.sh plan
