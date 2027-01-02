#!/usr/bin/env bash
# Stage a serial N64 corrector comparison using the verified 3x5 build.
set -eo pipefail
cd "$(dirname "$0")"
[[ $# == 2 && "$1" =~ ^[a-zA-Z0-9][a-zA-Z0-9._-]*$ && "$2" =~ ^(2x2|3x2)$ ]] ||
    { echo "Usage: $0 CAMPAIGN 2x2|3x2" >&2; exit 2; }
[[ -z "$(git status --porcelain)" ]]
parent="/work/scratch/$USER/TwoPhaseFlow-density-ratio"
base="$parent/drop64-shared-01"
ROOT="$parent/$1"
setting=$2
(
    cd "$base"
    sha256sum --quiet -c manifest.sha256 frozen.sha256
    [[ $(cat job.id) == 60020762 && $(cat mode) == shared-flux && $(cat study/resolution) == 64 ]]
    for d in interIsoRhoFoam-{on,off}; do
        (cd "$d"; [[ $(cat native.exit) == 0 ]]; sha256sum -c --quiet result.sha256)
    done
)
cmp environment.sh "$base/study/environment.sh"
cmp metrics.H "$base/study/metrics.H"
git diff --quiet "$(cat "$base/revision")" HEAD -- ../../solver/interIsoRhoFoam ../../src/VoF
mkdir "$ROOT"
echo "$ROOT"
mkdir "$ROOT/study"
git rev-parse HEAD > "$ROOT/revision"
cp -a "$base"/{foam,initial,mode,cases.tsv,log.blockMesh,log.setAlphaField,log.setFields,log.setExprFields} "$ROOT/"
cp prepare.py metrics.H environment.sh run.sbatch submit.sh review.py "$ROOT/study/"
echo 64 > "$ROOT/study/resolution"
echo "$setting" > "$ROOT/study/pimple"
cp "$base/initial/system/fvSolution" "$ROOT/study/fvSolution.3x5"
cp "$base/frozen.sha256" "$ROOT/study/parent.sha256"
python3 -B - "$ROOT/initial/system/fvSolution" "$setting" <<'PY'
from pathlib import Path
import sys
from prepare import with_correctors
file = Path(sys.argv[1])
file.write_text(with_correctors(file.read_text(), sys.argv[2]))
PY
source "$ROOT/study/environment.sh"
set -eu
cd "$ROOT"
{
    date -Is
    hostname
    module list 2>&1
    echo "$WM_PROJECT_DIR $WM_OPTIONS $WM_PROJECT_USER_DIR"
    sha256sum "$FOAM_LIBBIN/libOpenFOAM.so" "$FOAM_LIBBIN/sys-openmpi/libPstream.so"
    echo "Reused build and inputs from $base revision $(cat "$base/revision")"
    echo "PIMPLE $setting"
} > environment
diff -u <(grep -E 'libOpenFOAM|libPstream' "$base/environment") <(grep -E 'libOpenFOAM|libPstream' environment)
ldd "$FOAM_USER_APPBIN/interIsoRhoFoam" > ldd.interIsoRhoFoam
grep -Fq "libVoF.so => $FOAM_USER_LIBBIN/" ldd.interIsoRhoFoam
if grep -F 'not found' ldd.interIsoRhoFoam; then exit 1; fi
(
    cd initial
    [[ $(foamDictionary system/fvSolution -entry PIMPLE/nOuterCorrectors -value) == "${setting%x*}" ]]
    [[ $(foamDictionary system/fvSolution -entry PIMPLE/nCorrectors -value) == 2 ]]
)
find initial foam study -type f -print0 | sort -z | xargs -0 sha256sum > frozen.sha256
unchanged() { grep -E '  (initial|foam)/' "$1" | grep -v '  initial/system/fvSolution$'; }
diff -u <(unchanged "$base/frozen.sha256") <(unchanged frozen.sha256)
sha256sum mode revision environment cases.tsv frozen.sha256 > manifest.sha256
bash study/submit.sh plan
