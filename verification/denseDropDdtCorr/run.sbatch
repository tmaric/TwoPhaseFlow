#!/usr/bin/env bash
set -eo pipefail
ROOT="$SLURM_SUBMIT_DIR"
cd "$ROOT"
sha256sum -c --quiet manifest.sha256 frozen.sha256
source "$ROOT/study/environment.sh"
set -eu
[[ "$SLURM_ARRAY_TASK_ID" =~ ^[0-3]$ ]]
n=$(cat study/resolution)
case "$n" in
    32|48|64) ranks=1 ;;
    96) ranks=32 ;;
    128) ranks=64 ;;
    *) exit 2 ;;
esac
[[ "$SLURM_NTASKS" == "$ranks" ]]
mode=$(cat mode)
[[ "$mode" == paper || ( "$mode" == shared-flux && "$SLURM_ARRAY_TASK_ID" -lt 2 ) ]]
read -r solver state < <(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" cases.tsv)
[[ "$solver" == interFlow || "$solver" == interIsoRhoFoam ]]
[[ "$state" == on || "$state" == off ]]
caseDir="$ROOT/$solver-$state"
mkdir "$caseDir"
cp -a initial/. "$caseDir/"
cd "$caseDir"
trap 'echo $? > native.exit' EXIT
args=()
if [[ "$solver" == interIsoRhoFoam ]]; then args+=(-tScheme Euler); fi
if [[ "$mode" == shared-flux ]]; then
    [[ "$solver" == interIsoRhoFoam ]]
    args+=(-monitorRhoConsistency)
fi
if [[ "$state" == off ]]; then args+=(-noDdtCorr); fi
if (( ranks > 1 )); then
    [[ "$mode" == shared-flux && $(foamDictionary system/decomposeParDict -entry numberOfSubdomains -value) == "$ranks" ]]
    # OpenMPI's default socket mapping can oversubscribe small pieces
    # of a Slurm allocation that spans unequally populated sockets.
    cpus=$(python3 -B "$ROOT/study/pin_rank.py" --list)
    decomposePar >log.decompose 2>&1
    cmd=(mpirun --bind-to none -np "$ranks" python3 -B "$ROOT/study/pin_rank.py"
         "$cpus" "$FOAM_USER_APPBIN/$solver" -parallel "${args[@]}")
else
    cmd=(srun --ntasks=1 "$FOAM_USER_APPBIN/$solver" "${args[@]}")
fi
{
    date -Is
    hostname
    echo "$SLURM_JOB_ID $SLURM_ARRAY_JOB_ID $SLURM_ARRAY_TASK_ID ${SLURM_JOB_ACCOUNT:-unknown}"
    printf '%q ' "${cmd[@]}"
    printf '\n'
} > launch
"${cmd[@]}" > log.solver 2>&1
files=(metrics.tsv log.solver launch)
if (( ranks > 1 )); then
    grep -Fxq "denseDrop grid=$n ranks=$ranks" log.solver
    grep -Fxq 'End' log.solver
    reconstructPar -latestTime -fields '(alpha.water U phi)' >log.reconstruct 2>&1
    test -s 0.1/alpha.water
    files+=(log.decompose log.reconstruct 0.1/alpha.water)
    for t in 0 0.1; do
        "$FOAM_USER_APPBIN/snapshotArea" -case "$PWD" -sampleTime "$t" > "log.area-$t" 2>&1
        grep -q "^snapshotArea $t " "log.area-$t"
        files+=("log.area-$t")
    done
fi
sha256sum "${files[@]}" > result.sha256
