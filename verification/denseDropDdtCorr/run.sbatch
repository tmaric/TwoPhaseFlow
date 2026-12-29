#!/usr/bin/env bash
set -eo pipefail
ROOT="$SLURM_SUBMIT_DIR"
cd "$ROOT"
sha256sum -c --quiet manifest.sha256 frozen.sha256
source "$ROOT/study/environment.sh"
set -eu
[[ "${SLURM_NTASKS:-0}" == 1 && "$SLURM_ARRAY_TASK_ID" =~ ^[0-3]$ ]]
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
cmd=(srun --ntasks=1 "$FOAM_USER_APPBIN/$solver" "${args[@]}")
{
    date -Is
    hostname
    echo "$SLURM_JOB_ID $SLURM_ARRAY_JOB_ID $SLURM_ARRAY_TASK_ID ${SLURM_JOB_ACCOUNT:-unknown}"
    printf '%q ' "${cmd[@]}"
    printf '\n'
} > launch
"${cmd[@]}" > log.solver 2>&1
sha256sum metrics.tsv log.solver launch > result.sha256
