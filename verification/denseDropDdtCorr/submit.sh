#!/usr/bin/env bash
# Execute from the root of a staged campaign. The default only prints the plan.
set -euo pipefail
action=${1:-plan}
[[ "$action" == plan || "$action" == submit ]]
sha256sum -c --quiet manifest.sha256 frozen.sha256
case "$(cat mode)" in
    paper)
        cmp cases.tsv <(printf 'interFlow\ton\ninterFlow\toff\ninterIsoRhoFoam\ton\ninterIsoRhoFoam\toff\n')
        last=3 ;;
    shared-flux)
        cmp cases.tsv <(printf 'interIsoRhoFoam\ton\ninterIsoRhoFoam\toff\n')
        last=1 ;;
    *) exit 2 ;;
esac
account=${SLURM_ACCOUNT:-special00004}
n=$(cat study/resolution)
wall=24:00:00
case "$n" in
    32|48|64) ranks=1 ;;
    96) [[ "$last" == 1 ]]; ranks=32 ;;
    128) [[ "$last" == 1 ]]; ranks=64; wall=2-00:00:00 ;;
    *) exit 2 ;;
esac
job="tpf-ddt$n-$(cut -c1-8 revision)"
resources=()
if [[ -f study/pimple ]]; then
    setting=$(cat study/pimple)
    [[ "$n" == 64 && "$last" == 1 && "$setting" =~ ^(2x2|3x2)$ ]]
    job="tpf-ddt64-$setting-$(cut -c1-8 revision)"
    resources=(--constraint=i03)
fi
cmd=(sbatch --parsable --no-requeue --job-name="$job" --account="$account"
     --array="0-$last" --nodes=1 --ntasks="$ranks" --cpus-per-task=1 --mem-per-cpu=3600
     --time="$wall" "${resources[@]}" --output=slurm-%A_%a.log study/run.sbatch)
cat cases.tsv
printf '%q ' "${cmd[@]}"
printf '\n'
[[ "$action" == submit ]] || exit 0
[[ "$PWD" == /work/scratch/"$USER"/TwoPhaseFlow-density-ratio/* ]]
exec 9>../.dense-drop.lock
flock -n 9
[[ ! -e submit.intent ]] || { echo 'Existing intent. Reconcile it before continuing.' >&2; exit 1; }
for entry in interFlow-{on,off} interIsoRhoFoam-{on,off}; do [[ ! -e "$entry" ]]; done
squeue -h -u "$USER" -o "%i|%T|%j|%Z" > queue.before
if grep -F "|$job|" queue.before || grep -F "|$PWD" queue.before; then
    echo 'Active job for this comparison. Check its ID.' >&2
    exit 1
fi
command -v sbatch
sbatch --test-only "${cmd[@]:1}" > scheduler.check 2>&1 || { cat scheduler.check; exit 1; }
{
    date -Is
    hostname
    echo "$$ $PWD"
    printf '%q ' "${cmd[@]}"
    printf '\n'
} > submit.intent
"${cmd[@]}" > submit.response 2> submit.stderr || { cat submit.stderr; exit 1; }
# Lichtenberg's Slurm plugin writes informational records to stdout.
# Keep the raw response and require exactly one parsable job ID.
response=$(sed '/^sbatch: slurm_job_submit: \[I\] /d' submit.response)
[[ "$response" =~ ^([0-9]+)(\;[^[:space:]]+)?$ ]] || { echo "Check submit.response before any further action"; exit 1; }
echo "${BASH_REMATCH[1]}" | tee job.id
