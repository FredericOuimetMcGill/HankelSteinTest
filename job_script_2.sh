#!/bin/bash
#SBATCH --account=def-fouimet
#SBATCH --job-name=hs_second
#SBATCH --dependency=singleton
#SBATCH --time=15:00:00
#SBATCH --nodes=20
#SBATCH --ntasks=20
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=64
#SBATCH --threads-per-core=1
#SBATCH --mem=240G
#SBATCH --exclusive
#SBATCH --output=%x_%j-result.txt
#SBATCH --error=%x_%j-error.txt
#SBATCH --open-mode=append

# Narval. Place all three files together on the shared filesystem (preferably
# in scratch). From that directory, submit the whole study or resume it with
#   sbatch job_script_2.sh
# The same R script performs estimation, simulation, reduction and reporting.
# Training and final evaluation are separate. Selection runs only after all
# training ranks have finished successfully. A second benchmark times the
# selected weights before freezing test budgets. No nested sbatch jobs.
#
# Optional quick integration check, with its own results/hs_second_smoke
#   sbatch -N1 -n1 -c4 --time=00:30:00 --mem=16G --export=ALL,HS_PROFILE=smoke job_script_2.sh
# Optional report rebuild using an existing, compatible production plan
#   sbatch -N1 -n1 -c64 --time=04:00:00 --export=ALL,HS_REPORT_ONLY=1 job_script_2.sh
# To start a separate fresh experiment, choose another simple HS_RUN name.
# Keep the default job name for Slurm's singleton dependency on resubmission.
set -eo pipefail
die() { printf 'hs_second: %s\n' "$*" >&2; exit 2; }
: "${SLURM_JOB_ID:?Submit using sbatch job_script_2.sh}"
: "${SLURM_SUBMIT_DIR:?Missing submission directory}"
cd -- "$SLURM_SUBMIT_DIR"
for required in simulations_Hankel_Stein_2.R batchtools.slurm_2.tmpl job_script_2.sh; do
    [[ -f $required && -r $required ]] || die "Cannot read $required in $PWD"
done

export HS_PROFILE="${HS_PROFILE:-production}"
export HS_REPORT_ONLY="${HS_REPORT_ONLY:-0}"
case "$HS_PROFILE" in
    production) default_run=hs_second ;;
    smoke|pilot) default_run="hs_second_$HS_PROFILE" ;;
    *) die 'HS_PROFILE must be production, pilot or smoke' ;;
esac
export HS_RUN="${HS_RUN:-$default_run}"
[[ $HS_RUN =~ ^[a-zA-Z0-9][a-zA-Z0-9._-]{0,63}$ ]] || die 'Invalid HS_RUN directory name'
[[ $HS_RUN != hs_ultimate && $HS_RUN != results_2026-12-16 ]] || die 'Use a new name for the second study'
[[ $HS_REPORT_ONLY == 0 || $HS_REPORT_ONLY == 1 ]] || die 'HS_REPORT_ONLY must be 0 or 1'
out="results/$HS_RUN"
[[ ! -L $out ]] || die "Refusing a symbolic link as the run directory: $out"
if [[ $HS_REPORT_ONLY == 1 && ! -s $out/plan.rds ]]; then
    die "No saved plan at $out/plan.rds"
fi
export HS_NODES="${SLURM_JOB_NUM_NODES:-${SLURM_NNODES:-0}}"
export HS_WORKERS="${SLURM_CPUS_PER_TASK:-0}"
[[ $HS_NODES =~ ^[1-9][0-9]*$ && $HS_WORKERS =~ ^[1-9][0-9]*$ &&
   ${SLURM_NTASKS:-0} == "$HS_NODES" ]] || die 'Expected one Slurm task per node'
if [[ $HS_PROFILE == production && $HS_REPORT_ONLY == 0 ]]; then
    [[ $HS_NODES == 20 && $HS_WORKERS == 64 ]] || die 'Production requires 20 nodes with 64 CPUs each'
fi

# The allocation clock starts when Slurm launches this job, not at submission.
# END_TIME is preferred. Older Slurm releases can give the remaining time
# through squeue. If neither is available, use the production directive above.
now=$(date +%s)
start=${SLURM_JOB_START_TIME:-$now}
[[ $start =~ ^[1-9][0-9]+$ ]] || die 'Invalid Slurm start time'
end=${SLURM_JOB_END_TIME:-}
if [[ ! $end =~ ^[1-9][0-9]+$ ]]; then
    remaining=$(squeue -h -j "$SLURM_JOB_ID" -o %L 2>/dev/null | tr -d '[:space:]' || true)
    if [[ $remaining =~ ^(([0-9]+)-)?(([0-9]+):)?([0-9]+):([0-9]+)$ ]]; then
        end=$(( now + 86400 * 10#${BASH_REMATCH[2]:-0} + 3600 * 10#${BASH_REMATCH[4]:-0} + 60 * 10#${BASH_REMATCH[5]} + 10#${BASH_REMATCH[6]} ))
    else
        printf 'Slurm end time unavailable, assuming the default 15-hour allocation.\n' >&2
        end=$((start + 54000))
    fi
fi
wall=$((end - start))
(( end > now && wall > 0 )) || die 'No allocation time remaining'
reserve=10800
final=1800
if [[ $HS_PROFILE != production || $HS_REPORT_ONLY == 1 ]]; then
    if (( wall / 4 < reserve )); then reserve=$((wall / 4)); fi
    if (( reserve / 3 < final )); then final=$((reserve / 3)); fi
    if (( final < 60 )); then final=60; fi
fi
mc_end=$((end - reserve))
if (( mc_end > start + 43200 )); then mc_end=$((start + 43200)); fi
export HS_JOB_START_EPOCH="$start" HS_MC_END_EPOCH="$mc_end" HS_END_EPOCH="$end"
export HS_REDUCE_END_EPOCH=$((end - final))
export HS_SAMPLING_FAILED=0 HS_REDUCE_FAILED=0

module load StdEnv/2023 r/4.3.1
set -u
export R_LIBS_USER="$HOME/R/x86_64-pc-linux-gnu-library/4.3"
export R_LIBS="$R_LIBS_USER"
export OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export RCPP_PARALLEL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export HS_NATIVE=required
export SLURM_EXPORT_ENV=ALL
printf 'Job %s, %s, %s node(s) x %s cores. Directory %s/%s\n' \
       "$SLURM_JOB_ID" "$HS_PROFILE" "$HS_NODES" "$HS_WORKERS" "$PWD" "$out"
printf 'Epoch deadlines: simulation %s, reduction %s, end %s. Report only: %s.\n' \
       "$HS_MC_END_EPOCH" "$HS_REDUCE_END_EPOCH" "$HS_END_EPOCH" "$HS_REPORT_ONLY"

host_phase() {
    printf '[%s] %s on the batch host\n' "$(date -Is)" "$1"
    Rscript --vanilla simulations_Hankel_Stein_2.R "$1"
}

rank_phase() {
    local phase=$1 deadline=$HS_MC_END_EPOCH minutes
    if [[ $phase == pack || $phase == reduce ]]; then deadline=$HS_REDUCE_END_EPOCH; fi
    minutes=$(( (deadline - $(date +%s)) / 60 ))
    if (( minutes < 1 )); then
        printf 'No time remains to start phase %s.\n' "$phase" >&2
        return 75
    fi
    printf '%s  %s  %s\n' "$(date -Is)" "$SLURM_JOB_ID" "$phase" >> "$out/PHASES.log"
    printf '[%s] %s on %s node(s), step limit %s min. Rank logs under %s/log/.\n' \
           "$(date -Is)" "$phase" "$HS_NODES" "$minutes" "$out"
    srun --nodes="$HS_NODES" --ntasks="$HS_NODES" --ntasks-per-node=1 \
         --cpus-per-task="$HS_WORKERS" --cpu-bind=cores --export=ALL \
         --kill-on-bad-exit=0 --wait=0 --time="$minutes" --open-mode=append \
         --output="$out/log/%J-${phase}-%t.out" --error="$out/log/%J-${phase}-%t.err" \
         bash batchtools.slurm_2.tmpl "$phase"
}

# A preflight failure prevents work with an incompatible plan. The R phases
# otherwise decide which verified checkpoints to reuse on a restart.
host_phase prepare
mkdir -p -- "$out/log"
sampling=0
reducing=0
reporting=0
if [[ $HS_REPORT_ONLY == 0 ]]; then
    rank_phase benchmark || sampling=$?
    if (( sampling == 0 )); then host_phase plan || sampling=$?; fi
    if (( sampling == 0 )); then rank_phase train || sampling=$?; fi
    if (( sampling == 0 )); then host_phase select || sampling=$?; fi
    if (( sampling == 0 )); then rank_phase validatebench || sampling=$?; fi
    if (( sampling == 0 )); then host_phase freeze || sampling=$?; fi
    if (( sampling == 0 )); then rank_phase test || sampling=$?; fi
    if (( sampling != 0 )); then
        export HS_SAMPLING_FAILED=1
        printf 'Sampling stopped (exit %d). Attempting to report any verified work.\n' "$sampling" >&2
    fi
fi

# First validate and compact disjoint sets of case records across hosts.
# Only after all packs succeed may the reducers use them. The batch host
# always attempts the final report. Preserve the first failure for sacct.
if [[ -s $out/plan.rds ]]; then
    if [[ -s $out/validation.rds || $sampling == 0 ]]; then
        rank_phase pack || reducing=$?
        if (( reducing == 0 )); then rank_phase reduce || reducing=$?; fi
        if (( reducing != 0 )); then export HS_REDUCE_FAILED=1; fi
    fi
else
    printf 'No training plan was written. Preparing an incomplete report.\n' >&2
    export HS_SAMPLING_FAILED=1
    if (( sampling == 0 )); then sampling=2; fi
fi
host_phase report || reporting=$?
printf '[%s] Sampling exit %s, reduction exit %s, report exit %s.\n' \
       "$(date -Is)" "$sampling" "$reducing" "$reporting"
for rc in "$sampling" "$reducing" "$reporting"; do
    if (( rc != 0 )); then exit "$rc"; fi
done
printf 'Completed job %s. Report directory: %s/%s/report/\n' "$SLURM_JOB_ID" "$PWD" "$out"
