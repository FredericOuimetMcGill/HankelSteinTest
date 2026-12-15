#!/bin/bash
#SBATCH --account=def-fouimet
#SBATCH --job-name=hs_ultimate
#SBATCH --dependency=singleton
#SBATCH --time=12:00:00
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

# Place all three files in a shared directory and submit from there with
#   sbatch job_script.sh
# Repeat after an interrupted allocation to resume the same saved plan.
set -eo pipefail
: "${SLURM_JOB_ID:?Submit with sbatch job_script.sh}"
: "${SLURM_SUBMIT_DIR:?Missing Slurm submission directory}"
cd -- "$SLURM_SUBMIT_DIR"
[[ -r simulations_Hankel_Stein.R && -r batchtools.slurm.tmpl ]] || {
    printf 'Place simulations_Hankel_Stein.R and batchtools.slurm.tmpl beside job_script.sh before submission.\n' >&2
    exit 2
}
[[ ${SLURM_JOB_NUM_NODES:-${SLURM_NNODES:-0}} == 20 &&
   ${SLURM_NTASKS:-0} == 20 && ${SLURM_CPUS_PER_TASK:-0} == 64 ]] || {
    printf 'Expected 20 nodes with one 64-CPU task on each node.\n' >&2
    exit 2
}
started=${SLURM_JOB_START_TIME:-$(date +%s)}
end=${SLURM_JOB_END_TIME:-$((started + 43200))}
[[ $end =~ ^[0-9]+$ ]] || exit 2
module load StdEnv/2023 r/4.3.1
set -u
export R_LIBS_USER="$HOME/R/x86_64-pc-linux-gnu-library/4.3"
export R_LIBS="$R_LIBS_USER"
export OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export RCPP_PARALLEL_NUM_THREADS=1
# Stop starting batches 45 minutes before the allocation ends. Each step
# has a hard limit leaving roughly 30 minutes to assemble the report.
export HS_STOP_EPOCH=$((end - 2700))
export HS_JOB_START_EPOCH="$started"
printf 'Job %s. Results under %s/results/hs_ultimate. Dispatch stops at epoch %s.\n' \
       "$SLURM_JOB_ID" "$PWD" "$HS_STOP_EPOCH"

run_all_nodes() {
    local phase=$1 now minutes
    now=$(date +%s)
    minutes=$(( (end - 1800 - now) / 60 ))
    if (( minutes < 1 || now >= HS_STOP_EPOCH )); then
        printf 'Insufficient allocation time to start %s.\n' "$phase" >&2
        return 75
    fi
    printf 'Starting %s on 20 nodes. Step time limit %d minutes.\n' "$phase" "$minutes"
    srun --nodes=20 --ntasks=20 --ntasks-per-node=1 --cpus-per-task=64 \
         --cpu-bind=cores --kill-on-bad-exit=0 --wait=0 --time="$minutes" \
         --export=ALL --open-mode=append \
         --output="hs_ultimate_%j-${phase}%t.out" \
         --error="hs_ultimate_%j-${phase}%t.err" \
         bash batchtools.slurm.tmpl "$phase"
}

# Preparation, planning and reporting run once on the batch host. A new
# plan requires successful benchmarks from all 20 nodes. Resume keeps it.
Rscript --vanilla simulations_Hankel_Stein.R prepare production hs_ultimate 20 64
if [[ ! -f results/hs_ultimate/plan.rds ]]; then
    run_all_nodes benchmark
    Rscript --vanilla simulations_Hankel_Stein.R plan production hs_ultimate
    [[ -f results/hs_ultimate/plan.rds ]] || {
        printf 'Planning did not produce results/hs_ultimate/plan.rds.\n' >&2
        exit 1
    }
else
    printf 'Existing plan found. Skipping the benchmark and planning steps.\n'
fi

# A failed rank can leave useful completed batches. Always attempt the
# report after dispatch and preserve the first failure status for Slurm.
sampling=0
reporting=0
run_all_nodes node || sampling=$?
Rscript --vanilla simulations_Hankel_Stein.R report production hs_ultimate || reporting=$?
printf 'Sampling step exit %s. Report exit %s.\n' "$sampling" "$reporting"
if (( sampling != 0 )); then exit "$sampling"; fi
exit "$reporting"
