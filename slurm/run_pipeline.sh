#!/usr/bin/env bash
#SBATCH --job-name=gbm_gwr
#SBATCH --output=logs/gwr_%j.out
#SBATCH --error=logs/gwr_%j.err
#SBATCH --cpus-per-task=12
#SBATCH --mem=96G
#SBATCH --time=72:00:00
# =====================================================================
# Steps 01-04 in one job. Submit from the repository root:
#   mkdir -p logs && sbatch slurm/run_pipeline.sh
#
# Add --partition/--account as your cluster requires.
#   * --mem is PER NODE, not per CPU: 12 cores + 96 GB is 96 GB shared by all
#     workers. Measure with `seff <jobid>` and right-size (see bottom).
#   * Environment overrides: DATA_DIR, GBM_GWR_OUT, GENE_ORDER_FILE,
#     R_MODULE (default r/4.4), RSCRIPT_ABS, R_LIBS_USER.
# =====================================================================
set -euo pipefail

PROJ_DIR="${SLURM_SUBMIT_DIR:-$PWD}"
cd "$PROJ_DIR"

# R setup. `module` is a shell FUNCTION from the modules init script, not a
# binary -- non-interactive batch shells never source ~/.bashrc, so it does
# not exist and you get "module: not found". Source the init explicitly, and
# fall back to R's absolute path if that fails.
RSCRIPT_ABS="${RSCRIPT_ABS:-$(command -v Rscript || true)}"
R_MODULE="${R_MODULE:-r/4.4}"

for init in /etc/profile.d/modules.sh \
            /usr/share/modules/init/bash \
            /usr/share/lmod/lmod/init/bash \
            /opt/modules/init/bash; do
  [ -r "$init" ] && { . "$init"; break; }
done

if command -v module >/dev/null 2>&1; then
  module purge
  module load "$R_MODULE"
  RSCRIPT="$(command -v Rscript)"
else
  echo "note: module command unavailable in batch shell; using absolute path"
  RSCRIPT="$RSCRIPT_ABS"
fi
[ -x "$RSCRIPT" ] || { echo "ERROR: no usable Rscript; set RSCRIPT_ABS" >&2; exit 1; }

export R_LIBS_USER="${R_LIBS_USER:-$HOME/R/library/4.4}"     # must match setup/setup_r_env.sh
if [ ! -d "$R_LIBS_USER" ]; then
  echo "ERROR: $R_LIBS_USER does not exist. Run setup/setup_r_env.sh first." >&2
  exit 1
fi

# Optional: redirect the bulky cache off /home if quota is tight.
# export GBM_GWR_OUT=/path/to/scratch/ravi_gwr

# Keep BLAS from spawning its own threads on top of the ones future() forks.
# Without this, 8 R workers x 8 BLAS threads = 64 threads on 8 allocated CPUs,
# which thrashes and can look like a memory problem.
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

echo "host:   $(hostname)"
echo "cpus:   ${SLURM_CPUS_PER_TASK:-NA}   mem: ${SLURM_MEM_PER_NODE:-NA} MB"
echo "start:  $(date)"

"$RSCRIPT" R/01_load_and_score.R
"$RSCRIPT" R/02_tumor_content.R
"$RSCRIPT" R/03_spatial_models.R
"$RSCRIPT" R/04_aggregate_and_report.R

echo "end:    $(date)"

# =====================================================================
# RIGHT-SIZING -- do this instead of guessing
# =====================================================================
# 1. Check partition limits:
#      sinfo -o "%.15P %.10l %.6D %.6c %.10m %.20N"
#
# 2. Run ONE slide first -- point DATA_DIR at a directory containing a single
#    #UKF*_T_ST folder (a symlink farm works well) and submit with
#    --mem=32G --time=4:00:00.
#
# 3. Measure what it really used:
#      seff <jobid>
#      sacct -j <jobid> --format=JobID,MaxRSS,MaxVMSize,Elapsed,State
#    MaxRSS is your true peak. Multiply by ~1.5 for headroom and set --mem
#    from that. Guessing high "to be safe" is not free -- an oversized request
#    queues longer and eats your fairshare.
#
# 4. If MaxRSS is uncomfortably close to the limit, lower N_CORES in
#    00_config.R rather than raising --mem. future's multicore plan FORKS, so
#    each worker starts as a copy-on-write clone of the parent; once Seurat
#    starts writing, memory scales closer to workers x object size than you
#    would like. 4 workers with 64 GB often beats 16 workers with 128 GB.
#
# 5. Step 02 (inferCNV) is the long pole: 20-60 min PER SLIDE, embarrassingly
#    parallel across slides, and much lighter on memory than step 01. Once 01
#    has cached, array it separately with a smaller --mem.
# =====================================================================
