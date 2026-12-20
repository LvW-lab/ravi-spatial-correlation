#!/bin/bash
#SBATCH --job-name=gwr_step01
#SBATCH --output=logs/step01_%j.out
#SBATCH --error=logs/step01_%j.err
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=8:00:00
# =====================================================================
# Step 01 alone, to measure real memory use before the full pipeline.
#
#   mkdir -p logs && sbatch slurm/step01.sh
#
# WHY NOT `module load`: `module` is a shell FUNCTION defined by the modules
# init script, not a binary on PATH. Non-interactive batch shells never source
# ~/.bashrc, so the function does not exist -- hence "module: not found".
# Sourcing the init script fixes it; using R's absolute path avoids the whole
# question. This script tries the first and falls back to the second.
# =====================================================================
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"

# Fallback Rscript if no module system is available (override via env).
RSCRIPT_ABS="${RSCRIPT_ABS:-$(command -v Rscript || true)}"
R_MODULE="${R_MODULE:-r/4.4}"

# Try to initialise the module system, in the usual locations.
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

if [ ! -x "$RSCRIPT" ]; then
  echo "ERROR: no usable Rscript. Set RSCRIPT_ABS." >&2
  echo "       Find it with: module load $R_MODULE && which Rscript" >&2
  exit 1
fi

export R_LIBS_USER="${R_LIBS_USER:-$HOME/R/library/4.4}"
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

echo "host:    $(hostname)"
echo "Rscript: $RSCRIPT"
"$RSCRIPT" -e 'cat(R.version.string, "\n"); cat(.libPaths()[1], "\n")'
echo "start:   $(date)"

"$RSCRIPT" R/01_load_and_score.R

echo "end:     $(date)"
echo
echo "Now measure what it actually used:  seff $SLURM_JOB_ID"
