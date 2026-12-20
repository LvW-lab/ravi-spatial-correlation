#!/bin/bash
#SBATCH --job-name=cnv_burden
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --output=logs/02b_cnv_burden_%j.out
#SBATCH --error=logs/02b_cnv_burden_%j.err

# Submit from the repository root:
#   mkdir -p logs && sbatch slurm/02b_cnv_burden.sh
# Add --partition/--time/--account as your cluster requires.
PROJ="${SLURM_SUBMIT_DIR:-$PWD}"
RSCRIPT="${RSCRIPT:-$(command -v Rscript)}"   # override: RSCRIPT=/path/to/Rscript sbatch ...

# Diagnostics FIRST, before `set -e` can abort silently.

echo "=== job ${SLURM_JOB_ID:-none} on $(hostname) at $(date) ==="
echo "PWD     : $PWD"
echo "PROJ    : $PROJ"
echo "RSCRIPT : $RSCRIPT"
ls -la "$PROJ/R/02b_cnv_burden.R" 2>&1 || echo "  !! R script NOT FOUND"
ls -la "$PROJ/R/00_config.R"      2>&1 || echo "  !! 00_config.R NOT FOUND"
echo "=================================================="

set -euo pipefail

[ -d "$PROJ" ]                     || { echo "project dir missing: $PROJ" >&2; exit 1; }
[ -x "$RSCRIPT" ]                  || { echo "Rscript not executable: $RSCRIPT" >&2; exit 1; }
[ -f "$PROJ/R/02b_cnv_burden.R" ]  || { echo "R script missing" >&2; exit 1; }
[ -f "$PROJ/R/00_config.R" ]           || { echo "00_config.R missing from R/" >&2; exit 1; }
[ -f "$PROJ/R/utils_config_bridge.R" ] || { echo "utils_config_bridge.R missing from R/" >&2; exit 1; }

cd "$PROJ"
mkdir -p logs results/tables results/cache

export TOP_FRAC="${TOP_FRAC:-0.10}"
export MIN_GENES="${MIN_GENES:-30}"
export CAL_QUANTILE="${CAL_QUANTILE:-1.0}"

set +e
"$RSCRIPT" "$PROJ/R/02b_cnv_burden.R"
rc=$?
set -e

echo "=== Rscript exit code: $rc ==="
sacct -j "${SLURM_JOB_ID:-0}" --format=JobID,MaxRSS,Elapsed,State 2>/dev/null || true
exit $rc
