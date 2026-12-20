#!/bin/bash
#SBATCH --job-name=cor_heatmaps
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --output=logs/08_heatmaps_%j.out
#SBATCH --error=logs/08_heatmaps_%j.err

# Submit from the repository root:
#   mkdir -p logs && sbatch slurm/08_correlation_heatmaps.sh
# Add --partition/--time/--account as your cluster requires.
PROJ="${SLURM_SUBMIT_DIR:-$PWD}"
RSCRIPT="${RSCRIPT:-$(command -v Rscript)}"   # override: RSCRIPT=/path/to/Rscript sbatch ...

echo "=== job ${SLURM_JOB_ID:-none} on $(hostname) at $(date) ==="
ls -la "$PROJ/R/08_correlation_heatmaps.R"        2>&1 || echo "  !! R script NOT FOUND"
ls -la "$PROJ/results/tables/07_meta.tsv"         2>&1 || echo "  !! run 07 first"
echo "=================================================="

set -euo pipefail
[ -x "$RSCRIPT" ]                            || { echo "Rscript not executable" >&2; exit 1; }
[ -f "$PROJ/R/08_correlation_heatmaps.R" ]   || { echo "R script missing" >&2; exit 1; }
[ -f "$PROJ/R/utils_config_bridge.R" ]       || { echo "utils_config_bridge.R missing" >&2; exit 1; }

cd "$PROJ"
mkdir -p logs results/figures

export ADJ_MODE="${ADJ_MODE:-both}"
export ORDER_ON="${ORDER_ON:-adj}"
export JACCARD_MARK="${JACCARD_MARK:-0.1}"
export OVERLAP_GLYPH="${OVERLAP_GLYPH:-#}"
# informative = colour limits ignore overlap pairs (they saturate); full = all values
export LIM_MODE="${LIM_MODE:-informative}"
export K_CLUSTERS="${K_CLUSTERS:-0}"
export FULL="${FULL:-0}"
# raw,adj,delta,local,localadj,disatt -- "local" is the paper-comparable one
export MATRICES="${MATRICES:-raw,adj,delta}"
# SETS = explicit whitelist; ADD_SETS appends; DROP_SETS removes. Empty = the
# primary set list from 07.
export SETS="${SETS:-}"
export ADD_SETS="${ADD_SETS:-}"
export DROP_SETS="${DROP_SETS:-}"
# Rows of the ranked focus strips; one figure per ordering set, per matrix.
export FOCUS_SETS="${FOCUS_SETS:-BIOCARTA_INTEGRIN_PATHWAY,PROLIFERATION}"
# own = each focus strip rescaled to its own extremes; shared = matrix scale
export FOCUS_LIM="${FOCUS_LIM:-own}"
export OVERLAP_COEF_MARK="${OVERLAP_COEF_MARK:-0.25}"
export SHOW_DIAGONAL="${SHOW_DIAGONAL:-0}"
# Dot matrices: SIZE_BY=cor (area ~ |r|) or sig (area ~ -log10 p); TRIANGLE=lower|full
export SIZE_BY="${SIZE_BY:-cor}"
export TRIANGLE="${TRIANGLE:-lower}"

set +e
"$RSCRIPT" "$PROJ/R/08_correlation_heatmaps.R"
rc=$?
set -e
echo "=== Rscript exit code: $rc ==="
exit $rc
