#!/bin/bash
#SBATCH --job-name=geneset_cor
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --output=logs/07_geneset_cor_%j.out
#SBATCH --error=logs/07_geneset_cor_%j.err

# Submit from the repository root:
#   mkdir -p logs && sbatch slurm/07_geneset_correlations.sh
# Add --partition/--time/--account as your cluster requires.
PROJ="${SLURM_SUBMIT_DIR:-$PWD}"
RSCRIPT="${RSCRIPT:-$(command -v Rscript)}"   # override: RSCRIPT=/path/to/Rscript sbatch ...

echo "=== job ${SLURM_JOB_ID:-none} on $(hostname) at $(date) ==="
echo "PWD     : $PWD"
echo "PROJ    : $PROJ"
echo "RSCRIPT : $RSCRIPT"
ls -la "$PROJ/R/07_geneset_correlations.R"   2>&1 || echo "  !! R script NOT FOUND"
ls -la "$PROJ/gmt/integrin.v2023.1.Hs.gmt"   2>&1 || echo "  !! GMT NOT FOUND"
ls -la "$PROJ/results/tables/02b_spot_cnv.tsv" 2>&1 || echo "  !! 02b output NOT FOUND - run 02b first"
echo "=================================================="

set -euo pipefail

[ -x "$RSCRIPT" ]                              || { echo "Rscript not executable" >&2; exit 1; }
[ -f "$PROJ/R/07_geneset_correlations.R" ]     || { echo "R script missing" >&2; exit 1; }
[ -f "$PROJ/R/00_config.R" ]                   || { echo "00_config.R missing from R/" >&2; exit 1; }
[ -f "$PROJ/R/utils_config_bridge.R" ]         || { echo "utils_config_bridge.R missing from R/" >&2; exit 1; }
[ -f "$PROJ/gmt/integrin.v2023.1.Hs.gmt" ]     || { echo "GMT missing" >&2; exit 1; }
[ -f "$PROJ/results/tables/02b_spot_cnv.tsv" ] || { echo "run 02b_cnv_burden.R first" >&2; exit 1; }

cd "$PROJ"
mkdir -p logs results/tables results/cache

export GMT_FILE="${GMT_FILE:-$PROJ/gmt/integrin.v2023.1.Hs.gmt}"
export JACCARD_CUT="${JACCARD_CUT:-0.85}"
export N_NULL="${N_NULL:-100}"
export MIN_DETECTED="${MIN_DETECTED:-10}"
export PURITY_VAR="${PURITY_VAR:-cnv_corr}"
export PRIMARY_ONLY="${PRIMARY_ONLY:-1}"
# Torus-shift spatial null: expensive (N_PERM shifts per pair). Set to 1 for
# the final run once timings are known.
export RUN_SPATIAL_NULL="${RUN_SPATIAL_NULL:-0}"
# both | purity | depth | none -- run all three of the first and confirm the
# surviving pairs do not change. Cache is keyed on ADJ_MODE.
export ADJ_MODE="${ADJ_MODE:-both}"
# module = AddModuleScore; pc1 = first PC of the set genes (weights by actual
# co-expression). Run both and compare split-half reliability.
export SCORE_METHOD="${SCORE_METHOD:-module}"
# 1 = per-set seeding so scores/nulls do not shift when other sets are added
export STABLE_SCORING="${STABLE_SCORING:-1}"
# Iteratively drop genes not correlating with the set's own mean (0 = off).
export COHERENCE_MIN="${COHERENCE_MIN:-0}"
# Optional GMT of the full Neftel metaprograms; overrides the 8-gene
# placeholders in 00_config.R by set name.
export NEFTEL_FILE="${NEFTEL_FILE:-$PROJ/gmt/neftel-states.tsv}"
export MIN_DETECTED_CURATED="${MIN_DETECTED_CURATED:-6}"
# Ravi et al.'s regional programs (long format: program, gene). .xlsx is read
# directly when readxl or openxlsx is installed; otherwise convert to TSV.
export RAVI_MODULES="${RAVI_MODULES:-$PROJ/gmt/modules-ravi.xlsx}"
export RAVI_REPLACE="${RAVI_REPLACE:-1}"
export PRIMARY_INTEGRIN="${PRIMARY_INTEGRIN:-BIOCARTA_INTEGRIN_PATHWAY}"

set +e
"$RSCRIPT" "$PROJ/R/07_geneset_correlations.R"
rc=$?
set -e

echo "=== Rscript exit code: $rc ==="
sacct -j "${SLURM_JOB_ID:-0}" --format=JobID,MaxRSS,Elapsed,State 2>/dev/null || true
exit $rc
