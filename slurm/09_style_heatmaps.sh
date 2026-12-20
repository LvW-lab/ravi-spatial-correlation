#!/bin/bash
#SBATCH --job-name=style_heatmaps
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --output=logs/09_style_%j.out
#SBATCH --error=logs/09_style_%j.err

# Submit from the repository root:
#   mkdir -p logs && sbatch slurm/09_style_heatmaps.sh
# Add --partition/--time/--account as your cluster requires.
PROJ="${SLURM_SUBMIT_DIR:-$PWD}"
PY=${PY:-python3}

echo "=== job ${SLURM_JOB_ID:-none} on $(hostname) at $(date) ==="
"$PY" --version
"$PY" -c "import pandas,numpy,matplotlib,scipy;print('deps ok')" || {
  echo "missing python deps - try: pip install --user pandas numpy matplotlib scipy" >&2; exit 1; }
ls -la "$PROJ/python/09_style_heatmaps.py" 2>&1 || echo "  !! script NOT FOUND"
ls -la "$PROJ/results/tables/07_meta.tsv"   2>&1 || echo "  !! run 07 first"
echo "=================================================="

set -euo pipefail
cd "$PROJ"
mkdir -p logs results/figures

# Everything after the script name is passed straight through, so:
#   sbatch slurm/09_style_heatmaps.sh --matrices raw delta --triangle full
"$PY" "$PROJ/python/09_style_heatmaps.py" "$@"
