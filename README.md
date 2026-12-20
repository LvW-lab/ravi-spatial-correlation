# Spatial correlation analysis of the Ravi et al. GBM Visium cohort

Analysis code accompanying the paper. It reanalyses the UKF spatial
transcriptomics (10x Visium) glioblastoma cohort of Ravi et al., *Cancer Cell*
2022 ([doi:10.1016/j.ccell.2022.05.009](https://doi.org/10.1016/j.ccell.2022.05.009)),
using geographically weighted models to compare proliferation and gene-set
programs between invasive and core tumour regions, with CNV-derived tumour
purity as a covariate.

## Layout

```
R/        analysis pipeline (run in numeric order from the repository root)
python/   figure styling for the correlation heatmaps (step 09)
slurm/    SLURM batch scripts for each stage
setup/    R environment / package installation
gmt/      gene sets: MSigDB integrin sets, Neftel et al. states, Ravi et al. modules
```

| Step | Script | Purpose |
|------|--------|---------|
| 00 | `00_check.R`, `00_qc_report.R` | dry run; per-slide QC summary |
| 01 | `01_load_and_score.R` | load Space Ranger output, QC, normalise, score gene sets |
| 02 | `02_tumor_content.R`, `02b_cnv_burden.R` | inferCNV-based tumour content and per-spot CNV burden |
| 03 | `03_spatial_models.R` | GWR and Monte Carlo spatial tests per slide |
| 04–05 | `04_aggregate_and_report.R`, `05_interpret.R` | patient-level aggregation and summary |
| 06 | `06_cortex_control.R` | leave-one-out cortex negative control for the purity proxy |
| 07 | `07_geneset_correlations.R` | purity-adjusted gene-set correlations |
| 08–09 | `08_correlation_heatmaps.R`, `python/09_style_heatmaps.py` | heatmap figures |

Parameters, QC thresholds, excluded slides and gene sets are in
`R/00_config.R`.

## Data

The Visium data are the public deposit of Ravi et al. (see the paper's data
availability statement).
Place the `#UKFxxx_<T|C|TC|TI>_ST` sample folders in `data/` or set `DATA_DIR`.
inferCNV also needs a gene-order file (`ref/hg38_gencode_v27.txt` by default,
or set `GENE_ORDER_FILE`).

## Requirements

R ≥ 4.2 with Seurat, GWmodel, inferCNV, SPATA2 and others; Python 3 with
pandas, numpy, scipy and matplotlib for step 09.

```bash
bash setup/setup_r_env.sh          # or: Rscript setup/install_packages.R
Rscript R/00_check.R               # verify packages and data layout
```

## Running

Locally, from the repository root:

```bash
Rscript R/01_load_and_score.R
Rscript R/02_tumor_content.R
# ... and so on in numeric order
```

On a SLURM cluster, submit from the repository root:

```bash
mkdir -p logs
sbatch slurm/step01.sh                  # step 01 alone, to measure memory use
sbatch slurm/run_pipeline.sh            # steps 01–04
sbatch slurm/02b_cnv_burden.sh
sbatch slurm/07_geneset_correlations.sh
sbatch slurm/08_correlation_heatmaps.sh
sbatch slurm/09_style_heatmaps.sh
```

Add `--partition`/`--account` as your cluster requires. Paths and the R binary
can be overridden with environment variables (`DATA_DIR`, `GBM_GWR_OUT`,
`GENE_ORDER_FILE`, `RSCRIPT`, `R_MODULE`); analysis options for steps 07–08 are
documented in their SLURM scripts. Outputs are written to `results/`
(`tables/`, `figures/`, `cache/`); the cache needs roughly 3–8 GB per slide.
