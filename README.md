# SpotSweeper

Benchmarking [SpotSweeper](https://bioconductor.org/packages/SpotSweeper/)'s `findArtifacts()` for regional-artifact detection on 10x Visium / Visium-HD spatial transcriptomics data, using HCC and glioma tissue plus simulated "dry spot" ground truth.

## Repository layout

```
SpotSweeper/
├── README.md
├── environment.yml          # conda env spec (Python + R 4.x + Bioconductor)
├── .gitignore               # data/, results/, h5ad, rds, tar.gz, etc.
├── scripts/
│   └── download_data.sh        # fetch raw HCC tarballs from GEO
├── src/
│   └── R/
│       ├── spotsweeper_artifacts.R    # single-sample findArtifacts()
│       └── run_dryspot.R              # simulated dryspot benchmark
├── notebooks/
│   ├── qc_all_samples.ipynb           # batch Python QC across 7 HCC samples (canonical)
│   ├── qc_diagnostics.ipynb           # SpotSweeper vs global-QC + marker/spatial diagnostics
│   ├── qc_hcc1r.ipynb                 # single-sample QC + R-pipeline comparison
│   ├── simulate_dryspot.ipynb         # synthetic dry-spot ground truth (HCC1R/HCC2R)
│   ├── he_inspection.ipynb            # H&E imagery + cluster overlay
│   └── cluster_analysis.ipynb         # stLearn clustering + LR heterogeneity
├── data/
│   ├── raw/                 # (gitignored) GSM7661*.tar.gz from GEO
│   └── processed/           # (gitignored) extracted Visium + h5ad + RDS outputs
└── results/                 # (gitignored) figures, tables, QC pdfs
```

Source files (the four `notebooks/`, the two `src/R/` scripts, `README.md`, `environment.yml`, and `.gitignore`) are tracked in git. `data/`, `results/`, and `Archive/` are excluded — `Archive/` is whitelisted exception for the user-curated preservation directory.

## Data

**Hepatocellular carcinoma (GSE238264)** — 7 patients, Visium-HD:
- Responders: `HCC1R`, `HCC2R`, `HCC3R`, `HCC4R`
- Non-responders: `HCC5NR`, `HCC6NR`, `HCC7NR`

Raw tarballs live in `data/raw/GSM7661255_HCC1R.tar.gz` … `GSM7661261_HCC7NR.tar.gz` (not tracked in git — fetch with `bash scripts/download_data.sh`). Extracted Visium data exists in two layouts (both consumed by different parts of the pipeline):
- `data/processed/visium/<sample>/outs/` — Space Ranger `outs/` wrapper (used by `src/R/spotsweeper_artifacts.R`).
- `data/processed/visium_flat/<sample>/` — flat extraction with the additional stLearn `data_SME_*_identity.csv` cluster files (used by all Python notebooks).

## Scripts

| File | Purpose |
| --- | --- |
| `src/R/spotsweeper_artifacts.R` | Run SpotSweeper on a single Visium-HD sample (currently `HCC5NR`). Loads from `data/processed/visium/<sample>/outs`, computes mito QC, calls `findArtifacts(n_order = 5)`, and serializes to `data/processed/<sample>_with_artifacts_hdf5/`. |
| `src/R/run_dryspot.R` | Run SpotSweeper on simulated dry-spot samples (mild + extreme) and benchmark detections against the per-spot `dryspot_ground_truth.csv` (precision / recall / F1). Reads from `data/processed/simulated_dryspot_output/` and writes comparison PNGs and SPE RDS files to `results/`. |

## Notebooks

- **`notebooks/qc_all_samples.ipynb`** — Batch Python QC pipeline across all 7 HCC samples (canonical, ~9 cells). Defines a `SAMPLES` dict mapping sample name → `data/raw/GSM7661*.tar.gz`, plus helpers `extract_sample()` and `run_qc_pipeline()`. For each sample: extracts to `data/processed/visium_flat/<sample>/`, loads with `sc.read_visium`, filters to in-tissue spots, computes mito + log-transformed QC metrics, then produces **two** outlier flags per spot:
  - `local_outliers` — `spotsweeper.local_outliers` on `log_total_counts` (low), `log_n_genes` (low), `pct_counts_mt` (high); 36 neighbors, cutoff = 3.0, OR-combined.
  - `global_outliers` — fixed thresholds: `total_counts < 1`, `n_genes_by_counts < 100`, `pct_counts_mt > 40`, OR-combined.

  Saves both filtered AnnDatas; the SpotSweeper-clean version is written to `data/processed/clean_h5ad/<sample>_clean.h5ad`. PDFs land in `results/qc_pdfs/`. Inline plots come from helpers `plot_combined_outliers()` and `plot_global_outliers()`. Dryspot injection moved to `simulate_dryspot.ipynb`; diagnostic comparisons moved to `qc_diagnostics.ipynb`.
- **`notebooks/qc_diagnostics.ipynb`** — Exploratory plots that consume the dicts populated by `qc_all_samples.ipynb` (`raw_adatas`, `clean_adatas_sweeper`, `clean_adatas_global`): SpotSweeper-vs-global retention summary, spatial pattern of removed spots, HCC marker gene check, total-counts spatial overlay, and a mito/zero-genes plot. Requires running `qc_all_samples.ipynb` first in the same kernel (or adapting the cells to load `clean_h5ad/` directly).
- **`notebooks/simulate_dryspot.ipynb`** — Generates synthetic dry-spot ground truth for the benchmark. Loads `data/processed/visium_flat/HCC1R/` and `HCC2R/`, applies **uniform-quadrant** degradation (mild on HCC1R, extreme on HCC2R), and writes `data/processed/simulated_dryspot_output/<sample>_<severity>_dryspot_2/` (Visium-format folders with `dryspot_ground_truth.csv`) plus `data/processed/HCC{1R,2R}_{mild,extreme}_dryspot.h5ad`. These files are consumed by `src/R/run_dryspot.R`. An earlier gradient-based simulator (V1, more biologically realistic) lives in `Archive/simulate_dryspot_v1.ipynb`.
- **`notebooks/qc_hcc1r.ipynb`** — Single-sample (HCC1R) version of the above, plus downstream comparison cells that load `results/HCC1R_full_metadata.csv` / `results/HCC5NR_full_metadata.csv` (exported from the R pipeline's HDF5 SPE) and check whether R-flagged regional artifacts correlate with QC metrics (`sum`, `detected`, `subsets_Mito_percent`) and the k-NN local-outlier scores (`k6`, `k18`, `k36`, `k60`, `k90`). Produces `data/processed/HCC1R_clean.h5ad`, `results/HCC1R_qc_*.pdf`.
- **`notebooks/he_inspection.ipynb`** — Visualizes H&E imagery for each sample. Iterates over `data/processed/visium_flat/<sample>/spatial/` and tiles the four Space Ranger image outputs (`tissue_hires_image.png`, `tissue_lowres_image.png`, `aligned_fiducials.jpg`, `detected_tissue_image.jpg`) per sample. Then overlays stLearn cluster assignments (`data_SME_*_identity.csv`) onto the H&E for HCC1R using `sc.pl.spatial` with a fixed 9-color palette.
- **`notebooks/cluster_analysis.ipynb`** — stLearn-based downstream biology on the 7 HCC samples. K-means clustering on stSME-normalized PCA with sample-specific k (HCC1R=10, HCC2R=6, HCC3R=6, HCC5NR=4, HCC6NR=9, HCC7NR=8), then spatial ligand–receptor heterogeneity (`st.tl.cci.lr` + `st.pl.het_plot`) for two LR panels: immune checkpoints (PD1/PD-L1, CTLA4, LAG3, TIM3, VISTA, HHLA2) and costimulatory pairs (4-1BB, ICOS, CD28, CD27, CD40, GITR, OX40). **Incomplete**: the `data_SME_*` AnnData objects are never loaded in this notebook (the first data cell is `data_SME_hcc2R = ` with an empty RHS), and HCC4R is missing while HCC1R is processed twice — relies on state from a prior session.

## Outputs

Processed data (`data/processed/`, gitignored):
- `data/processed/HCC{1R,5NR}_clean.h5ad` — post-QC AnnData, filtered to in-tissue spots.
- `data/processed/HCC{1R,5NR}_with_artifacts_hdf5/` — HDF5-backed `SpatialExperiment` objects (`assays.h5` + `se.rds`).
- `data/processed/clean_h5ad/HCC{1..7}{R,NR}_clean.h5ad` — cleaned AnnData for all 7 patients (from `qc_all_samples.ipynb`).
- `data/processed/simulated_dryspot_output/` — simulated mild/extreme dry-spot variants per sample, with `dryspot_ground_truth.csv`.

Results (`results/`, gitignored):
- `results/HCC{1R,5NR}_artifacts.csv`, `results/HCC{1R,5NR}_full_metadata.csv` — per-spot artifact calls and combined metadata.
- `results/qc_pdfs/` — per-sample QC PDFs from `qc_all_samples.ipynb`.
- `results/HCC{1R,5NR}_qc_*.pdf`, `results/hcc1LogGlobalQC.png` — single-sample QC plots.
- `results/5spotsweeper_*_dryspot_2.png`, `results/5violin_*_dryspot_2.png`, `results/5spe_*_dryspot_2_spotsweeper.rds` — dryspot benchmark figures and serialized SPEs.

## Environment

Conda environment spec is in `environment.yml` (env name: `spot`):

```bash
conda env create -f environment.yml
conda activate spot
```

Provides R 4.x with Bioconductor (`SpotSweeper`, `SpatialExperiment`, `scuttle`, `DropletUtils`, `HDF5Array`) and Python (`scanpy`, `anndata`, `h5py`, `leidenalg`). R dependencies are not yet pinned — `renv::init()` is a planned future step.

## Typical workflow

All commands assume the **repository root** as the working directory.

1. Place raw tarballs in `data/raw/GSM7661*.tar.gz` (already present; see Data section above).
2. Extract a sample (manual one-off, or let `qc_all_samples.ipynb` do it automatically into `data/processed/visium_flat/<sample>/`).
3. **Python QC** — open `notebooks/qc_all_samples.ipynb` and run end-to-end. Outputs: `data/processed/clean_h5ad/<sample>_clean.h5ad` + `results/qc_pdfs/<sample>_qc_*.pdf`.
4. **R artifact detection** — edit the `samples` / `sample_id` arguments at the top of `src/R/spotsweeper_artifacts.R` and run with `Rscript src/R/spotsweeper_artifacts.R`. Outputs: `data/processed/<sample>_with_artifacts_hdf5/`.
5. **Dryspot benchmark** — open `notebooks/simulate_dryspot.ipynb` and run it to generate variants under `data/processed/simulated_dryspot_output/`, then `Rscript src/R/run_dryspot.R` to compute precision/recall/F1 and save figures to `results/`.

## Reproducing this analysis

The repo tracks code, environment spec, and notebook outputs (so figures and tables can be read directly without re-running). Raw and intermediate data are excluded by `.gitignore` but are fully recoverable. Pipeline from a fresh clone:

1. **Clone and enter the repo.**
2. **Build the environment.**
   ```bash
   conda env create -f environment.yml
   conda activate spot
   ```
3. **Download raw data from GEO.**
   ```bash
   bash scripts/download_data.sh
   ```
   Pulls the 7 HCC tarballs (GSE238264) into `data/raw/`. ~600 MB total, skips files already present.
4. **Run notebooks in this order** — each writes intermediates the next one reads:
   1. `notebooks/qc_all_samples.ipynb` — extracts tarballs, runs QC, writes `data/processed/visium_flat/` and `data/processed/clean_h5ad/`.
   2. `notebooks/simulate_dryspot.ipynb` — generates synthetic dryspot variants under `data/processed/simulated_dryspot_output/`.
   3. `Rscript src/R/spotsweeper_artifacts.R` — SpotSweeper on real samples → `data/processed/<sample>_with_artifacts_hdf5/`.
   4. `Rscript src/R/run_dryspot.R` — benchmark against the simulated ground truth → `results/`.
   5. `notebooks/qc_hcc1r.ipynb`, `notebooks/qc_diagnostics.ipynb`, `notebooks/he_inspection.ipynb` — downstream analyses.

Notebook outputs are already committed, so a grader can read every figure and number in the repo without executing anything. The steps above only need to be run to *verify* reproducibility from scratch.

Software pinning lives in `environment.yml`; R package versions are recorded inline by the `sessionInfo()` block at the end of each R script. The canonical QC thresholds (global: `count ≥ 1`, `gene ≥ 100`, `mito ≤ 40`; SpotSweeper: `k=36`, `cutoff=3.0`) are documented in `data/processed/README.md`.

## Archive

`Archive/` contains preserved scratch material from the pre-reorganization tree: `Untitled.ipynb`, `trythisalice.ipynb`, `simulate_dryspot_v1.ipynb` (the gradient-based first iteration of the dry-spot simulator, superseded by V2 in `notebooks/`), and `qc_threshold_experiments.ipynb` (abandoned `run_qc_pipeline_hcc` with relaxed thresholds + "pragmatic hybrid" filtering — superseded by the canonical `run_qc_pipeline` in `qc_all_samples.ipynb`). The raw glioma sample `GSM7507311_Pt1/` referenced by `Archive/simulate_dryspot_v1.ipynb` is excluded from git (gitignored). These items are not part of the active pipeline but the notebooks are kept in version control for reference.
