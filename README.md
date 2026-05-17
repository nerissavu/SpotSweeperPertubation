# SpotSweeper

Benchmarking [SpotSweeper](https://bioconductor.org/packages/SpotSweeper/)'s `findArtifacts()` for regional-artifact detection on 10x Visium / Visium-HD data, using HCC tissue plus simulated "dry spot" ground truth.

## Repository layout

```
SpotSweeper/
├── README.md
├── environment.yml        # conda env spec (Python + R 4.x + Bioconductor)
├── .gitignore             # data/, results/, *.h5ad, *.rds, *.tar.gz, ...
├── scripts/
│   └── download_data.sh   # fetch raw HCC tarballs from GEO
├── src/R/
│   ├── spotsweeper_artifacts.R   # SpotSweeper on real samples
│   └── run_hangnail.R           # simulated dryspot benchmark
├── notebooks/             # QC, dryspot simulation, H&E, clustering
├── data/                  # gitignored (recreatable from raw + scripts)
└── results/               # gitignored (recreatable from notebooks/scripts)
```

## Data

**HCC (GSE238264)** — 7 patients, Visium-HD. Responders: `HCC1R`, `HCC2R`, `HCC3R`, `HCC4R`. Non-responders: `HCC5NR`, `HCC6NR`, `HCC7NR`. Raw tarballs (`data/raw/GSM7661255..7661261_HCC*.tar.gz`) are gitignored; fetch with `bash scripts/download_data.sh`.

## Workflow

Notebook outputs are committed — every figure and table can be read in-place without re-running. To regenerate from scratch:

```bash
conda env create -f environment.yml && conda activate spot
bash scripts/download_data.sh    # ~600 MB into data/raw/
```

The project runs two benchmarks of SpotSweeper.

### Part 1 — Local vs global QC comparison

SpotSweeper's neighborhood-aware `local_outliers` flag vs fixed global thresholds, on all 7 HCC samples. Quantifies what spatial-aware outlier detection gains (or loses) relative to naive thresholding.

1. `notebooks/qc_all_samples.ipynb` — extracts tarballs, runs QC, writes both flag sets and `data/processed/clean_h5ad/<sample>_clean.h5ad`.
2. `notebooks/qc_diagnostics.ipynb` — retention summary, spatial overlays of removed spots, HCC marker-gene check. Requires the dicts from step 1 in the same kernel.
3. *Optional:* `notebooks/qc_artifacts_per_sample.ipynb` — per-sample deep-dive (set `SAMPLE` at the top) that compares the R-pipeline artifact calls against standard QC metrics and k-NN local-outlier scores.

**Outputs:** `data/processed/clean_h5ad/`, `results/qc_pdfs/`, retention/marker plots inside `qc_diagnostics.ipynb`.

### Part 2 — Simulated dryspot artifact benchmark

Inject synthetic regional artifacts ("dry spots") into clean samples, then score `findArtifacts()` against the known ground-truth labels (precision / recall / F1).

1. `notebooks/simulate_dryspot.ipynb` — uniform-quadrant degradation on HCC1R (mild) and HCC2R (extreme); writes `data/processed/simulated_dryspot_output/<sample>_<severity>_dryspot_2/` with per-spot `dryspot_ground_truth.csv`.
2. `Rscript src/R/run_hangnail.R` — runs SpotSweeper on the degraded samples and scores detections against ground truth.
3. *Optional:* `Rscript src/R/spotsweeper_artifacts.R` — SpotSweeper on un-degraded real samples (currently `HCC1R`, `HCC5NR`) for qualitative reference.

**Outputs:** precision/recall/F1 + comparison PNGs `results/spotsweeper_*_dryspot*.png` + serialized SPEs `results/spe_*_spotsweeper.rds`.

**Canonical QC thresholds** (do not drift):
- Global: `total_counts ≥ 1`, `n_genes ≥ 100`, `pct_mito ≤ 40`.
- SpotSweeper (local): `k = 36`, `cutoff = 3.0`, OR-combined across the three metrics.

R package versions are captured by `sessionInfo()` at the bottom of each R script. Layout of `data/processed/` is documented in [`data/processed/README.md`](data/processed/README.md).

## Notebooks

| Notebook | Purpose |
| --- | --- |
| `qc_all_samples.ipynb` | Canonical batch QC across all 7 HCC samples. Produces both SpotSweeper-local and global-threshold outlier flags; writes `clean_h5ad/` + QC PDFs. |
| `qc_diagnostics.ipynb` | SpotSweeper-vs-global retention, marker-gene check, spatial overlays. Consumes the dicts populated by `qc_all_samples.ipynb`. |
| `qc_artifacts_per_sample.ipynb` | Per-sample (set `SAMPLE` at top) comparison of R-pipeline artifact calls against standard QC metrics and k-NN local-outlier scores. |
| `simulate_dryspot.ipynb` | Uniform-quadrant degradation on HCC1R/HCC2R to produce mild/extreme dryspot ground truth (V2 simulator). |
| `he_inspection.ipynb` | Tiles Space Ranger H&E images per sample and overlays stLearn clusters on HCC1R. |
| `cluster_analysis.ipynb` | stLearn k-means + spatial LR heterogeneity (immune checkpoints + costimulatory). **Incomplete** — relies on prior-session state. |

## Archive

`Archive/` holds pre-reorganization scratch: `Untitled.ipynb`, `trythisalice.ipynb`, `simulate_dryspot_v1.ipynb` (gradient-based V1 simulator, superseded), and `qc_threshold_experiments.ipynb` (abandoned relaxed-threshold pipeline). The raw glioma sample `GSM7507311_Pt1/` referenced by V1 is gitignored. Notebooks are kept for reference; not part of the active pipeline.
