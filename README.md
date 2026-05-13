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
│   └── run_dryspot.R             # simulated dryspot benchmark
├── notebooks/             # QC, dryspot simulation, H&E, clustering
├── data/                  # gitignored (recreatable from raw + scripts)
└── results/               # gitignored (recreatable from notebooks/scripts)
```

## Data

**HCC (GSE238264)** — 7 patients, Visium-HD. Responders: `HCC1R`, `HCC2R`, `HCC3R`, `HCC4R`. Non-responders: `HCC5NR`, `HCC6NR`, `HCC7NR`. Raw tarballs (`data/raw/GSM7661255..7661261_HCC*.tar.gz`) are gitignored; fetch with `bash scripts/download_data.sh`.

## Reproducing this analysis

Notebook outputs are committed — every figure and table can be read in-place without re-running. The steps below recreate the pipeline from scratch.

```bash
conda env create -f environment.yml && conda activate spot
bash scripts/download_data.sh    # ~600 MB into data/raw/
```

Then run, in order:

1. `notebooks/qc_all_samples.ipynb` — extracts tarballs, runs QC, writes `data/processed/clean_h5ad/`.
2. `notebooks/simulate_dryspot.ipynb` — synthetic dryspot variants → `data/processed/simulated_dryspot_output/`.
3. `Rscript src/R/spotsweeper_artifacts.R` — SpotSweeper on real samples → `data/processed/<sample>_with_artifacts_hdf5/`.
4. `Rscript src/R/run_dryspot.R` — precision/recall/F1 vs ground truth → `results/`.
5. Downstream: `notebooks/qc_hcc1r.ipynb`, `qc_diagnostics.ipynb`, `he_inspection.ipynb`.

**Canonical QC thresholds** (do not drift):
- Global: `total_counts ≥ 1`, `n_genes ≥ 100`, `pct_mito ≤ 40`.
- SpotSweeper (local): `k = 36`, `cutoff = 3.0`, OR-combined across the three metrics.

R package versions are captured by `sessionInfo()` at the bottom of each R script. Layout of `data/processed/` is documented in [`data/processed/README.md`](data/processed/README.md).

## Notebooks

| Notebook | Purpose |
| --- | --- |
| `qc_all_samples.ipynb` | Canonical batch QC across all 7 HCC samples. Produces both SpotSweeper-local and global-threshold outlier flags; writes `clean_h5ad/` + QC PDFs. |
| `qc_diagnostics.ipynb` | SpotSweeper-vs-global retention, marker-gene check, spatial overlays. Consumes the dicts populated by `qc_all_samples.ipynb`. |
| `qc_hcc1r.ipynb` | Single-sample (HCC1R) QC + comparison against R-pipeline artifact calls and k-NN local-outlier scores. |
| `simulate_dryspot.ipynb` | Uniform-quadrant degradation on HCC1R/HCC2R to produce mild/extreme dryspot ground truth (V2 simulator). |
| `he_inspection.ipynb` | Tiles Space Ranger H&E images per sample and overlays stLearn clusters on HCC1R. |
| `cluster_analysis.ipynb` | stLearn k-means + spatial LR heterogeneity (immune checkpoints + costimulatory). **Incomplete** — relies on prior-session state. |

## Archive

`Archive/` holds pre-reorganization scratch: `Untitled.ipynb`, `trythisalice.ipynb`, `simulate_dryspot_v1.ipynb` (gradient-based V1 simulator, superseded), and `qc_threshold_experiments.ipynb` (abandoned relaxed-threshold pipeline). The raw glioma sample `GSM7507311_Pt1/` referenced by V1 is gitignored. Notebooks are kept for reference; not part of the active pipeline.
