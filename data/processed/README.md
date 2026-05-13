    # data/processed/

Derived data for the SpotSweeper benchmark. Everything here is reproducible from `data/raw/` (the GEO `.tar.gz` files) — nothing here should be edited by hand.

Samples: `HCC1R`, `HCC2R`, `HCC3R`, `HCC4R` (responders) and `HCC5NR`, `HCC6NR`, `HCC7NR` (non-responders), from GEO series with prefix `GSM7661255`–`GSM7661261`.

## Layout

| Folder | Contents | Produced by | Consumed by |
|---|---|---|---|
| `visium_flat/<sample>/` | Extracted Space Ranger output (`filtered_feature_bc_matrix/`, `filtered_feature_bc_matrix.h5`, `spatial/`). No `outs/` wrapper. | `notebooks/qc_all_samples.ipynb` (extract step from `data/raw/GSM7661*_<sample>.tar.gz`) | `notebooks/qc_*.ipynb`, `notebooks/simulate_dryspot.ipynb`, `notebooks/he_inspection.ipynb` |
| `visium/<sample>/outs/` | Same Space Ranger output, wrapped in `outs/` to match `read10xVisium()`'s expected layout. | (mirrors `visium_flat/`) | `src/R/spotsweeper_artifacts.R` |
| `clean_h5ad/<sample>_clean.h5ad` | Per-sample AnnData after QC: in-tissue spots only, SpotSweeper-clean (local outliers removed at `k=36`, `cutoff=3.0` on `log_total_counts`, `log_n_genes`, `pct_counts_mt`). | `notebooks/qc_all_samples.ipynb` | Downstream analysis |
| `simulated_dryspot_output/<sample>_<severity>_<rep>/` | Synthetic dryspot ground truth. Each folder is a Visium-format dataset (`filtered_feature_bc_matrix/`, `spatial/`) plus `dryspot_ground_truth.csv` flagging degraded spots. | `notebooks/simulate_dryspot.ipynb` | `src/R/run_dryspot.R` |
| `HCC{1R,5NR}_with_artifacts_hdf5/` | `SpatialExperiment` serialized via `saveHDF5SummarizedExperiment` (`assays.h5` + `se.rds`) — SpotSweeper `findArtifacts()` results on real samples. | `src/R/spotsweeper_artifacts.R` | R analyses via `loadHDF5SummarizedExperiment()` |

## Naming conventions

**Simulated dryspot folders** — `<sample>_<severity>_dryspot[_<rep>]`:
- `severity`: `mild` or `extreme`. Defined by the `params` dict in `simulate_dryspot()`:
  - `mild`: UMI keep 0.50, target mito 0.25, dropout 0.40
  - `extreme`: UMI keep 0.12, target mito 0.50, dropout 0.75
- `_2` suffix is a **version tag** for V2 of the simulator (uniform-quadrant), not a sample number. V1 (gradient-based) is archived in `Archive/simulate_dryspot_v1.ipynb`.
- Sample assignment in current outputs: HCC1R, HCC5NR → mild; HCC2R, HCC5NR → extreme. Pairings are arbitrary; nothing intrinsic to these samples requires the assignment.

## Canonical QC thresholds

Used everywhere — do not drift:
- **Global:** `total_counts ≥ 1`, `n_genes_by_counts ≥ 100`, `pct_counts_mt ≤ 40`
- **SpotSweeper (local):** `k=36` neighbors, `cutoff=3.0`, OR-combined across the three metrics above

## Known issues / cleanup TODO

- `visium/` and `visium_flat/` hold the same data twice (~320 MB each) — kept for now because R loaders want `outs/` and Python notebooks read the flat layout. Consolidate once one loader is willing to handle both.
- `HCC1R_clean.h5ad` at the top of this folder is an orphaned duplicate of `clean_h5ad/HCC1R_clean.h5ad`; safe to delete.
- Only `HCC1R` and `HCC5NR` have `*_with_artifacts_hdf5/` outputs; the other five samples have not been run through `src/R/spotsweeper_artifacts.R` yet.
