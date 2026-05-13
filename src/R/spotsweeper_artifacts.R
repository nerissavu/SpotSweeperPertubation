library(SpotSweeper)
library(SpatialExperiment)
library(scuttle)
library(DropletUtils)
library(HDF5Array)  # Add this

spe <- read10xVisium(
  samples = "data/processed/visium/HCC5NR/outs",
  sample_id = "HCC5NR",
  type = "HDF5",
  data = "filtered",
  images = "lowres",
  load = TRUE
)
spe <- spe[, spe$in_tissue == 1]

# Gene names are Ensembl IDs — switch to symbols
rownames(spe) <- rowData(spe)$symbol
rownames(spe) <- make.unique(rownames(spe))

# Now MT- prefix will work
is_mito <- grepl("^MT-", rownames(spe))
cat("Mito genes found:", sum(is_mito), "\n")
spe <- addPerCellQCMetrics(spe, subsets = list(Mito = is_mito))
cat("Mito percent range:", range(spe$subsets_Mito_percent), "\n")

# Find regional artifacts
spe <- findArtifacts(spe,
  mito_percent = "subsets_Mito_percent",
  mito_sum = "subsets_Mito_sum",
  n_order = 5, # might need to change this
  name = "artifact"
)
table(spe$artifact)

# Save results with HDF5-aware serialization
saveHDF5SummarizedExperiment(spe, dir = "data/processed/HCC5NR_with_artifacts_hdf5", replace = TRUE)
cat("Done! Saved to HCC5NR_with_artifacts_hdf5/\n")