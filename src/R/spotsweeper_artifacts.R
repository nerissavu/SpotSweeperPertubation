library(SpotSweeper)
library(SpatialExperiment)
library(scuttle)
library(DropletUtils)
library(HDF5Array)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  stop("Usage: Rscript src/R/spotsweeper_artifacts.R <input_dir>\n",
       "  <input_dir> should be a Space Ranger 'outs' folder, e.g.\n",
       "  data/processed/visium/HCC1R/outs")
}
input_dir <- args[1]

# Sample ID derived from the parent dir name:
# data/processed/visium/HCC1R/outs  →  HCC1R
sample_id <- basename(dirname(input_dir))
output_dir <- file.path("data/processed", paste0(sample_id, "_with_artifacts_hdf5"))

cat("Input dir:  ", input_dir, "\n")
cat("Sample ID:  ", sample_id, "\n")
cat("Output dir: ", output_dir, "\n\n")

spe <- read10xVisium(
  samples = input_dir,
  sample_id = sample_id,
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
saveHDF5SummarizedExperiment(spe, dir = output_dir, replace = TRUE)
cat("Done! Saved to", output_dir, "\n")
