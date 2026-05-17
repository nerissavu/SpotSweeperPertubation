# Run SpotSweeper on ONE simulated dryspot sample, compare detected artifacts
# against the ground truth, and write per-sample plots / RDS / CSV under results/.
#
# Usage:
#   Rscript src/R/run_hangnail.R <dryspot_dir>
#
# Example:
#   Rscript src/R/run_hangnail.R data/processed/simulated_dryspot_output/HCC5NR_mild_dryspot_2

library(SpotSweeper)
library(SpatialExperiment)
library(scuttle)
library(DropletUtils)
library(ggplot2)
library(patchwork)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  stop("Usage: Rscript src/R/run_hangnail.R <dryspot_dir>\n",
       "  <dryspot_dir> should be a Visium-format dryspot output folder, e.g.\n",
       "  data/processed/simulated_dryspot_output/HCC5NR_mild_dryspot_2")
}
input_dir <- args[1]
sample_id <- basename(input_dir)   # e.g. HCC5NR_mild_dryspot_2 — used as label + filename stem

cat("Input dir:  ", input_dir, "\n")
cat("Sample ID:  ", sample_id, "\n\n")

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

load_simulated_visium <- function(sample_dir, sample_id) {
  cat("Loading sample:", sample_id, "from", sample_dir, "\n")

  # --- 1. Load count matrix ---
  matrix_dir <- file.path(sample_dir, "filtered_feature_bc_matrix")
  counts <- DropletUtils::read10xCounts(matrix_dir, col.names = TRUE)
  cat("  Matrix dims:", nrow(counts), "genes x", ncol(counts), "barcodes\n")

  # --- 2. Load spatial positions ---
  pos_file <- file.path(sample_dir, "spatial", "tissue_positions_list.csv")
  positions <- read.csv(pos_file, header = FALSE)
  colnames(positions) <- c("barcode", "in_tissue", "array_row", "array_col",
                            "pxl_row_in_fullres", "pxl_col_in_fullres")

  # Filter to in-tissue spots and match barcodes
  positions <- positions[positions$in_tissue == 1, ]
  common_barcodes <- intersect(colnames(counts), positions$barcode)
  cat("  In-tissue barcodes matched:", length(common_barcodes), "\n")

  counts <- counts[, common_barcodes]
  positions <- positions[match(common_barcodes, positions$barcode), ]

  # --- 3. Load scale factors ---
  sf_file <- file.path(sample_dir, "spatial", "scalefactors_json.json")
  sfs <- jsonlite::fromJSON(sf_file)

  # --- 4. Build SpatialExperiment manually ---
  spatial_coords <- as.matrix(positions[, c("pxl_col_in_fullres", "pxl_row_in_fullres")])
  colnames(spatial_coords) <- c("x", "y")
  rownames(spatial_coords) <- common_barcodes

  col_data <- DataFrame(
    sample_id       = sample_id,
    barcode         = positions$barcode,
    in_tissue       = positions$in_tissue,
    array_row       = positions$array_row,
    array_col       = positions$array_col
  )
  rownames(col_data) <- common_barcodes

  spe <- SpatialExperiment(
    assays       = list(counts = assay(counts, "counts")),
    rowData      = rowData(counts),
    colData      = col_data,
    spatialCoords = spatial_coords,
    sample_id    = sample_id
  )

  # --- 5. Gene symbols as rownames ---
  rdata <- rowData(spe)
  sym_col <- intersect(c("Symbol", "symbol", "gene_name"), colnames(rdata))[1]
  if (!is.na(sym_col)) {
    rownames(spe) <- make.unique(as.character(rdata[[sym_col]]))
  }

  # --- 6. Mito QC ---
  is_mito <- grepl("^MT-", rownames(spe))
  cat("  Mito genes found:", sum(is_mito), "\n")
  spe <- addPerCellQCMetrics(spe, subsets = list(Mito = is_mito))
  cat("  Mito percent range:",
      round(min(spe$subsets_Mito_percent), 2), "-",
      round(max(spe$subsets_Mito_percent), 2), "\n")
  cat("  UMI count range:", min(spe$sum), "-", max(spe$sum), "\n")

  return(spe)
}

match_ground_truth <- function(spe, gt) {
  common <- intersect(colnames(spe), rownames(gt))
  cat("  Matched barcodes:", length(common), "/", ncol(spe), "\n")
  spe$ground_truth_affected <- 0
  spe$ground_truth_weight <- 0
  idx <- match(common, colnames(spe))
  gt_idx <- match(common, rownames(gt))
  spe$ground_truth_affected[idx] <- gt$dryspot_affected[gt_idx]
  spe$ground_truth_weight[idx] <- gt$dryspot_weight[gt_idx]
  return(spe)
}

compare_detection <- function(spe, label) {
  cat("\n", paste(rep("=", 60), collapse = ""), "\n")
  cat("Detection Performance:", label, "\n")
  cat(paste(rep("=", 60), collapse = ""), "\n")

  detected <- !is.na(spe$artifact) & spe$artifact == TRUE
  actual <- spe$ground_truth_affected == 1

  tp <- sum(detected & actual)
  fp <- sum(detected & !actual)
  fn <- sum(!detected & actual)
  tn <- sum(!detected & !actual)

  precision <- tp / (tp + fp)
  recall <- tp / (tp + fn)
  f1 <- 2 * precision * recall / (precision + recall)
  accuracy <- (tp + tn) / length(detected)

  cat("  Confusion Matrix:\n")
  cat(sprintf("                   Actual Affected   Actual Normal\n"))
  cat(sprintf("  Detected Artifact    %5d (TP)        %5d (FP)\n", tp, fp))
  cat(sprintf("  Detected Normal      %5d (FN)        %5d (TN)\n", fn, tn))
  cat(sprintf("\n  Precision:  %.3f\n", precision))
  cat(sprintf("  Recall:     %.3f\n", recall))
  cat(sprintf("  F1 Score:   %.3f\n", f1))
  cat(sprintf("  Accuracy:   %.3f\n", accuracy))

  return(data.frame(
    label = label,
    TP = tp, FP = fp, FN = fn, TN = tn,
    Precision = precision, Recall = recall, F1 = f1, Accuracy = accuracy
  ))
}

plot_spatial_comparison <- function(spe, label) {
  coords <- spatialCoords(spe)
  df <- data.frame(
    x = coords[, 1],
    y = coords[, 2],
    ground_truth = factor(spe$ground_truth_affected, levels = c(0, 1),
                          labels = c("Normal", "Affected")),
    spotsweeper = factor(
      ifelse(!is.na(spe$artifact) & spe$artifact == TRUE, "Artifact", "Normal"),
      levels = c("Normal", "Artifact")
    ),
    mito_pct = spe$subsets_Mito_percent,
    total_umi = spe$sum,
    gradient_weight = spe$ground_truth_weight
  )

  p1 <- ggplot(df, aes(x = x, y = y, color = ground_truth)) +
    geom_point(size = 0.5) +
    scale_color_manual(values = c("Normal" = "grey80", "Affected" = "firebrick")) +
    scale_y_reverse() +
    labs(title = "Ground Truth", color = "Status") +
    theme_minimal() +
    theme(aspect.ratio = 1, legend.position = "bottom") +
    coord_fixed()

  p2 <- ggplot(df, aes(x = x, y = y, color = spotsweeper)) +
    geom_point(size = 0.5) +
    scale_color_manual(values = c("Normal" = "grey80", "Artifact" = "dodgerblue")) +
    scale_y_reverse() +
    labs(title = "SpotSweeper Detection", color = "Status") +
    theme_minimal() +
    theme(aspect.ratio = 1, legend.position = "bottom") +
    coord_fixed()

  p3 <- ggplot(df, aes(x = x, y = y, color = gradient_weight)) +
    geom_point(size = 0.5) +
    scale_color_gradient(low = "grey90", high = "darkred") +
    scale_y_reverse() +
    labs(title = "Degradation Gradient", color = "Weight") +
    theme_minimal() +
    theme(aspect.ratio = 1, legend.position = "bottom") +
    coord_fixed()

  p4 <- ggplot(df, aes(x = x, y = y, color = mito_pct)) +
    geom_point(size = 0.5) +
    scale_color_gradient(low = "grey90", high = "red") +
    scale_y_reverse() +
    labs(title = "Mito %", color = "%") +
    theme_minimal() +
    theme(aspect.ratio = 1, legend.position = "bottom") +
    coord_fixed()

  p5 <- ggplot(df, aes(x = x, y = y, color = log10(total_umi + 1))) +
    geom_point(size = 0.5) +
    scale_color_viridis_c() +
    scale_y_reverse() +
    labs(title = "log10(UMI)", color = "log10") +
    theme_minimal() +
    theme(aspect.ratio = 1, legend.position = "bottom") +
    coord_fixed()

  df$classification <- "TN"
  df$classification[df$ground_truth == "Affected" & df$spotsweeper == "Artifact"] <- "TP"
  df$classification[df$ground_truth == "Normal" & df$spotsweeper == "Artifact"] <- "FP"
  df$classification[df$ground_truth == "Affected" & df$spotsweeper == "Normal"] <- "FN"
  df$classification <- factor(df$classification, levels = c("TP", "FP", "FN", "TN"))

  p6 <- ggplot(df, aes(x = x, y = y, color = classification)) +
    geom_point(size = 0.5) +
    scale_color_manual(values = c(
      "TP" = "forestgreen", "FP" = "orange",
      "FN" = "red", "TN" = "grey85"
    )) +
    scale_y_reverse() +
    labs(title = "Detection Accuracy", color = "Class") +
    theme_minimal() +
    theme(aspect.ratio = 1, legend.position = "bottom") +
    coord_fixed()

  combined <- (p1 | p2 | p3) / (p4 | p5 | p6) +
    plot_annotation(title = label, theme = theme(
      plot.title = element_text(size = 16, face = "bold", hjust = 0.5)
    ))

  return(combined)
}

plot_violin_comparison <- function(spe, label) {
  df <- data.frame(
    group = factor(spe$ground_truth_affected, levels = c(0, 1),
                   labels = c("Normal", "Dry Spot")),
    UMI = spe$sum,
    Mito_pct = spe$subsets_Mito_percent,
    Genes = spe$detected
  )

  p1 <- ggplot(df, aes(x = group, y = log10(UMI + 1), fill = group)) +
    geom_violin() + geom_boxplot(width = 0.1, outlier.size = 0.3) +
    scale_fill_manual(values = c("grey70", "firebrick")) +
    labs(title = "log10(UMI)") +
    theme_minimal() + theme(legend.position = "none")

  p2 <- ggplot(df, aes(x = group, y = Mito_pct, fill = group)) +
    geom_violin() + geom_boxplot(width = 0.1, outlier.size = 0.3) +
    scale_fill_manual(values = c("grey70", "firebrick")) +
    labs(title = "Mito %") +
    theme_minimal() + theme(legend.position = "none")

  p3 <- ggplot(df, aes(x = group, y = Genes, fill = group)) +
    geom_violin() + geom_boxplot(width = 0.1, outlier.size = 0.3) +
    scale_fill_manual(values = c("grey70", "firebrick")) +
    labs(title = "Genes Detected") +
    theme_minimal() + theme(legend.position = "none")

  combined <- (p1 | p2 | p3) +
    plot_annotation(title = label, theme = theme(
      plot.title = element_text(size = 14, face = "bold", hjust = 0.5)
    ))

  return(combined)
}

# ---------------------------------------------------------------------------
# Pipeline
# ---------------------------------------------------------------------------

spe <- load_simulated_visium(input_dir, sample_id)

gt <- read.csv(file.path(input_dir, "dryspot_ground_truth.csv"), row.names = 1)
cat("\nMatching ground truth:\n")
spe <- match_ground_truth(spe, gt)

cat("\n", paste(rep("=", 60), collapse = ""), "\n")
cat("Running SpotSweeper on", sample_id, "\n")
cat(paste(rep("=", 60), collapse = ""), "\n")

spe <- findArtifacts(spe,
  mito_percent = "subsets_Mito_percent",
  mito_sum = "subsets_Mito_sum",
  n_order = 5,
  name = "artifact"
)

cat("\nSpotSweeper results:\n")
print(table(spe$artifact))

perf <- compare_detection(spe, sample_id)
print(perf)

# ---------------------------------------------------------------------------
# Outputs
# ---------------------------------------------------------------------------

dir.create("results", showWarnings = FALSE, recursive = TRUE)
spatial_png <- file.path("results", paste0("spotsweeper_", sample_id, ".png"))
violin_png  <- file.path("results", paste0("violin_", sample_id, ".png"))
rds_path    <- file.path("results", paste0("spe_", sample_id, "_spotsweeper.rds"))
csv_path    <- file.path("results", paste0("spe_", sample_id, "_plot_data.csv"))

cat("\nGenerating plots...\n")
p_spatial <- plot_spatial_comparison(spe, sample_id)
ggsave(spatial_png, p_spatial, width = 18, height = 12, dpi = 150)

p_violin <- plot_violin_comparison(spe, sample_id)
ggsave(violin_png, p_violin, width = 12, height = 5, dpi = 150)

saveRDS(spe, rds_path)

coords <- spatialCoords(spe)
df_out <- data.frame(
  x = coords[, 1],
  y = coords[, 2],
  ground_truth = spe$ground_truth_affected,
  artifact = spe$artifact,
  mito_pct = spe$subsets_Mito_percent,
  total_umi = spe$sum,
  gradient_weight = spe$ground_truth_weight
)
write.csv(df_out, csv_path, row.names = FALSE)

cat("\nDone! Outputs:\n")
cat("  ", spatial_png, "\n")
cat("  ", violin_png, "\n")
cat("  ", rds_path, "\n")
cat("  ", csv_path, "\n")
