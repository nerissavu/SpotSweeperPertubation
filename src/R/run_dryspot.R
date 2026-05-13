# %% [markdown]
# # Run SpotSweeper on Simulated Dry Spot Data
# 
# This script runs SpotSweeper's `findArtifacts()` on the two simulated
# dry spot samples (mild and extreme) and compares detected artifacts
# against the ground truth.

# %% Cell 1: Load Libraries
library(SpotSweeper)
library(SpatialExperiment)
library(scuttle)
library(DropletUtils)
library(ggplot2)
library(patchwork)

# %% Cell 2: Define paths to simulated data
# EDIT THESE if your output directory is different
mild_dir <- "data/processed/simulated_dryspot_output/HCC5NR_mild_dryspot_2"
extreme_dir <- "data/processed/simulated_dryspot_output/HCC5NR_extreme_dryspot_2"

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
# %% Cell 4: Load both simulated samples
spe_mild <- load_simulated_visium(mild_dir, "HCC5NR_mild")
spe_extreme <- load_simulated_visium(extreme_dir, "HCC5NR_extreme")

# %% Cell 5: Load ground truth labels
gt_mild <- read.csv(file.path(mild_dir, "dryspot_ground_truth.csv"), row.names = 1)
gt_extreme <- read.csv(file.path(extreme_dir, "dryspot_ground_truth.csv"), row.names = 1)

# Match barcodes and add ground truth to SPE objects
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

cat("\nMatching ground truth - Mild:\n")
spe_mild <- match_ground_truth(spe_mild, gt_mild)
cat("Matching ground truth - Extreme:\n")
spe_extreme <- match_ground_truth(spe_extreme, gt_extreme)

# %% Cell 6: Run SpotSweeper on MILD sample
cat("\n", paste(rep("=", 60), collapse = ""), "\n")
cat("Running SpotSweeper on MILD dry spot sample\n")
cat(paste(rep("=", 60), collapse = ""), "\n")

spe_mild <- findArtifacts(spe_mild,
  mito_percent = "subsets_Mito_percent",
  mito_sum = "subsets_Mito_sum",
  n_order = 5,
  name = "artifact"
)

cat("\nSpotSweeper results (MILD):\n")
print(table(spe_mild$artifact))

# %% Cell 7: Run SpotSweeper on EXTREME sample
cat("\n", paste(rep("=", 60), collapse = ""), "\n")
cat("Running SpotSweeper on EXTREME dry spot sample\n")
cat(paste(rep("=", 60), collapse = ""), "\n")

spe_extreme <- findArtifacts(spe_extreme,
  mito_percent = "subsets_Mito_percent",
  mito_sum = "subsets_Mito_sum",
  n_order = 5,
  name = "artifact"
)

cat("\nSpotSweeper results (EXTREME):\n")
print(table(spe_extreme$artifact))

# %% Cell 8: Compare SpotSweeper detection vs ground truth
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

perf_mild <- compare_detection(spe_mild, "MILD Dry Spot")
perf_extreme <- compare_detection(spe_extreme, "EXTREME Dry Spot")

perf_summary <- rbind(perf_mild, perf_extreme)
print(perf_summary)

# %% Cell 9: Spatial Visualization - Ground Truth vs SpotSweeper Detection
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
  
  # Plot 1: Ground truth
  p1 <- ggplot(df, aes(x = x, y = y, color = ground_truth)) +
    geom_point(size = 0.5) +
    scale_color_manual(values = c("Normal" = "grey80", "Affected" = "firebrick")) +
    scale_y_reverse() +
    labs(title = "Ground Truth", color = "Status") +
    theme_minimal() +
    theme(aspect.ratio = 1, legend.position = "bottom") +
    coord_fixed()
  
  # Plot 2: SpotSweeper detection
  p2 <- ggplot(df, aes(x = x, y = y, color = spotsweeper)) +
    geom_point(size = 0.5) +
    scale_color_manual(values = c("Normal" = "grey80", "Artifact" = "dodgerblue")) +
    scale_y_reverse() +
    labs(title = "SpotSweeper Detection", color = "Status") +
    theme_minimal() +
    theme(aspect.ratio = 1, legend.position = "bottom") +
    coord_fixed()
  
  # Plot 3: Gradient weight (ground truth intensity)
  p3 <- ggplot(df, aes(x = x, y = y, color = gradient_weight)) +
    geom_point(size = 0.5) +
    scale_color_gradient(low = "grey90", high = "darkred") +
    scale_y_reverse() +
    labs(title = "Degradation Gradient", color = "Weight") +
    theme_minimal() +
    theme(aspect.ratio = 1, legend.position = "bottom") +
    coord_fixed()
  
  # Plot 4: Mito %
  p4 <- ggplot(df, aes(x = x, y = y, color = mito_pct)) +
    geom_point(size = 0.5) +
    scale_color_gradient(low = "grey90", high = "red") +
    scale_y_reverse() +
    labs(title = "Mito %", color = "%") +
    theme_minimal() +
    theme(aspect.ratio = 1, legend.position = "bottom") +
    coord_fixed()
  
  # Plot 5: Total UMI
  p5 <- ggplot(df, aes(x = x, y = y, color = log10(total_umi + 1))) +
    geom_point(size = 0.5) +
    scale_color_viridis_c() +
    scale_y_reverse() +
    labs(title = "log10(UMI)", color = "log10") +
    theme_minimal() +
    theme(aspect.ratio = 1, legend.position = "bottom") +
    coord_fixed()
  
  # Plot 6: Overlap — TP, FP, FN, TN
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

# %% Cell 10: Generate and save plots
cat("Generating spatial comparison plots...\n")

p_mild <- plot_spatial_comparison(spe_mild, "Patient 1 (HCC5NR) — MILD Dry Spot")
ggsave("results/5spotsweeper_mild_dryspot_2.png", p_mild, width = 18, height = 12, dpi = 150)
cat("Saved: results/5spotsweeper_mild_dryspot_2.png\n")

p_extreme <- plot_spatial_comparison(spe_extreme, "Patient 2 (HCC5NR) — EXTREME Dry Spot")
ggsave("results/5spotsweeper_extreme_dryspot_2.png", p_extreme, width = 18, height = 12, dpi = 150)
cat("Saved: results/5spotsweeper_extreme_dryspot_2.png\n")

# Display
print(p_mild)
print(p_extreme)

# %% Cell 11: Violin plots — affected vs unaffected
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

v_mild <- plot_violin_comparison(spe_mild, "MILD — Normal vs Dry Spot Regions")
v_extreme <- plot_violin_comparison(spe_extreme, "EXTREME — Normal vs Dry Spot Regions")

ggsave("results/5violin_mild_dryspot_2.png", v_mild, width = 12, height = 5, dpi = 150)
ggsave("results/5violin_extreme_dryspot_2.png", v_extreme, width = 12, height = 5, dpi = 150)

print(v_mild)
print(v_extreme)

# %% Cell 12: Save SPE objects
saveRDS(spe_mild, "results/5spe_mild_dryspot_2_spotsweeper.rds")
saveRDS(spe_extreme, "results/5spe_extreme_dryspot_2_spotsweeper.rds")
cat("\nSaved RDS files:\n")
cat("  results/5spe_mild_dryspot_2_spotsweeper.rds\n")
cat("  results/5spe_extreme_dryspot_2_spotsweeper.rds\n")
cat("\nDone!\n")

# Export mild data
coords <- spatialCoords(spe_mild)
df_mild <- data.frame(
  x = coords[, 1],
  y = coords[, 2],
  ground_truth = spe_mild$ground_truth_affected,
  artifact = spe_mild$artifact,
  mito_pct = spe_mild$subsets_Mito_percent,
  total_umi = spe_mild$sum,
  gradient_weight = spe_mild$ground_truth_weight
)
write.csv(df_mild, "results/5spe_mild_plot_data.csv", row.names = FALSE)

# Export extreme data
coords <- spatialCoords(spe_extreme)
df_extreme <- data.frame(
  x = coords[, 1],
  y = coords[, 2],
  ground_truth = spe_extreme$ground_truth_affected,
  artifact = spe_extreme$artifact,
  mito_pct = spe_extreme$subsets_Mito_percent,
  total_umi = spe_extreme$sum,
  gradient_weight = spe_extreme$ground_truth_weight
)
write.csv(df_extreme, "results/5spe_extreme_plot_data.csv", row.names = FALSE)