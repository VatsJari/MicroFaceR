# =============================================================================
# MicroFaceR: Complete Analysis Workflow Example
# =============================================================================
#
# This script demonstrates the complete analysis pipeline from raw CellProfiler
# data to dimensionality reduction, clustering, and visualization.
#
# Author: MicroFaceR Package Developers
# Date: 2024
# =============================================================================

# =============================================================================
# INITIALIZATION
# =============================================================================

library(MicroFaceR)

# Install devtools if not already installed
if (!require("devtools")) install.packages("devtools")

# Install MicroFaceR
devtools::install_github("VatsJari/MicroFaceR")


# Step 0: Load required packages (fast mode)
QuickLoad()

# =============================================================================
# STEP 1: Load and Process CellProfiler Data
# =============================================================================
cat("\n", paste(rep("=", 80), collapse = ""), "\n")
cat("STEP 1: Processing CellProfiler Data\n")
cat(paste(rep("=", 80), collapse = ""), "\n")

# Replace these paths with your actual file locations
soma_file <- "/Users/vatsjari/Documents/Phd_NN/Datasheet/phd_nn_testClassifiedObjects.txt"
cell_file <- "/Users/vatsjari/Documents/Phd_NN/Datasheet/phd_nn_testCell_Iba.txt"

#soma_file <- "/Users/vatsaljariwala/Desktop/PD_Test_MFV2/Datasheet/PD_Test_Soma_Iba.txt"
#cell_file <- "/Users/vatsaljariwala/Desktop/PD_Test_MFV2/Datasheet/PD_Test_Cell_Iba.txt"

# Process the data
microglia <- ProcessCellprofilerData(
  soma_file = soma_file,
  cell_file = cell_file,
  scale_bar = 0.454,
  verbose = TRUE
)

summary.MicroFaceR(microglia)
cat("\n✓ MicroFaceR Object Created Successfully!\n")
cat(sprintf("  Cells: %d\n", nrow(microglia$object$metadata)))
cat(sprintf("  Features: %d\n", ncol(microglia$object$data)))

# =============================================================================
# STEP 2: Data Quality Assessment
# =============================================================================
cat("\n", paste(rep("=", 80), collapse = ""), "\n")
cat("STEP 2: Data Quality Assessment\n")
cat(paste(rep("=", 80), collapse = ""), "\n")

qc <- CheckPCAQuality(microglia, plot = TRUE)

cat("\nQuality Metrics Summary:\n")
cat(sprintf("  Total cells: %d\n", qc$n_cells))
cat(sprintf("  Total features: %d\n", qc$n_features))
cat(sprintf("  NA values: %d (%.2f%%)\n", qc$na_count, qc$na_percentage))
cat(sprintf("  Infinite values: %d\n", qc$infinite_count))
cat(sprintf("  Zero-variance features: %d\n", length(qc$zero_variance_features)))

microglia <- FilterOutliers(microglia,
                            mad_threshold = 3,
                            max_outlier_features = 5,
                            remove = F)
table(microglia$object$metadata$is_outlier)
microglia$outlier_summary$plot

# =============================================================================
# STEP 3: Data Cleaning (if needed)
# =============================================================================
cat("\n", paste(rep("=", 80), collapse = ""), "\n")
cat("STEP 3: Data Cleaning\n")
cat(paste(rep("=", 80), collapse = ""), "\n")

if (qc$na_count > 0 || qc$infinite_count > 0) {
  microglia <- CleanAssayMatrix(
    microglia,
    remove_na = TRUE,
    impute_na = FALSE,
    remove_infinite = TRUE,
    remove_zero_var = TRUE,
    verbose = TRUE
  )
} else {
  cat("\n✓ Data is clean! Skipping cleaning step.\n")
}

# =============================================================================
# STEP 4: Add Metadata (Optional)
'# =============================================================================
cat("\n", paste(rep("=", 80), collapse = ""), "\n")
cat("STEP 4: Adding Metadata\n")
cat(paste(rep("=", 80), collapse = ""), "\n")

# Create sample metadata (replace with your actual metadata)
unique_images <- unique(microglia$object$metadata$ImageNumber_cell)
sample_info <- data.frame(
  ImageNumber_cell = unique_images,
  Condition = rep(c("Control", "Treatment"),
                  length.out = length(unique_images)),
  Replicate = rep(1:3, length.out = length(unique_images)),
  stringsAsFactors = FALSE
)

microglia <- AddMetaData(
  microglia,
  metadata = sample_info,
  by = "ImageNumber_cell",
  verbose = TRUE
)

cat("\n✓ Available metadata columns:\n")
print(colnames(microglia$object$metadata))
'
# =============================================================================
# STEP 5: PCA Dimensionality Reduction
# =============================================================================
cat("\n", paste(rep("=", 80), collapse = ""), "\n")
cat("STEP 5: Principal Component Analysis (PCA)\n")
cat(paste(rep("=", 80), collapse = ""), "\n")

microglia <- ApplyPCA(
  microglia,
  n_pcs = 50,
  features = NULL,
  center = TRUE,
  scale = TRUE,
  na.action = "omit",
  remove_infinite = TRUE,
  verbose = TRUE
)

# View PCA results
pca_results <- microglia$reductions$pca
cat(sprintf("\n✓ PCA Results:\n"))
cat(sprintf("  Variance PC1: %.1f%%\n", pca_results$variance_explained[1] * 100))
cat(sprintf("  Variance PC2: %.1f%%\n", pca_results$variance_explained[2] * 100))
cat(sprintf("  Cumulative variance (30 PCs): %.1f%%\n",
            sum(pca_results$variance_explained[1:30]) * 100))

# =============================================================================
# STEP 6: UMAP Dimensionality Reduction
# =============================================================================
cat("\n", paste(rep("=", 80), collapse = ""), "\n")
cat("STEP 6: UMAP Dimensionality Reduction\n")
cat(paste(rep("=", 80), collapse = ""), "\n")

microglia <- ApplyUMAP(
  microglia,
  reduction = "pca",
  n_neighbors = 30,
  n_components = 2,
  min_dist = 0.1,
  metric = "euclidean",
  spread = 1.0,
  seed = 42,
  verbose = TRUE
)

cat("\n✓ UMAP completed!\n")

# =============================================================================
# STEP 7: t-SNE Dimensionality Reduction
# =============================================================================
cat("\n", paste(rep("=", 80), collapse = ""), "\n")
cat("STEP 7: t-SNE Dimensionality Reduction\n")
cat(paste(rep("=", 80), collapse = ""), "\n")

microglia <- ApplyTSNE(
  microglia,
  reduction = "pca",
  perplexity = 30,
  n_components = 2,
  max_iter = 1000,
  theta = 0.5,
  seed = 42,
  verbose = TRUE
)

cat("\n✓ t-SNE completed!\n")

# =============================================================================
# STEP 8: Explore Available Columns for Plotting
# =============================================================================
cat("\n", paste(rep("=", 80), collapse = ""), "\n")
cat("STEP 8: Exploring Available Columns\n")
cat(paste(rep("=", 80), collapse = ""), "\n")

all_cols <- GetAvailableColumns(microglia)
cat("\n✓ Feature columns containing 'Area':\n")
area_cols <- GetAvailableColumns(microglia, pattern = "Area")

# =============================================================================
# STEP 9: Basic Visualizations (Before Clustering)
# =============================================================================
cat("\n", paste(rep("=", 80), collapse = ""), "\n")
cat("STEP 9: Basic Visualizations\n")
cat(paste(rep("=", 80), collapse = ""), "\n")

# UMAP colored by cell area
p_umap <- PlotReductions(
  microglia,
  reduction = "umap",
  color_by = "Area_cell",
  pt_size = 1.0,
  alpha = 0.7,
  palette = "viridis",
  plot_title = "UMAP - Colored by Cell Area"
)
print(p_umap)

# PCA colored by condition (if available)
if ("Condition" %in% colnames(microglia$object$metadata)) {
  p_pca <- PlotReductions(
    microglia,
    reduction = "pca",
    color_by = "Condition",
    pt_size = 1.2,
    alpha = 0.7,
    label = TRUE,
    plot_title = "PCA - Colored by Condition"
  )
  print(p_pca)
}

# =============================================================================
# STEP 10: GMM Clustering (Main Analysis)
# =============================================================================
cat("\n", paste(rep("=", 80), collapse = ""), "\n")
cat("STEP 10: GMM Clustering\n")
cat(paste(rep("=", 80), collapse = ""), "\n")

# This will fit all G values from 2 to 10 and show you BIC for each
microglia <- ClusterCells(
  microglia,
  method = "gmm",
  n_clusters = NULL,
  g_range = 2:10,
  use_bic_selection = FALSE,
  verbose = TRUE
)

# View clustering results
cat("\n✓ Clustering Results:\n")
cat(sprintf("  Cells after filtering: %d\n", nrow(microglia$object$metadata)))
cat(sprintf("  Number of clusters: %d\n",
            length(unique(microglia$object$metadata$gmm_cluster))))
cat(sprintf("  Average uncertainty: %.3f\n",
            mean(microglia$object$metadata$gmm_uncertainty)))
cat("\n  Cluster sizes:\n")
print(table(microglia$object$metadata$gmm_cluster))

# =============================================================================
# STEP 11: Visualize GMM Clusters on Reductions
# =============================================================================
cat("\n", paste(rep("=", 80), collapse = ""), "\n")
cat("STEP 11: Visualizing GMM Clusters\n")
cat(paste(rep("=", 80), collapse = ""), "\n")

# Plot clusters on UMAP
p_clusters_umap <- PlotReductions(
  microglia,
  reduction = "umap",
  color_by = "is_outlier",
  pt_size = 0.2,
  label = FALSE,
  plot_title = "GMM Clusters on UMAP"
)
print(p_clusters_umap)

# Plot clusters on PCA
p_clusters_pca <- PlotReductions(
  microglia,
  reduction = "umap",
  color_by = "gmm_cluster",
  pt_size = 1.2,
  label = FALSE,
  plot_title = "GMM Clusters on PCA"
)
print(p_clusters_pca)

# Plot classification uncertainty
p_uncertainty <- PlotReductions(
  microglia,
  reduction = "umap",
  color_by = "gmm_uncertainty",
  pt_size = 0.2,
  palette = "viridis",
  plot_title = "Classification Uncertainty (lower = more certain)"
)
print(p_uncertainty)


# Get first image's width/height from metadata
width_val <- unique(microglia$object$metadata$ImageWidth)[1]
height_val <- unique(microglia$object$metadata$ImageHeight)[1]

PlotImageSpatial(
  microglia,
  color_by = "gmm_cluster",
  image_width = width_val,
  image_height = height_val,
  crop = TRUE,
  pt_size = 1.5
)

# Faceted plot - each cluster separately
p_faceted <- PlotReductions(
  microglia,
  reduction = "umap",
  color_by = "gmm_cluster",
  pt_size = 0.1,
  facet_wrap = TRUE,
  facet_ncol = 3,
  plot_title = "Individual Cluster Distributions"
)+
  facet_grid(~gmm_cluster)
print(p_faceted)

# =============================================================================
# STEP 12: Spatial Visualization of Clusters
# =============================================================================
cat("\n", paste(rep("=", 80), collapse = ""), "\n")
cat("STEP 12: Spatial Visualization of Clusters\n")
cat(paste(rep("=", 80), collapse = ""), "\n")

# Check if spatial coordinates exist
if ("Center_X_soma.1" %in% colnames(microglia$object$metadata)) {

  # Plot clusters in spatial coordinates
  p_spatial_clusters <- PlotSpatial(
    microglia,
    x_coord = "Center_X_soma.1",
    y_coord = "Center_Y_soma.1",
    color_by = "gmm_cluster",
    pt_size = 0.8,
    alpha = 0.6,
    plot_title = "Spatial Distribution of GMM Clusters"
  )
  print(p_spatial_clusters)

  # Plot uncertainty spatially
  p_spatial_uncertainty <- PlotSpatial(
    microglia,
    color_by = "gmm_uncertainty",
    pt_size = 0.8,
    palette = "viridis",
    plot_title = "Spatial Distribution of Uncertainty"
  )
  print(p_spatial_uncertainty)

  # Facet by cluster
  p_spatial_facet <- PlotSpatial(
    microglia,
    color_by = "gmm_cluster",
    pt_size = 0.6,
    facet_by = "gmm_cluster",
    facet_ncol = 3,
    plot_title = "Individual Cluster Spatial Patterns"
  )
  print(p_spatial_facet)

  # Facet by condition if available
  if ("Condition" %in% colnames(microglia$object$metadata)) {
    p_spatial_condition <- PlotSpatial(
      microglia,
      color_by = "gmm_cluster",
      pt_size = 0.6,
      facet_by = "Condition",
      plot_title = "Clusters by Experimental Condition"
    )
    print(p_spatial_condition)
  }
}

# =============================================================================
# STEP 13: K-means Clustering (Comparison)
# =============================================================================
cat("\n", paste(rep("=", 80), collapse = ""), "\n")
cat("STEP 13: K-means Clustering (Comparison)\n")
cat(paste(rep("=", 80), collapse = ""), "\n")

microglia <- ClusterCells(
  microglia,
  method = "kmeans",
  use = "pca",
  n_pcs = 30,
  n_clusters = 7,
  verbose = TRUE
)

# Visualize K-means results
p_kmeans <- PlotReductions(
  microglia,
  reduction = "umap",
  color_by = "kmeans_cluster",
  pt_size = 1.2,
  plot_title = "K-means Clusters on UMAP"
)
print(p_kmeans)

# =============================================================================
# STEP 14: Multi-panel Comparison (GMM vs K-means)
# =============================================================================
if (requireNamespace("patchwork", quietly = TRUE)) {

  cat("\n", paste(rep("=", 80), collapse = ""), "\n")
  cat("STEP 14: Multi-panel Comparison\n")
  cat(paste(rep("=", 80), collapse = ""), "\n")

  p_gmm <- PlotReductions(microglia, reduction = "umap",
                          color_by = "gmm_cluster", pt_size = 1.0)
  p_kmeans <- PlotReductions(microglia, reduction = "umap",
                             color_by = "kmeans_cluster", pt_size = 1.0)
  p_uncert <- PlotReductions(microglia, reduction = "umap",
                             color_by = "gmm_uncertainty", pt_size = 1.0,
                             palette = "viridis")

  comparison <- (p_gmm | p_kmeans) / p_uncert +
    patchwork::plot_annotation(
      title = "Clustering Method Comparison",
      subtitle = paste("GMM (", length(unique(microglia$object$metadata$gmm_cluster)),
                       "clusters) vs K-means (5 clusters)")
    )

  print(comparison)
}

# =============================================================================
# STEP 15: Cluster Quality Assessment
# =============================================================================
cat("\n", paste(rep("=", 80), collapse = ""), "\n")
cat("STEP 15: Cluster Quality Assessment\n")
cat(paste(rep("=", 80), collapse = ""), "\n")

# Cluster sizes
cat("\n✓ GMM Cluster Sizes:\n")
print(table(microglia$object$metadata$gmm_cluster))

# Uncertainty per cluster
cat("\n✓ Average Uncertainty per Cluster:\n")
uncert_by_cluster <- aggregate(
  gmm_uncertainty ~ gmm_cluster,
  data = microglia$object$metadata,
  FUN = mean
)
print(uncert_by_cluster)

# Feature means per cluster (if features exist)
if (!is.null(microglia$object$data)) {
  feature_cols <- intersect(
    c("Area_cell", "Perimeter_cell", "RI", "area_ratio", "Cyto_Area"),
    colnames(microglia$object$data)
  )

  if (length(feature_cols) > 0) {
    cat("\n✓ Average Feature Values per Cluster:\n")
    cluster_features <- aggregate(
      microglia$object$data[, feature_cols, drop = FALSE],
      by = list(Cluster = microglia$object$metadata$gmm_cluster),
      FUN = mean
    )
    print(cluster_features)
  }
}



# =============================================================================
# STEP 22: Morphological Enrichment Analysis
# =============================================================================
cat("\n", paste(rep("=", 80), collapse = ""), "\n")
cat("STEP 22: Morphological Enrichment Analysis\n")
cat(paste(rep("=", 80), collapse = ""), "\n")

# Run enrichment analysis for GMM clusters
enrichment_results <- MorphoEnrichment(
  microglia,
  group_by = "gmm_cluster",
  test_method = "kruskal.test",
  p_adjust_method = "fdr",
  scale_features = TRUE,
  verbose = TRUE,
  heatmap_colors = c("blue", "white", "red")
)

# View enrichment matrix
cat("\nEnrichment Matrix (first 6 features):\n")
print(head(enrichment_results$enrichment_matrix[, 1:6]))

# View significant features
cat("\nSignificant features (p < 0.05):\n")
print(head(enrichment_results$significant_features, 20))

# View statistics
cat("\nTop significant features:\n")
stat_sig <- enrichment_results$statistics %>%
  dplyr::filter(p_adjusted < 0.05) %>%
  dplyr::arrange(p_adjusted) %>%
  head(10)
print(stat_sig)

# Get top enriched features per cluster
top_features <- GetTopEnrichedFeatures(enrichment_results, n = 5, by = "both")
cat("\nTop enriched features per cluster:\n")
print(top_features)

# Plot heatmap
PlotEnrichment(enrichment_results)

# Enrichment for K-means clusters (if available)
if ("kmeans_cluster" %in% colnames(microglia$object$metadata)) {
  cat("\n\nRunning enrichment for K-means clusters...\n")
  kmeans_enrichment <- MorphoEnrichment(
    microglia,
    group_by = "kmeans_cluster",
    verbose = TRUE
  )
  PlotEnrichment(kmeans_enrichment)
}




# =============================================================================
# STEP 16: Multiple Variable Plotting
# =============================================================================
cat("\n", paste(rep("=", 80), collapse = ""), "\n")
cat("STEP 16: Multiple Variable Plotting\n")
cat(paste(rep("=", 80), collapse = ""), "\n")

# Plot multiple features using PlotMultiple
p_multi <- PlotMultiple(
  microglia,
  reduction = "umap",
  variables = c("Area_cell", "RI", "area_ratio", "gmm_cluster"),
  ncol = 2,
  pt_size = 1.0
)
print(p_multi)

# =============================================================================
# STEP 17: Customizing Plot Appearance
# =============================================================================
cat("\n", paste(rep("=", 80), collapse = ""), "\n")
cat("STEP 17: Customizing Plot Appearance\n")
cat(paste(rep("=", 80), collapse = ""), "\n")

# Different point sizes
p_small <- PlotReductions(microglia, reduction = "umap",
                          color_by = "gmm_cluster", pt_size = 0.5,
                          plot_title = "Small Points (pt_size = 0.5)")
print(p_small)

p_large <- PlotReductions(microglia, reduction = "umap",
                          color_by = "gmm_cluster", pt_size = 2.5,
                          plot_title = "Large Points (pt_size = 2.5)")
print(p_large)

# Different color palettes
p_viridis <- PlotReductions(microglia, reduction = "umap",
                            color_by = "gmm_cluster", palette = "viridis",
                            plot_title = "Viridis Palette")
print(p_viridis)

p_set2 <- PlotReductions(microglia, reduction = "umap",
                         color_by = "gmm_cluster", palette = "Set2",
                         plot_title = "Set2 Palette")
print(p_set2)

# Custom colors
custom_colors <- c("#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#FF7F00")
p_custom <- PlotReductions(microglia, reduction = "umap",
                           color_by = "gmm_cluster", palette = custom_colors,
                           plot_title = "Custom Colors")
print(p_custom)

# =============================================================================
# STEP 18: Data Extraction for Export
# =============================================================================
cat("\n", paste(rep("=", 80), collapse = ""), "\n")
cat("STEP 18: Data Extraction\n")
cat(paste(rep("=", 80), collapse = ""), "\n")

# Extract UMAP coordinates with metadata and clusters
umap_export <- GetReductions(
  microglia,
  reduction = "umap",
  components = "2d",
  include_metadata = TRUE,
  include_features = FALSE
)

cat(sprintf("\n✓ Exported data: %d rows × %d columns\n",
            nrow(umap_export), ncol(umap_export)))
cat("\nColumn names:\n")
print(head(colnames(umap_export), 10))

# Extract PCA coordinates with specific features
pca_export <- GetReductions(
  microglia,
  reduction = "pca",
  components = 1:10,
  include_metadata = TRUE,
  include_features = TRUE,
  features = c("Area_cell", "RI", "area_ratio")
)

# Uncomment to save to CSV
# write.csv(umap_export, "umap_with_clusters.csv", row.names = FALSE)
# write.csv(pca_export, "pca_with_features.csv", row.names = FALSE)

# =============================================================================
# STEP 19: Save Results
# =============================================================================
cat("\n", paste(rep("=", 80), collapse = ""), "\n")
cat("STEP 19: Saving Results\n")
cat(paste(rep("=", 80), collapse = ""), "\n")

# Save the complete R object
# saveRDS(microglia, file = "microglia_analysis_complete.rds")
cat("\n✓ To save the complete analysis object:\n")
cat("  saveRDS(microglia, 'microglia_analysis.rds')\n")

# Save a plot
# ggplot2::ggsave("umap_clusters.png", p_clusters_umap, width = 10, height = 8, dpi = 300)
cat("\n✓ To save a plot:\n")
cat("  ggplot2::ggsave('umap_clusters.png', p_clusters_umap, width = 10, height = 8, dpi = 300)\n")

# =============================================================================
# STEP 20: Session Information
# =============================================================================
cat("\n", paste(rep("=", 80), collapse = ""), "\n")
cat("STEP 20: Session Information\n")
cat(paste(rep("=", 80), collapse = ""), "\n")

cat("\n✓ Analysis completed successfully!\n")
cat(sprintf("  Date: %s\n", Sys.Date()))
cat(sprintf("  Cells analyzed: %d\n", nrow(microglia$object$metadata)))
cat(sprintf("  GMM clusters: %d\n",
            length(unique(microglia$object$metadata$gmm_cluster))))
cat(sprintf("  Average uncertainty: %.3f\n",
            mean(microglia$object$metadata$gmm_uncertainty)))

# =============================================================================
# FINAL SUMMARY
# =============================================================================
cat("\n", paste(rep("=", 80), collapse = ""), "\n")
cat("FINAL SUMMARY: Functions Demonstrated\n")
cat(paste(rep("=", 80), collapse = ""), "\n")

cat("\n✅ Data Processing:\n")
cat("  • ProcessCellprofilerData() - Load raw data\n")
cat("  • CheckPCAQuality() - Assess data quality\n")
cat("  • CleanAssayMatrix() - Remove problematic values\n")
cat("  • AddMetaData() - Add experimental metadata\n")

cat("\n✅ Dimensionality Reduction:\n")
cat("  • ApplyPCA() - Principal component analysis\n")
cat("  • ApplyUMAP() - UMAP visualization\n")
cat("  • ApplyTSNE() - t-SNE visualization\n")

cat("\n✅ Clustering:\n")
cat("  • ClusterCells() - GMM (default) or K-means clustering\n")
cat("  • Automatic PC selection (85% variance threshold)\n")
cat("  • Automatic cluster number selection (BIC)\n")
cat("  • Uncertainty-based filtering\n")

cat("\n✅ Visualization:\n")
cat("  • PlotReductions() - Plot on PCA/UMAP/t-SNE\n")
cat("  • PlotSpatial() - Plot spatial coordinates\n")
cat("  • PlotMultiple() - Quick faceted plots\n")
cat("  • GetAvailableColumns() - Explore available data\n")

cat("\n✅ Data Export:\n")
cat("  • GetReductions() - Extract coordinates with metadata\n")

cat("\n", paste(rep("=", 80), collapse = ""), "\n")
cat("MICROFACER ANALYSIS COMPLETE!\n")
cat(paste(rep("=", 80), collapse = ""), "\n\n")

