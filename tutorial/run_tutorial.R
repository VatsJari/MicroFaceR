# ==============================================================================
# MicroFaceR tutorial: a complete single-cell microglial morphology analysis
#
# Runs the whole package on the simulated CellProfiler export in data/ and
# writes every figure used by TUTORIAL.md into figures/.
#
#   setwd("tutorial"); source("run_tutorial.R")
#
# Verified end to end on R 4.3.3 with mclust 6.0.1. Every call below has been
# executed; the three calls that are commented out are commented out because
# the underlying function is currently broken, not because they are optional
# (see KNOWN_ISSUES.md for the one-line patches).
# ==============================================================================

# ------------------------------------------------------------------ 0. setup
# The package declares no imports in its NAMESPACE, so its dependencies have
# to be ATTACHED, not merely installed. QuickLoad() does that. Skipping this
# step makes GMM clustering fail with a cryptic error (KNOWN_ISSUES.md #1).
if (requireNamespace("MicroFaceR", quietly = TRUE)) {
  library(MicroFaceR)
} else {
  message("MicroFaceR not installed; sourcing R/ from the repository instead.")
  for (f in list.files("../R", pattern = "\\.R$", full.names = TRUE)) source(f)
}
QuickLoad(include_optional = TRUE)

dir.create("figures", showWarnings = FALSE)
fig <- function(name, plot, w = 7, h = 5) {
  ggplot2::ggsave(file.path("figures", name), plot, width = w, height = h, dpi = 110)
  invisible(plot)
}

# ------------------------------------------------- 1. import the CP export
# The two input files are a CellProfiler export in PIXELS. scale_bar converts
# lengths by 0.454 µm/px and areas by 0.454^2, and deliberately leaves the
# centroid columns in pixels so they still index the image raster.
micro <- ProcessCellprofilerData(
  soma_file = "data/example_Soma_Iba.txt",
  cell_file = "data/example_Cell_Iba.txt",
  scale_bar = 0.454,
  verbose   = TRUE
)

cat("\ncells:", nrow(micro$object$metadata),
    " features:", ncol(micro$object$data), "\n")
cat("derived features:", paste(colnames(micro$object$computed_features), collapse = ", "), "\n")

# What is available to plot or group by, and where it lives
str(GetAvailableColumns(micro), max.level = 1)
GetAvailableColumns(micro, pattern = "Skeleton")

# ------------------------------------------------- 2. attach the sample sheet
# Joins on a metadata column of the object. ImageNumber became
# ImageNumber_cell when the soma and cell tables were merged.
sheet <- read.csv("data/example_sample_sheet.csv")
micro <- AddMetaData(micro, sheet, by = "ImageNumber_cell", verbose = TRUE)
print(table(micro$object$metadata$Condition))

# ------------------------------------------------- 3. QC before any embedding
qc <- CheckPCAQuality(micro, plot = FALSE)
cat("\nNA values:", qc$na_count, sprintf("(%.3f%%)", qc$na_percentage),
    " zero-variance features:", length(qc$zero_variance_features), "\n")

# Drop cells with missing measurements. CellProfiler emits NaN for shape
# descriptors it cannot compute on objects clipped at the field of view.
micro <- CleanAssayMatrix(micro, remove_na = TRUE, remove_infinite = TRUE, verbose = TRUE)

# Outlier removal MUST precede the embedding: FilterOutliers clears any
# existing PCA/UMAP/clustering result, so running it afterwards silently
# discards the work.
micro <- FilterOutliers(micro, method = "mad", mad_threshold = 5, verbose = TRUE)
fig("fig05_outlier_qc.png", micro$outlier_summary$plot, w = 8, h = 5)

# ------------------------------------------------- 4. linear embedding
micro <- ApplyPCA(micro, n_pcs = 20, verbose = TRUE)
ve <- micro$reductions$pca$variance_explained
cat(sprintf("\nPC1-PC5 variance explained: %s\n",
            paste(sprintf("%.1f%%", 100 * ve[1:5]), collapse = ", ")))
cat(sprintf("PCs needed for 85%%: %d\n",
            which(micro$reductions$pca$cumulative_variance >= 0.85)[1]))

fig("fig01_pca_features.png",
    PlotReductions(micro, reduction = "pca",
                   color_by = c("Area_cell", "Skeleton_Length", "RI"),
                   pt_size = 0.6, facet_ncol = 3), w = 12, h = 4)

# ------------------------------------------------- 5. non-linear embeddings
micro <- ApplyUMAP(micro, reduction = "pca", n_neighbors = 30, min_dist = 0.3,
                   seed = 42, verbose = TRUE)
micro <- ApplyTSNE(micro, reduction = "pca", perplexity = 30, seed = 42, verbose = TRUE)

fig("fig02_umap_condition.png",
    PlotReductions(micro, reduction = "umap", color_by = "Condition",
                   pt_size = 0.8, palette = "Set1"))
fig("fig03_umap_morphology.png",
    PlotMultiple(micro, reduction = "umap",
                 variables = c("Skeleton_Length", "Endpoints", "Area_soma", "Solidity_cell"),
                 ncol = 2, pt_size = 0.5), w = 9, h = 7)

# ------------------------------------------------- 6. how many morphotypes?
# cluster_method = "kmeans" runs elbow, silhouette and gap. The GMM/BIC branch
# is left out because it errors (KNOWN_ISSUES.md #3), and plot = FALSE because
# the built-in diagnostic panel indexes a fourth plot that only the GMM branch
# creates (#8), so the three panels are assembled here instead.
opt <- FindOptimalClusters(micro, use = "pca", n_pcs = 10, k_range = 2:8,
                           methods = "all", cluster_method = "kmeans",
                           n_boot = 25, plot = FALSE, verbose = TRUE)
cat("\nrecommended k per criterion:\n")
print(unlist(opt$recommended_k[c("elbow", "silhouette", "gap")]))
cat("consensus (median):", opt$recommended_k$consensus$median, "\n")

m <- opt$metrics
panel <- function(k, y, ylab, ttl, best) {
  ggplot2::ggplot(data.frame(k = k, y = y), ggplot2::aes(k, y)) +
    ggplot2::geom_line(colour = "grey40") +
    ggplot2::geom_point(size = 2) +
    ggplot2::geom_vline(xintercept = best, linetype = "dashed", colour = "firebrick") +
    ggplot2::labs(title = ttl, subtitle = paste("suggests k =", best),
                  x = "number of clusters (k)", y = ylab) +
    ggplot2::theme_minimal(base_size = 11)
}
fig("fig06_optimal_k.png",
    patchwork::wrap_plots(
      panel(m$elbow$k_values, m$elbow$wss, "within-cluster SS", "Elbow", m$elbow$optimal_k),
      panel(m$silhouette$k_values, m$silhouette$avg_silhouette, "mean silhouette",
            "Silhouette", m$silhouette$optimal_k),
      panel(m$gap$k_values, m$gap$gap, "gap statistic", "Gap", m$gap$optimal_k),
      ncol = 3), w = 12, h = 4)

# ------------------------------------------------- 7. cluster into morphotypes
# n_pcs = 5 is deliberate, not a default. ClusterCells(use = "pca") rescales
# the PCA embedding to unit variance and runs PCA on it again, which strips
# the variance ordering off the components; past about 5 inputs the GMM either
# fails to fit or collapses to one component (KNOWN_ISSUES.md #4 and #9).
micro <- ClusterCells(micro, method = "gmm", use = "pca",
                      n_pcs = 5, n_clusters = 4,
                      filter_low_confidence = FALSE,
                      seed = 42, verbose = TRUE)
print(table(micro$object$metadata$gmm_cluster))

fig("fig04_umap_clusters.png",
    PlotReductions(micro, reduction = "umap", color_by = "gmm_cluster",
                   pt_size = 0.8, palette = "Dark2"))   # label = TRUE errors, KNOWN_ISSUES #7
fig("fig07_cluster_composition.png",
    PlotProportions(micro, x = "Condition", fill = "gmm_cluster",
                    show_percentages = TRUE, position = "fill"), w = 6, h = 5)

# ------------------------------------------------- 8. what defines a cluster?
enr <- MorphoEnrichment(micro, group_by = "gmm_cluster",
                        test_method = "kruskal.test", p_adjust_method = "fdr",
                        show_heatmap = FALSE, verbose = TRUE)
top <- GetTopEnrichedFeatures(enr, n = 6, by = "both")
print(top)
fig("fig08_enrichment_heatmap.png", PlotEnrichment(enr, top_n_heatmap = 10), w = 8, h = 8)

# Single features behind the cluster labels, with a non-parametric test
fig("fig09_violin_skeleton.png",
    PlotViolins(micro, x = "gmm_cluster", y = "Skeleton_Length",
                color_by = "gmm_cluster", add_sig = "kruskal",
                y_label = "Skeleton length (µm)", palette = "Dark2"), w = 7, h = 5)
fig("fig10_violin_condition.png",
    PlotViolins(micro, x = "Condition", y = "RI", color_by = "Condition",
                add_sig = "pairwise", sig_test = "wilcox.test",
                y_label = "Ramification index", palette = "Set1"), w = 6, h = 5)

# ------------------------------------------------- 9. put it back in the tissue
fig("fig11_spatial_clusters.png",
    PlotSpatial(micro, color_by = "gmm_cluster", pt_size = 0.9,
                facet_by = "Animal", facet_ncol = 3, palette = "Dark2",
                aspect_ratio = 1), w = 11, h = 7.5)
fig("fig12_spatial_skeleton.png",
    PlotSpatial(micro, color_by = "Skeleton_Length", pt_size = 1.1,
                facet_by = "Condition", palette = "viridis",
                aspect_ratio = 1), w = 10, h = 5)

# Both broken in the current version: PlotDensity() on any input (discrete
# fill scale applied to a continuous density), PlotImageSpatial() on any
# dataset with more than one image (partial matching of $full_path).
# PlotDensity(micro, space = "umap", facet_by = "Condition")            # KNOWN_ISSUES #5
# PlotImageSpatial(micro, image_number = 4, color_by = "gmm_cluster")   # KNOWN_ISSUES #6

# ------------------------------------------------ 10. export for downstream use
tab <- GetReductions(micro, reduction = "umap", include_metadata = TRUE,
                     include_features = TRUE,
                     features = c("Area_cell", "Area_soma", "Skeleton_Length",
                                  "Endpoints", "RI", "Solidity_cell"))
cat("\nexport table:", nrow(tab), "cells ×", ncol(tab), "columns\n")
write.csv(tab, "umap_with_morphology.csv", row.names = FALSE)
saveRDS(micro, "microglia_analysis.rds")

# ------------------------------------------------ 11. did it recover the truth?
# The simulated data carries the morphological state each cell was drawn from.
# No pipeline step ever saw these labels, so this is an honest check of what
# the unsupervised clustering did and did not recover.
truth <- read.csv("data/example_ground_truth.csv")
md    <- micro$object$metadata
key   <- paste(md$ImageNumber_cell, md$ObjectNumber_cell)
state <- truth$true_state[match(key, paste(truth$ImageNumber, truth$ObjectNumber))]
cat("\ncluster vs planted morphological state:\n")
print(table(cluster = md$gmm_cluster, planted = state))

cat("\nDone. Figures in figures/\n")
print(sessionInfo()$otherPkgs[c("mclust", "ggplot2")] |> names())
