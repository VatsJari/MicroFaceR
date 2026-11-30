# 1. Load the package
library(MicroFaceV2)
QuickLoad()

# 2. Process data with scale bar conversion
microglia <- ProcessCellprofilerData(
  soma_file = soma_file,
  cell_file = cell_file,
  scale_bar = 0.5,  # 1 pixel = 0.5 µm
  verbose = TRUE
)

# 3. Verify that measurements are in microns
summary(microglia$object$data$Area_cell)
# Should show areas in µm² (pixels × 0.25)

# 4. Add experimental metadata
sample_info <- data.frame(
  ImageNumber_cell = unique(microglia$object$metadata$ImageNumber_cell),
  Condition = rep(c("Control", "Treatment"),
                  length.out = length(unique(microglia$object$metadata$ImageNumber_cell)))
)
microglia <- AddMetaData(microglia, sample_info, by = "ImageNumber_cell")

# 5. Run PCA (measurements already in microns)
microglia <- ApplyPCA(microglia, n_pcs = 30)

# 6. Run UMAP
microglia <- ApplyUMAP(microglia, reduction = "pca")

# 7. Cluster cells
microglia <- ClusterCells(microglia, method = "gmm")

# 8. Visualize results
PlotReductions(microglia, reduction = "umap", color_by = "gmm_cluster")

# 9. Check actual measurements in microns
# Area in µm²
hist(microglia$object$data$Area_cell,
     main = "Cell Area Distribution",
     xlab = "Area (µm²)",
     col = "steelblue")

# Perimeter in µm
hist(microglia$object$data$Perimeter_cell,
     main = "Cell Perimeter Distribution",
     xlab = "Perimeter (µm)",
     col = "darkorange")
