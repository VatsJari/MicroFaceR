

# Option 1: Diagnostic approach
library(MicroFaceV2)

QuickLoad()


# 1. Process data
microglia <- ProcessCellprofilerData(soma_file =  "/Users/vatsaljariwala/Documents/Funding_MicroFace_V2/Human_trail_1331/154_test_rat_warsaw/#154_Soma_Iba.txt",
                                     cell_file = "/Users/vatsaljariwala/Documents/Funding_MicroFace_V2/Human_trail_1331/154_test_rat_warsaw/#154_Cell_Iba.txt")


# 1. Check data quality first
qc <- CheckPCAQuality(microglia, plot = TRUE)

# 2. Clean data if needed
microglia <- CleanAssayMatrix(microglia,
                              remove_na = TRUE,
                              impute_na = FALSE,
                              remove_infinite = TRUE)

# 3. Run PCA with safe defaults
microglia <- ApplyPCA(microglia,
                      n_pcs = 30,
                      na.action = "omit",
                      remove_infinite = TRUE)

# Option 2: Automatic approach
microglia <- ApplyPCA(microglia,
                      n_pcs = 30,
                      na.action = "impute",  # Impute NAs with median
                      remove_infinite = TRUE)




microglia <- ApplyUMAP(microglia)
microglia <- ApplyTSNE(microglia)

# 4. Visualize
PlotReductions(microglia, reduction = "umap", color_by = "RI")+coord_fixed()
PlotReductions(microglia, reduction = "pca", color_by = "Center_X_soma.1", palette = "viridis")
PlotReductions(microglia, reduction = "tsne",color_by = "Center_X_soma.1", palette = "viridis")



# 1. See what you can plot
GetAvailableColumns(microglia)
# or just features
GetAvailableColumns(microglia, categories = "features")
# or features containing "Area"
GetAvailableColumns(microglia, categories = "features", pattern = "Area")

# 2. Plot by metadata column
PlotReductions(microglia, reduction = "umap", color_by = "Area_cell")

# 3. Plot by feature column
PlotReductions(microglia, reduction = "tsne", color_by = "RI")

# 4. Plot by computed feature
PlotReductions(microglia, reduction = "umap", color_by = c("Cyto_Area", "RI"))

# 5. Plot with viridis palette for continuous data
PlotReductions(microglia,
               reduction = "umap",
               color_by = "Perimeter_cell",
               palette = "viridis")

# 6. Plot with custom color palette for categorical data
PlotReductions(microglia,
               reduction = "pca",
               color_by = "Perimeter_cell",
               palette = c("red", "blue", "green", "orange"))

# 7. Get the data for custom plotting
plot_data <- GetReductions(microglia,
                           reduction = "umap",
                           include_metadata = TRUE,
                           include_features = TRUE)
# Now you can use plot_data with any plotting library

# 5. Extract data for custom analysis
umap_data <- GetReductions(microglia, reduction = "umap")







# Faceted plot with multiple variables
PlotReductions(microglia, reduction = "tsne",
               color_by = c("Cyto_Area", "RI", "area_ratio"))
# This will now work correctly
PlotReductions(microglia, reduction = "umap",
               plot_title = NULL,
               color_by = c("Cyto_Area", "RI", "area_ratio"),
               pt_size = 0.2)

# Or using the convenience function
PlotMultiple(microglia, reduction = "tsne",
             variables = c("Cyto_Area", "RI", "area_ratio"),
             ncol = 2,
             )


# Basic spatial plot (uses default Center_X_soma.1 and Center_Y_soma.1)
PlotSpatial(microglia)

# Color by morphological feature
PlotSpatial(microglia,
            color_by = "RI",
            facet_by = "ImageNumber_cell",
            pt_size = 0.01)

# Multiple variables (faceted)
PlotSpatial(microglia, color_by = c("Cyto_Area", "RI", "area_ratio"),
            pt_size = 0.1)

# size_by with custom range
PlotSpatial(microglia,
            color_by = "RI",
            size_by = "Area_cell",
            size_range = c(0.1, 10))  # Min size 0.1, max size 10

# Size points by area
PlotSpatial(microglia,
            color_by = "Area_cell")

# Different coordinate columns
PlotSpatial(microglia,
            x_coord = "Center_X_soma",
            y_coord = "Center_Y_cell",
            color_by = "Perimeter_cell")

# Custom styling
PlotSpatial(microglia,
            color_by = "RI",
            pt_size = 2,
            alpha = 0.6,
            palette = "viridis",
            aspect_ratio = 0.8)

# Using convenience function
PlotSpatialMultiple(microglia,
                    variables = c("Cyto_Area", "RI", "Total_Branch"),
                    ncol = 2)

# Discover available coordinates
coords <- FindSpatialCoordinates(microglia)
# Then use them
PlotSpatial(microglia,
            x_coord = coords$x_coordinates[1],
            y_coord = coords$y_coordinates[1],
            color_by = "RI")



