# MicroFaceR

[![R version](https://img.shields.io/badge/R-%3E%3D4.0-blue)](https://www.r-project.org/)
[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)

## 📦 Installation

### Option 1: Install from GitHub (Recommended)
```r
# Install devtools if not already installed
if (!require("devtools")) install.packages("devtools")

# Install MicroFaceR
devtools::install_github("VatsJari/MicroFaceR")
```

### Option 2: Install from Local Source
```r
# Navigate to package directory and run
install.packages("path/to/MicroFaceR", repos = NULL, type = "source")
```

### Option 3: Load Without Installation (Development)
```r
# Load all functions directly
source("R/ProcessCellprofilerData.R")
source("R/ApplyPCA.R")
source("R/ApplyUMAP.R")
source("R/ApplyTSNE.R")
source("R/PlotReductions.R")
source("R/GetAvailableColumns.R")
# ... source all other R files
```

## 🚀 Quick Start

### 1. Load the Package
```r
library(MicroFaceR)

# Optional: Quick load dependencies (5-10x faster)
QuickLoad()
```

### 2. Minimal Working Example
```r
# Load your CellProfiler data
microglia <- ProcessCellprofilerData(
  soma_file = "path/to/soma_measurements.txt",
  cell_file = "path/to/cell_measurements.txt"
)

# Run dimensionality reduction
microglia <- ApplyPCA(microglia, n_pcs = 30)
microglia <- ApplyUMAP(microglia)

# Visualize
PlotReductions(microglia, reduction = "umap", color_by = "Area_cell")
```

## 📋 Complete Test Script

### How to Run:
```bash
# In R console:
source("test_script.R")

# Or run line by line in RStudio
```

### Script Structure Overview:
```
STEP 1: Process Data          → ProcessCellprofilerData()
STEP 2: Quality Check         → CheckPCAQuality()
STEP 3: Clean Data            → CleanAssayMatrix()
STEP 4: Add Metadata          → AddMetaData()
STEP 5-7: Run Reductions      → ApplyPCA(), ApplyUMAP(), ApplyTSNE()
STEP 8: Explore Data          → GetAvailableColumns()
STEP 9-10: Visualize          → PlotReductions(), PlotMultiple()
STEP 11: Extract Data         → GetReductions()
STEP 14-15: Advanced Plots    → PlotSpatial()
```

## 🎯 Key Functions Quick Reference

### Data Processing
```r
# Process CellProfiler output
obj <- ProcessCellprofilerData(soma_file, cell_file)

# Add experimental metadata
obj <- AddMetaData(obj, metadata_df, by = "ImageNumber_cell")

# Clean data
obj <- CleanAssayMatrix(obj, remove_na = TRUE, remove_infinite = TRUE)
```

### Dimensionality Reduction
```r
# PCA (required for UMAP/t-SNE)
obj <- ApplyPCA(obj, n_pcs = 30, na.action = "omit")

# UMAP (on PCA)
obj <- ApplyUMAP(obj, reduction = "pca", n_neighbors = 30)

# t-SNE (on PCA)
obj <- ApplyTSNE(obj, reduction = "pca", perplexity = 30)
```

### Visualization
```r
# Basic plot
PlotReductions(obj, reduction = "umap", color_by = "Condition")

# Multiple variables (faceted)
PlotReductions(obj, reduction = "tsne",
               color_by = c("Area_cell", "RI", "area_ratio"))

# With size/shape aesthetics
PlotReductions(obj, reduction = "pca",
               color_by = "Condition",
               size_by = "Area_cell",
               shape_by = "Condition")

# Quick multi-variable plot
PlotMultiple(obj, variables = c("Area_cell", "RI", "Perimeter_cell"))

# Spatial coordinates
PlotSpatial(obj, x_coord = "Center_X_soma.1", y_coord = "Center_Y_soma.1")
```

### Data Exploration & Export
```r
# See available columns
GetAvailableColumns(obj)
GetAvailableColumns(obj, pattern = "Area")
GetAvailableColumns(obj, categories = "metadata")

# Extract data for export
plot_data <- GetReductions(obj,
                          reduction = "umap",
                          include_metadata = TRUE,
                          include_features = TRUE)

# Save results
saveRDS(obj, "analysis_results.rds")
write.csv(plot_data, "umap_coordinates.csv")
```

## ⚙️ Key Parameters Explained

### Point Size Control (`pt_size`)
```r
# Small points for dense clusters (5000+ cells)
PlotReductions(obj, pt_size = 0.5)

# Medium points for typical datasets (1000-5000 cells)
PlotReductions(obj, pt_size = 1.5)

# Large points for sparse data (<1000 cells)
PlotReductions(obj, pt_size = 3.0)

# Variable sizing
PlotReductions(obj, size_by = "Area_cell", size_range = c(1, 6))
```

### Color Palettes (`palette`)
```r
# Continuous data
PlotReductions(obj, palette = "viridis")     # Viridis (default)
PlotReductions(obj, palette = "plasma")      # Plasma
PlotReductions(obj, palette = "magma")       # Magma

# Categorical data (RColorBrewer)
PlotReductions(obj, palette = "Set1")        # For 2-9 categories
PlotReductions(obj, palette = "Dark2")       # For 2-8 categories
PlotReductions(obj, palette = "Paired")      # For paired data

# Custom colors
PlotReductions(obj, palette = c("red", "blue", "green"))
```

## 📁 Expected File Structure

### Input Files (CellProfiler)
```
📁 Your Data Folder
├── sample1_Soma.txt      # Soma measurements
├── sample1_Cell.txt      # Cell measurements
├── sample2_Soma.txt      # Multiple samples
└── sample2_Cell.txt
```

### Output Structure
```r
microglia <- ProcessCellprofilerData(soma_file, cell_file)
# Results in object with structure:
microglia$object$data           # Feature matrix
microglia$object$metadata        # Cell metadata
microglia$object$computed_features # Calculated features
microglia$reductions$pca         # PCA results
microglia$reductions$umap        # UMAP coordinates
microglia$reductions$tsne        # t-SNE coordinates
```

## 🔧 Troubleshooting

### Common Errors & Solutions

**Error: "PCA failed: infinite or missing values"**
```r
# Solution: Check and clean data first
qc <- CheckPCAQuality(obj)
obj <- CleanAssayMatrix(obj, remove_na = TRUE, remove_infinite = TRUE)
```

**Error: "Column 'X' not found in PlotReductions"**
```r
# Solution: See available columns
GetAvailableColumns(obj)
# Then use exact column name
PlotReductions(obj, color_by = "exact_column_name")
```

**Error: "UMAP results vary each time"**
```r
# Solution: Set seed for reproducibility
obj <- ApplyUMAP(obj, seed = 42)
```

**Error: "Patchwork not installed"**
```r
# Install for multi-panel plots
install.packages("patchwork")
```

## 📊 Example Workflows

### Complete Analysis Pipeline (10 lines)
```r
library(MicroFaceR)
QuickLoad()

# Process
data <- ProcessCellprofilerData("soma.txt", "cell.txt")

# Reduce
data <- ApplyPCA(data, n_pcs = 30)
data <- ApplyUMAP(data)
data <- ApplyTSNE(data)

# Visualize
PlotReductions(data, reduction = "umap", color_by = "Condition")
PlotMultiple(data, variables = c("Area_cell", "RI", "area_ratio"))

# Export
results <- GetReductions(data, reduction = "umap", include_metadata = TRUE)
```

### Quality Control Dashboard
```r
library(patchwork)

p1 <- PlotReductions(data, "umap", "Condition", label = TRUE)
p2 <- PlotReductions(data, "pca", "Area_cell", palette = "viridis")
p3 <- PlotReductions(data, "tsne", "RI", palette = "plasma")
p4 <- PlotMultiple(data, variables = c("Area_cell", "RI", "area_ratio"))

(p1 | p2) / (p3 | p4)
```

### Publication-Ready Figure
```r
PlotReductions(data, reduction = "umap",
               color_by = "Condition",
               pt_size = 2.0,
               palette = "Set1",
               show_legend = TRUE) +
  theme_classic() +
  labs(x = "UMAP 1", y = "UMAP 2", color = "Treatment")

# Save
ggsave("figure1.pdf", width = 8, height = 6)
```

## 📋 Requirements

### R Packages (auto-installed with QuickLoad)
```
Required:
- ggplot2     (visualization)
- uwot        (UMAP)
- Rtsne       (t-SNE)
- RcppML      (matrix operations)

Optional but recommended:
- patchwork   (multi-panel plots)
- RColorBrewer (color palettes)
- viridisLite (color scales)
- ggrepel     (plot labels)
```

### System Requirements
- R >= 4.0
- Memory: 8GB+ recommended for >10,000 cells
- OS: Windows, macOS, Linux

## 🎯 Quick Command Summary

```r
# Most Used Commands
ProcessCellprofilerData()  # Load data
ApplyPCA()                  # Run PCA (always first)
ApplyUMAP()                 # Run UMAP
PlotReductions()            # Plot results
GetAvailableColumns()       # See what to plot
GetReductions()             # Export data
```

## 📚 Documentation

Access function documentation in R:
```r
?ProcessCellprofilerData
?PlotReductions
?GetAvailableColumns
```

## 🐛 Reporting Issues

If you encounter problems:
1. Run `sessionInfo()` and include output
2. Provide minimal reproducible example
3. Report at: [GitHub Issues URL]

---

**Happy Analyzing!** 🧬🔬
