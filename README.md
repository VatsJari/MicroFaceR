Here is the **final README.md** file for your GitHub repository, with your username `VatsJari` inserted in all relevant places. Save this as `README.md` in the root of your package.

---

# MicroFaceV2

**MicroFaceV2** is an R package for single‑cell morphology analysis of microglia and other cell types from CellProfiler output. It provides a complete workflow from data import to clustering, spatial visualisation, and biological interpretation.

[![R version](https://img.shields.io/badge/R-%3E%3D4.0-blue)](https://www.r-project.org/)
[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)

---

## ✨ Key Features

- **Data import** – Process CellProfiler soma/cell files, automatically detect metadata and image paths.
- **Pixel‑to‑micron conversion** – Scale measurements using a `scale_bar` parameter.
- **Dimensionality reduction** – PCA, UMAP, t‑SNE using familiar functions.
- **Clustering** – GMM (default), K‑means, or Spectral clustering, with uncertainty filtering for GMM.
- **Visualisation** – 2D plots, spatial maps, and interactive image overlays.
- **Enrichment analysis** – Identify morphological features characteristic of each cluster/group.
- **Outlier removal** – MAD‑based filtering to clean your data.
- **Morphotype annotation** – Automatic naming of clusters based on z‑score signatures.
- **Spatial statistics** – Moran’s I, Getis‑Ord Gi* and neighbourhood enrichment.

---

## 🔧 Installation

```r
# Install from GitHub
if (!require("devtools")) install.packages("devtools")
devtools::install_github("VatsJari/MicroFaceV2")
```

Alternatively, install from source:

```r
# After downloading the source tarball
install.packages("MicroFaceV2_1.0.0.tar.gz", repos = NULL, type = "source")
```

---

## 🚀 Quick Start

```r
library(MicroFaceV2)
QuickLoad()   # fast loading of essential packages

# 1. Process your CellProfiler data
microglia <- ProcessCellprofilerData(
  soma_file = "path/to/soma.txt",
  cell_file = "path/to/cell.txt",
  scale_bar = 0.454,          # µm per pixel (optional)
  verbose = TRUE
)

# 2. Add experimental metadata
sample_info <- data.frame(ImageNumber_cell = 1:10, Condition = "Treatment")
microglia <- AddMetaData(microglia, sample_info, by = "ImageNumber_cell")

# 3. Dimensionality reduction
microglia <- ApplyPCA(microglia, n_pcs = 30)
microglia <- ApplyUMAP(microglia, reduction = "pca")

# 4. Cluster cells (GMM)
microglia <- ClusterCells(microglia, method = "gmm", n_clusters = 5)

# 5. Visualise clusters on UMAP
PlotReductions(microglia, reduction = "umap", color_by = "gmm_cluster")

# 6. Spatial plot with image background (if image detected)
PlotImageSpatial(microglia, color_by = "gmm_cluster")

# 7. Feature enrichment
enrichment <- MorphoEnrichment(microglia, group_by = "gmm_cluster")
PlotEnrichment(enrichment)
```

---

## 📚 Documentation

Each function is fully documented. View help in R:

```r
?ProcessCellprofilerData
?ClusterCells
?PlotReductions
?MorphoEnrichment
```

Package vignettes:

```r
vignette("pixel_to_micron_conversion", package = "MicroFaceV2")
vignette("spatial_analysis", package = "MicroFaceV2")
```

---

## 🧬 Typical Workflow

1. **Import & clean** – `ProcessCellprofilerData`, `AddMetaData`, `CleanAssayMatrix`, `FilterOutliers`
2. **Dimension reduction** – `ApplyPCA`, `ApplyUMAP`, `ApplyTSNE`
3. **Clustering** – `ClusterCells` (GMM, K‑means, Spectral)
4. **Quality control** – `FindOptimalClusters`, `ClusterQC`
5. **Visualisation** – `PlotReductions`, `PlotSpatial`, `PlotImageSpatial`, `PlotProportions`
6. **Enrichment** – `MorphoEnrichment`, `GetTopEnrichedFeatures`
7. **Data export** – `GetReductions`, `GetAvailableColumns`

---

## 🛠️ Dependencies

**Essential packages** (automatically loaded via `QuickLoad`):
- `ggplot2`, `mclust`, `uwot`, `Rtsne`, `readr`

**Optional packages** (for advanced features):
- `ggrepel`, `patchwork`, `RColorBrewer`, `viridisLite`, `dplyr`, `tidyr`, `rstatix`, `kernlab`, `RANN`, `irlba`, `Matrix`, `cluster`

Use `LoadPackages(include_optional = TRUE)` to load all.

---

## 🤝 Contributing

Contributions are welcome! Please submit issues and pull requests via GitHub.

---

## 📄 License

This project is licensed under the **GPL‑3** license. See the [LICENSE](LICENSE) file for details.



## 📦 Package Structure

```
MicroFaceV2/
├── R/
│   ├── ProcessCellprofilerData.R
│   ├── AddMetaData.R
│   ├── CleanAssayMatrix.R
│   ├── FilterOutliers.R
│   ├── ApplyPCA.R
│   ├── ApplyUMAP.R
│   ├── ApplyTSNE.R
│   ├── ClusterCells.R
│   ├── MorphoEnrichment.R
│   ├── PlotReductions.R
│   ├── PlotSpatial.R
│   ├── PlotImageSpatial.R
│   ├── PlotProportions.R
│   ├── GetReductions.R
│   ├── GetAvailableColumns.R
│   └── QuickLoad.R
├── man/
│   └── *.Rd
├── vignettes/
│   └── pixel_to_micron_conversion.Rmd
├── DESCRIPTION
├── NAMESPACE
└── README.md
```

---

## 🙏 Acknowledgements

This package was developed using R and relies on the excellent open‑source packages listed in the dependencies. We thank the CellProfiler team for their image analysis software.
