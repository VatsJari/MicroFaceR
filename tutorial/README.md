# MicroFaceR tutorial

A complete, runnable analysis of single-cell microglial morphology with
MicroFaceR, from a raw CellProfiler export to spatially mapped morphotypes.

**Start here: [TUTORIAL.md](TUTORIAL.md).** It renders on GitHub with all
figures, so you can read the whole analysis and its interpretation without
running anything.

## What is in this folder

```
tutorial/
├── TUTORIAL.md             the walkthrough: every step, output and interpretation
├── KNOWN_ISSUES.md         defects found while writing it, with line numbers and patches
├── run_tutorial.R          one script that reproduces every figure below
├── data/
│   ├── example_Soma_Iba.txt        simulated CellProfiler per-soma export
│   ├── example_Cell_Iba.txt        simulated CellProfiler per-cell export
│   ├── example_sample_sheet.csv    condition, animal, hemisphere per image
│   ├── example_ground_truth.csv    the state each cell was drawn from
│   ├── images/                     synthetic Iba1 fields for the spatial overlay
│   └── README.md                   column dictionary and simulation parameters
├── scripts/
│   └── 00_make_example_data.R      the seeded generator for everything in data/
└── figures/                        output of run_tutorial.R
```

## Running it

```r
install.packages(c("ggplot2", "mclust", "uwot", "Rtsne", "readr", "ggrepel",
                   "patchwork", "RColorBrewer", "viridisLite", "dplyr", "tidyr",
                   "rstatix", "cluster", "matrixStats", "pheatmap", "ggsignif",
                   "scales", "png"))

setwd("tutorial")
source("run_tutorial.R")
```

Takes about a minute on a laptop. It works whether or not MicroFaceR is
installed: if it is not, the script sources `../R` directly, so a fresh clone
runs as is.

The last nine packages in that call are not in `DESCRIPTION` even though the
code uses them (KNOWN_ISSUES #2), which is why they are listed explicitly here.

## The example dataset

Six Iba1-stained cortical fields at day 3 after MCAo, three sham and three
lesioned, 200 segmented microglia each, 1200 cells and 34 morphological
features in total. The data are **simulated, not experimental**. Three latent
states, ramified, hypertrophic and amoeboid, were drawn from distributions
parameterised in micrometres and converted back to pixels, and in the lesioned
fields the probability of each state depends on distance from a lesion centre.

Simulating has one specific advantage for a tutorial: because the true state of
every cell is recorded in `example_ground_truth.csv` and no pipeline step ever
sees it, the last section can check what the unsupervised analysis actually
recovered. It recovers the two extremes of the activation continuum cleanly
and the intermediate state not at all, which is the useful lesson.

Do not cite any number in here as a measurement of real microglia.

## What the tutorial covers

| step | functions |
|---|---|
| import and unit conversion | `ProcessCellprofilerData`, `GetAvailableColumns` |
| experimental design | `AddMetaData` |
| quality control | `CheckPCAQuality`, `CleanAssayMatrix`, `FilterOutliers` |
| embedding | `ApplyPCA`, `ApplyUMAP`, `ApplyTSNE` |
| clustering | `FindOptimalClusters`, `ClusterCells` |
| feature enrichment | `MorphoEnrichment`, `GetTopEnrichedFeatures`, `PlotEnrichment` |
| visualisation | `PlotReductions`, `PlotMultiple`, `PlotViolins`, `PlotProportions`, `PlotSpatial` |
| export | `GetReductions` |

`PlotDensity()` and `PlotImageSpatial()` are the two exported functions the
tutorial does not demonstrate, because neither currently runs. Both have
one-line fixes in [KNOWN_ISSUES.md](KNOWN_ISSUES.md).

## Figures

| | |
|---|---|
| ![](figures/fig02_umap_condition.png) | ![](figures/fig04_umap_clusters.png) |
| UMAP by experimental condition | the four GMM morphotypes |
| ![](figures/fig08_enrichment_heatmap.png) | ![](figures/fig11_spatial_clusters.png) |
| features enriched per morphotype | morphotypes mapped back into the tissue |
