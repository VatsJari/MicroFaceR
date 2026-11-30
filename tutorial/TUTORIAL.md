# MicroFaceR tutorial: from a CellProfiler export to morphotypes in tissue

This walkthrough runs the whole package on a small simulated dataset and
explains what each step does to the data and why it matters biologically. Every
command and every number below was produced by
[`run_tutorial.R`](run_tutorial.R) on R 4.3.3; nothing here is illustrative
pseudo-code.

The example is a day-3 post-MCAo experiment: 6 Iba1-stained cortical fields,
3 sham and 3 MCAo, 200 segmented microglia each. The data are simulated, and
the generative model is in [`scripts/00_make_example_data.R`](scripts/00_make_example_data.R).
Using simulated data here is deliberate: because the morphological state each
cell was drawn from is known, the tutorial can end by asking honestly how much
of that structure the unsupervised pipeline actually recovered. See
[`data/README.md`](data/README.md) for the full column dictionary.

Before you start, read [`KNOWN_ISSUES.md`](KNOWN_ISSUES.md). Four functions in
the current version fail on any multi-image dataset, and two of the defaults
will silently give you a degenerate answer rather than an error.

---

## 0. Attaching the package

```r
library(MicroFaceR)
QuickLoad(include_optional = TRUE)
```

`QuickLoad()` is not a convenience here, it is required. `NAMESPACE` declares
no imports, so the package relies on its dependencies being attached to the
search path rather than resolved through a namespace. In particular GMM
clustering calls into `mclust`, which from version 6 onward needs to be
attached for `Mclust()` to resolve its own internals. Skip `QuickLoad()` and
`ClusterCells()` dies with `replacement has 0 rows, data has 1187`, which tells
you nothing about the real cause.

---

## 1. Importing the CellProfiler export

```r
micro <- ProcessCellprofilerData(
  soma_file = "data/example_Soma_Iba.txt",
  cell_file = "data/example_Cell_Iba.txt",
  scale_bar = 0.454
)
```

The importer merges the per-soma and per-cell tables on
`ImageNumber`, `ObjectNumber` and `FileName_OG_Iba`, suffixes every column with
`_soma` or `_cell`, strips the CellProfiler module prefixes (`AreaShape_`,
`Intensity_`, `Location_`, `Neighbors_`, `Texture_`), and renames the four
`ObjectSkeleton_*` columns to `Endpoints`, `Non_Trunk_Branch`, `Trunk_Branch`
and `Skeleton_Length`. The result is 1200 cells and 34 features.

`scale_bar = 0.454` multiplies length measurements by 0.454 and area
measurements by 0.454², converting the pixel units of a CellProfiler export to
µm and µm². Centroid columns are deliberately left in pixels, because they
still have to index the image raster for the spatial plots. Pass `scale_bar`
at import or not at all: there is no later step that rescales, so a mixed
analysis where some objects were scaled and others were not is silent and
unrecoverable.

Five features are derived at import, and two of them carry most of the
morphological signal:

| derived feature | definition | what it measures |
|---|---|---|
| `RI` | `Perimeter_cell / (2·√(π·Area_cell))` | ramification index: 1 for a perfect disc, rising as the arbor becomes more convoluted. It is the reciprocal square root of circularity, so it is a perimeter-to-area complexity measure, not a branch count |
| `area_ratio` | `Area_cell / Area_soma` | arbor territory per unit soma, the classic readout of process retraction |
| `Cyto_Area` | `Area_cell − Area_soma` | absolute cytoplasmic territory outside the soma |
| `Length_Width_Ratio_cell` | `MaxFeret / MinFeret` | arbor elongation |
| `Aspect_Ratio_cell` | `MajorAxis / MinorAxis` | elongation of the fitted ellipse |

A note on where things land. The importer routes any column whose name
contains `Number` into metadata rather than into the feature matrix. That is
usually right for `ImageNumber` and `ObjectNumber`, but it also captures
`NumberOfNeighbors_Adjacent_cell`, so local cell density is available for
grouping and plotting but is not used by PCA or clustering. If you want density
as a morphological covariate, rename it before import.

Use `GetAvailableColumns()` to see what you have and where it sits:

```r
GetAvailableColumns(micro, pattern = "Skeleton")
```

---

## 2. Attaching the sample sheet

```r
sheet <- read.csv("data/example_sample_sheet.csv")
micro <- AddMetaData(micro, sheet, by = "ImageNumber_cell")
```

The join key is `ImageNumber_cell`, not `ImageNumber`: the suffix was added
during the merge. After this, `Condition`, `Animal`, `Hemisphere` and
`DaysPostSurgery` are available to every plotting and grouping function.

---

## 3. Quality control, in the order that matters

```r
qc    <- CheckPCAQuality(micro, plot = FALSE)      # 12 NA values, 0.029%
micro <- CleanAssayMatrix(micro, remove_na = TRUE) # 1200 -> 1188 cells
micro <- FilterOutliers(micro, method = "mad", mad_threshold = 5)
```

![Outlier QC](figures/fig05_outlier_qc.png)

`CleanAssayMatrix()` removes 12 cells carrying `NaN`. In a real export these are
usually objects clipped at the edge of the field, where CellProfiler cannot
compute a closed-form shape descriptor. Dropping them is right, but it is a
non-random deletion: edge objects are biased toward large arbors, so check that
the loss is small before accepting it.

**Order is not optional.** `FilterOutliers()` clears any existing PCA, UMAP and
clustering result, by design, because removing cells invalidates an embedding
computed on them. Run it after `ApplyPCA()` and your embedding is silently
discarded. QC first, then embed.

At `mad_threshold = 5` only one cell is flagged. That threshold is lenient for
morphology data, where genuine segmentation failures (two touching microglia
merged into one object) produce arbors several times the normal size. Lowering
it to 3 or 3.5 is worth testing: in this dataset the handful of surviving
artefacts is exactly what later forms the spurious 15-cell cluster 3, so
outlier policy and cluster count are not independent decisions.

---

## 4. PCA, and what it says about the feature space

```r
micro <- ApplyPCA(micro, n_pcs = 20)
```

PC1 explains 47.2% of the variance, PC2 9.7%, PC3 8.3%, PC4 6.0%, PC5 4.6%, and
8 components are needed to reach 85%.

![PCA coloured by features](figures/fig01_pca_features.png)

A single dominant component carrying nearly half the variance is the expected
signature of microglial morphometry: arbor area, perimeter, skeleton length,
endpoint number and the derived ratios are all driven by one underlying degree
of freedom, the extent of the process arbor. PC1 is therefore best read as a
ramification axis rather than as an abstract component, which is why colouring
the PCA by `Skeleton_Length` or `RI` produces a clean gradient along it. The
practical consequence is that these features are strongly collinear, and any
statistics treating them as independent tests will be anticonservative.

---

## 5. UMAP and t-SNE

```r
micro <- ApplyUMAP(micro, reduction = "pca", n_neighbors = 30, min_dist = 0.3, seed = 42)
micro <- ApplyTSNE(micro, reduction = "pca", perplexity = 30, seed = 42)
```

![UMAP by condition](figures/fig02_umap_condition.png)

![UMAP by morphology](figures/fig03_umap_morphology.png)

Both embeddings are computed on the PCA, not the raw features, which is the
right default: it denoises and makes the neighbourhood graph tractable. Always
set `seed`. Both methods are stochastic, and an unseeded UMAP will not
reproduce between sessions, which matters when the figure goes into a paper.

Read the four panels together. The isolated island is low on `Skeleton_Length`
and `Endpoints` and high on `Area_soma`, which is process retraction with soma
enlargement, the amoeboid or phagocytic phenotype. The large continuum is the
opposite. What the embedding shows is one clearly detached state and an
otherwise continuous gradient, and that is the honest shape of the data, not a
failure of the method.

---

## 6. How many morphotypes?

```r
opt <- FindOptimalClusters(micro, use = "pca", n_pcs = 10, k_range = 2:8,
                           methods = "all", cluster_method = "kmeans",
                           n_boot = 25, plot = FALSE)
```

![Cluster number diagnostics](figures/fig06_optimal_k.png)

| criterion | suggests |
|---|---|
| elbow | k = 4 |
| silhouette | k = 5 |
| gap statistic | k = 1 |

The three criteria disagree, and the disagreement is informative rather than a
problem to be averaged away. Mean silhouette peaks at roughly 0.11, which is
very low: the clusters overlap heavily in feature space. The gap statistic,
which tests against a null of no clustering at all, prefers a single cluster.

Interpreted biologically, this is what a genuine phenotypic continuum looks
like. Microglial activation is not a set of discrete cell types but a graded
set of states, so any k you choose is a discretisation imposed for tractability,
not a natural kind discovered in the data. Report it that way, and treat the
cluster count as an analysis parameter to which your conclusions should be
robust, not as a result.

Two caveats on this call. `cluster_method = "both"` crashes, so the BIC
criterion is unavailable, and `plot = TRUE` crashes for `"kmeans"`
(KNOWN_ISSUES #3 and #8); the panels above are assembled from `opt$metrics`
directly. Note also that `FindOptimalClusters()` returns `recommended_k`,
`metrics` and `plot`, not the `optimal_k` and `diagnostic_plot` you might
expect from the parameter names.

---

## 7. Clustering into morphotypes

```r
micro <- ClusterCells(micro, method = "gmm", use = "pca",
                      n_pcs = 5, n_clusters = 4,
                      filter_low_confidence = FALSE, seed = 42)
```

`n_pcs = 5` is a deliberate choice and the most important line in this
tutorial. `ClusterCells(use = "pca")` does not cluster your PCA embedding. It
rescales the embedding to unit variance per component and then runs `prcomp()`
on it a second time. Rescaling destroys the variance ordering, so after it PC1
(47% of the variance) and PC20 (0.1%, essentially segmentation noise) carry
equal weight, and the "85% of variance" that the function reports refers to
this whitened space, not to your morphology.

The consequences are concrete. At the default of all 20 components the function
selects 17 whitened dimensions and fits a `VVV` model, which needs 153
covariance parameters per component; `mclust` returns `NULL`, the return value
is never checked, and you get `replacement has 0 rows, data has 1187`. At 10
components with automatic selection, BIC chooses **k = 1** on data with an
obvious amoeboid island, because the structure has been whitened away. Only at
around 5 components does the method recover the biology. Treat `n_pcs` here as
a parameter you must set and justify, never as a default to accept.

`filter_low_confidence = FALSE` keeps all cells. With the default `TRUE` and
`uncertainty_threshold = 0.3`, cells are deleted from the object entirely, not
merely flagged, so the cell count changes underneath every downstream
comparison. For a continuum, where high assignment uncertainty at the cluster
boundaries is the expected and biologically meaningful case, discarding those
cells removes exactly the transitional states most worth studying.

![UMAP by cluster](figures/fig04_umap_clusters.png)

![Cluster composition](figures/fig07_cluster_composition.png)

Cluster sizes are 530, 524, 15 and 118. The composition plot shows clusters 1
and 2 dominating sham tissue and cluster 4 confined almost entirely to MCAo.

---

## 8. What actually defines each cluster

```r
enr <- MorphoEnrichment(micro, group_by = "gmm_cluster",
                        test_method = "kruskal.test", p_adjust_method = "fdr")
GetTopEnrichedFeatures(enr, n = 6, by = "both")
```

![Enrichment heatmap](figures/fig08_enrichment_heatmap.png)

32 of 34 features are significant after FDR correction. At n = 1187 cells this
is close to meaningless as evidence: with this sample size a Kruskal-Wallis
test will reject for almost any feature with a trivial difference in
distribution. Read the effect sizes in the enrichment matrix and ignore the
p-values, which is why `GetTopEnrichedFeatures()` ranks on enrichment score
rather than significance. The deeper issue is that the test treats each feature
as independent when PC1 showed they are not, and it tests cluster labels that
were themselves derived from these same features, so the procedure is circular
by construction. It is a description of what separates the clusters, not
evidence that the clusters are real.

With that caveat, the signatures are coherent:

- **Cluster 4**: `FormFactor_cell` up, `Solidity_cell` up, `Area_soma` up,
  `Endpoints` down, `MajorAxisLength_cell` down. A compact, convex, round
  profile with an enlarged soma and no branch ends. This is the amoeboid and
  phagocytic morphology associated with process retraction after injury.
- **Cluster 2**: the opposite pole, large arbor with high `MinorAxisLength_cell`
  and `MinFeretDiameter_cell`, the ramified surveillant phenotype.
- **Cluster 1**: intermediate, with `Perimeter_soma` and `Compactness_soma` up,
  a thickened soma with a still-substantial but simplified arbor. Hypertrophic
  or bushy.
- **Cluster 3**: only 15 cells, extreme on `Skeleton_Length`, `Cyto_Area` and
  `area_ratio` simultaneously. This is not a phenotype, it is the segmentation
  artefact cluster that the lenient MAD threshold in step 3 left behind.

![Skeleton length by cluster](figures/fig09_violin_skeleton.png)

![RI by condition](figures/fig10_violin_condition.png)

`PlotViolins()` with `add_sig = "kruskal"` adds an omnibus test across groups;
`add_sig = "pairwise"` with `sig_p_adjust = "fdr"` gives corrected pairwise
comparisons. Both treat cells as independent units. They are not: cells are
nested within images within animals, and the real replicate is the animal
(n = 3 per group here). For a publication figure, aggregate to animal means or
fit a mixed model with animal as a random effect. Cell-level p-values across
1187 cells from 6 animals will be dramatically overstated.

---

## 9. Putting the morphotypes back in the tissue

```r
PlotSpatial(micro, color_by = "gmm_cluster", facet_by = "Animal",
            facet_ncol = 3, aspect_ratio = 1)
```

![Spatial clusters](figures/fig11_spatial_clusters.png)

![Spatial skeleton length](figures/fig12_spatial_skeleton.png)

This is the step that converts a clustering into a biological claim. In the
three sham fields the morphotypes are spatially unstructured, as they should be
in uninjured cortex. In each MCAo field the amoeboid cluster forms a single
tight focus, surrounded by a shell of the hypertrophic cluster, with the
ramified cluster occupying the periphery. Morphological state tracks distance
from the lesion rather than being distributed at random across the field.

That spatial coherence is the strongest evidence in the analysis that the
clusters mean something, and note why: it is evidence that did not come from
the feature matrix. Unlike the enrichment test, the spatial arrangement was
never seen by the clustering, so recovering an organised gradient is a genuine
out-of-sample check rather than a restatement of the input.

The coordinates used are `Center_X_soma.1` and `Center_Y_soma.1`. The `.1`
suffix is not a typo. CellProfiler exports both `AreaShape_Center_X` and
`Location_Center_X`; after prefix stripping both become `Center_X_soma`, R makes
the second unique as `Center_X_soma.1`, and the importer keeps that one and
drops all other coordinate columns. If your pipeline exports only one of the
two, your coordinate column will be `Center_X_soma` and you must pass
`coordinate_cols` explicitly at import.

`PlotDensity()` and `PlotImageSpatial()` would belong here, the first for
continuous density contours over the lesion gradient and the second for
overlaying cells on the original Iba1 image. Both are currently broken
(KNOWN_ISSUES #5 and #6).

---

## 10. Export

```r
tab <- GetReductions(micro, reduction = "umap", include_metadata = TRUE,
                     include_features = TRUE,
                     features = c("Area_cell", "Skeleton_Length", "RI"))
write.csv(tab, "umap_with_morphology.csv", row.names = FALSE)
saveRDS(micro, "microglia_analysis.rds")
```

1187 cells by 30 columns, one tidy row per cell with coordinates, metadata and
selected features, ready for `ggplot2`, a mixed model, or a figure panel built
outside the package.

---

## 11. Did it recover the truth?

Because the data are simulated, every cell carries the morphological state it
was drawn from, in `data/example_ground_truth.csv`. No step of the pipeline saw
those labels.

```
       planted
cluster amoeboid hypertrophic ramified
      1        5          308      217
      2        0            0      524
      3        0            3       12
      4      118            0        0
```

Three things to take from this, and the third is the point of the whole
tutorial.

The amoeboid state is recovered perfectly: all 118 amoeboid cells are in cluster
4, and cluster 4 contains nothing else. Process retraction with soma enlargement
is a large, coherent displacement in morphospace, and any reasonable method
will find it.

The ramified state is recovered cleanly at one pole: cluster 2 is 524 cells,
all of them ramified.

The hypertrophic state is not recovered as a separate entity. Cluster 1 mixes
308 hypertrophic with 217 ramified cells. This is the correct and expected
result, not a failure. Hypertrophy is defined here as an intermediate along the
same ramification axis, and intermediates on a continuum do not form a separable
cluster however good the algorithm is. If you report a hypertrophic population
from clustering alone, this cross-tabulation is what that claim actually rests
on.

So the usable conclusion is that clustering morphology recovers the endpoints of
the activation continuum reliably and the middle of it poorly. Anchor
intermediate states on something external, spatial position, a marker, a time
point, rather than on cluster identity alone.

---

## Reproducing this

```r
setwd("tutorial")
source("run_tutorial.R")      # rewrites every figure in figures/
```

Rebuild the dataset itself with `source("scripts/00_make_example_data.R")` from
the repository root. It is seeded, so it reproduces byte for byte.
