# Known issues

Every item below was reproduced while writing the tutorial, on R 4.3.3 with
mclust 6.0.1, using the simulated dataset in `data/`. Each is listed with the
exact call that triggers it, the file and line, and the smallest change that
fixes it. Nothing here has been applied to the package: these are findings, not
edits.

Items 1 to 8 are defects. Item 9 is a design decision that is not a crash but
changes results, and is the one most likely to affect a published conclusion.

---

## 1. The package declares no imports, so dependencies must be attached

**Trigger:** `library(MicroFaceR); ClusterCells(obj, method = "gmm")` in a fresh
session, without `QuickLoad()`.

**Symptom:** `could not find function "mclustBIC"`, or, if a later guard catches
it, `replacement has 0 rows, data has 1187`.

**Cause:** `NAMESPACE` contains 24 `export()` lines and zero `import()` or
`importFrom()` lines. Most of the code uses `pkg::fun()` and is fine, but
`mclust::Mclust()` is special: from mclust 6 onward it resolves `mclustBIC`
from the search path, so it fails unless `mclust` is attached, namespace
qualification notwithstanding.

**Fix:** add a roxygen `@importFrom mclust Mclust mclustBIC` to any function
file and re-run `devtools::document()`, so `NAMESPACE` gains
`importFrom(mclust, Mclust)` and `importFrom(mclust, mclustBIC)`.

**Meanwhile:** always call `QuickLoad()` after `library(MicroFaceR)`, which is
what the tutorial does.

---

## 2. Nine undeclared dependencies

`DESCRIPTION` does not list these, but the code calls them:

| package | used by |
|---|---|
| `matrixStats` | `R/FilterOutliers.R` |
| `MASS` | `R/FilterOutliers.R` |
| `pheatmap` | `R/DimReduction.R` |
| `ggsignif` | `R/PlotViolins.R` |
| `readxl` | `R/AddMetaData.R` |
| `scales` | `R/PlotProportions.R` |
| `png`, `jpeg`, `tiff` | `R/PlotImageSpatial.R` |

**Symptom:** a user with a clean library hits `there is no package called 'x'`
partway through an analysis rather than at install time.

**Fix:** move all nine into `Suggests:` in `DESCRIPTION` (they are all behind
`requireNamespace()` guards or in optional code paths, so `Suggests` is correct
and `Imports` would be too strong).

---

## 3. `FindOptimalClusters()` crashes whenever the BIC criterion runs

**Trigger:** `FindOptimalClusters(obj, cluster_method = "both")` or
`cluster_method = "gmm"`.

**Symptom:** `'list' object cannot be coerced to type 'double'`.

**Cause:** `R/FindOptimalClusters.R:278`. `mclust::Mclust()` returns `NULL`
when a model cannot be fitted; it does not raise an error. The `tryCatch()`
around it therefore never fires, `gmm_fit$bic` is `NULL`, `sapply()` cannot
simplify a mix of numerics and `NULL`s and returns a list, and `which.max()`
on that list fails at line 301.

**Fix:** make the failure path explicit.

```r
bic_values <- vapply(k_range, function(k) {
  gmm_fit <- tryCatch(
    mclust::Mclust(data_reduced, G = k, modelNames = "VVV", verbose = FALSE),
    error = function(e) NULL)
  if (is.null(gmm_fit) || is.null(gmm_fit$bic)) NA_real_ else as.numeric(gmm_fit$bic)
}, numeric(1))
```

---

## 4. `ClusterCells(method = "gmm")` fails opaquely when the model does not fit

**Trigger:** the documented defaults, `ClusterCells(obj, method = "gmm",
n_clusters = 4)`, on a dataset with more than about 5 informative components.

**Symptom:** `replacement has 0 rows, data has 1187`.

**Cause:** `R/ClusterCells.R:150` and `:207` call `mclust::Mclust()`; line 214
then does `cluster_labels <- gmm_result$classification` with no check that the
fit succeeded. When `Mclust()` returns `NULL`, `cluster_labels` is `NULL`, the
filtering block computes `n_removed = 0`, and the function reaches
`metadata$gmm_cluster <- as.factor(NULL)` against a 1187-row data frame.

**Fix:** guard immediately after each `Mclust()` call.

```r
if (is.null(gmm_result)) {
  stop(sprintf(paste("GMM failed to fit G = %d with model '%s' in %d dimensions.",
                     "Reduce n_pcs or use a simpler model such as 'EEE' or 'VVI'."),
               n_clusters, gmm_modelType, ncol(clustering_data)))
}
```

---

## 5. `PlotDensity()` is unusable

**Trigger:** any call, for example `PlotDensity(obj, space = "umap")`.

**Symptom:** `Continuous value supplied to a discrete scale`.

**Cause:** `R/PlotDensity.R:172` maps `fill = after_stat(nlevel)`, which is
continuous on `[0, 1]`, while lines 175 and 184 apply
`ggplot2::scale_fill_viridis_d()`, the discrete scale.

**Fix:** change `scale_fill_viridis_d` to `scale_fill_viridis_c` at both lines
175 and 184.

---

## 6. `PlotImageSpatial()` is broken for any dataset with more than one image

**Trigger:** `PlotImageSpatial(obj, image_number = 4)` on an object built from
more than one image, which is every real experiment.

**Symptom:** `the condition has length > 1`, raised at
`R/PlotImageSpatial.R:41`.

**Cause:** partial matching with `$`. When the import detects several images it
stores `unique_paths`, `full_paths_per_cell` and `default_path`, with no
`full_path` element. The test at line 24,
`!is.null(microface_obj$images$full_path)`, partially matches
`full_paths_per_cell`, so line 25 assigns the whole per-cell vector (one entry
per cell) to `image_path`. `file.exists()` then returns a vector and `if ()`
errors. The `image_number` argument is never reached.

**Fix:** use exact matching at lines 24 and 25.

```r
if (!is.null(microface_obj$images[["full_path"]])) {
  image_path <- microface_obj$images[["full_path"]]
}
```

**Second defect in the same function:** even with the path fixed, `plot_data`
comes from `GetReductions()` and is never filtered to the selected image, so
every cell from every image is drawn over one background. The function needs a
subset on the image identifier before plotting.

---

## 7. `PlotReductions(label = TRUE)` fails whenever colour is mapped

**Trigger:** `PlotReductions(obj, reduction = "umap", color_by = "gmm_cluster",
label = TRUE)`.

**Symptom:** `Column 'gmm_cluster' not found in '.data'`, from
`ggrepel::geom_label_repel()`.

**Cause:** `R/PlotReductions.R:517`. The centroid data frame built above has
columns `group`, `<x_component>` and `<y_component>`. It does not carry the
`color_by` column, but the layer inherits the plot's global colour aesthetic,
which refers to it.

**Fix:** add `inherit.aes = FALSE` to the `geom_label_repel()` call.

---

## 8. The cluster diagnostic plot assumes four panels

**Trigger:** `FindOptimalClusters(..., cluster_method = "kmeans", plot = TRUE)`.

**Symptom:** `subscript out of bounds`.

**Cause:** `R/FindOptimalClusters.R:438` returns
`(plots[[1]] + plots[[2]]) / (plots[[3]] + plots[[4]])`. The fourth panel is
the GMM BIC plot, which only exists when `cluster_method` includes `"gmm"`.
With `"kmeans"` there are three panels. Combined with issue 3, there is no
value of `cluster_method` for which this function returns a diagnostic plot.

**Fix:** assemble with `patchwork::wrap_plots(plots, ncol = 2)` instead of
indexing fixed positions.

---

## 9. `ClusterCells(use = "pca")` whitens the embedding and runs PCA twice

Not a crash. This is the item most likely to change a result you would publish.

**What happens:** `.extract_clustering_data()` takes the PCA embeddings and
applies `scale(data, center = TRUE, scale = TRUE)`, giving every component unit
variance. `ClusterCells()` then runs `prcomp(raw_data, scale. = TRUE)` on that
whitened matrix and clusters its components.

**Why it matters:** rescaling removes the variance ordering that makes PCA
useful as a denoising step. In the tutorial dataset PC1 carries 47.2% of the
variance and PC20 carries about 0.1%; after whitening they contribute equally,
so each additional component adds a full unit of noise variance to the
clustering input. The `var_threshold = 0.85` reported by the function refers to
the whitened matrix, not to the morphology, so "17 PCs explaining 85% of
variance" is not the quantity it appears to be. The second `prcomp()` is also
redundant: PCA of a whitened PCA embedding is a rotation of it.

**Observed consequences** on data containing an unambiguous, visually separated
amoeboid population:

| configuration | result |
|---|---|
| `n_pcs = NULL` (default, 17 whitened dims), `VVV` | `Mclust` returns `NULL`, see issue 4 |
| `n_pcs = 10`, `n_clusters = NULL`, BIC over `g_range` | selects **k = 1** |
| `n_pcs = 10`, `n_clusters = 4`, `VVV` | fails to fit |
| `n_pcs = 5`, `n_clusters = 4`, `VVV` | recovers the amoeboid cluster at 118/118 |

**Fix:** drop the `scale()` in `.extract_clustering_data()` for `use = "pca"`
(the embedding is already centred and on a meaningful scale) and cluster the
retained components directly instead of running `prcomp()` a second time.
Keep the scaling for `use = "features"`, where it is correct and necessary.

**Meanwhile:** always pass `n_pcs` explicitly, keep it small, and check that
the clustering reproduces structure you can see in the embedding.

---

## 10. Smaller things

- **`Width_*` metadata is multiplied by the scale bar.**
  `R/ProcessCPDataMergeCol.R:359` includes `"Width"` in `length_patterns`, so
  an image-dimension column such as `Width_OG_Iba` is converted to µm while the
  matching `Height_OG_Iba` is left in pixels. The image dimensions used by the
  plotting functions are read before scaling and are unaffected, so this is
  cosmetic, but the two metadata columns are now in different units.

- **Spectral clustering is documented but not implemented.** `DESCRIPTION`,
  `README.md` and the `ClusterCells` roxygen all mention spectral clustering;
  `R/ClusterCells.R:60` accepts only `"gmm"` and `"kmeans"`. `kernlab`, `RANN`
  and `irlba` are listed in `Suggests` for a method that does not exist.

- **Return names do not match parameter names.** `FindOptimalClusters()`
  returns `recommended_k`, `metrics` and `plot`. `optimal_k` and
  `diagnostic_plot` appear nowhere in the returned object.

- **`filter_low_confidence = TRUE` deletes cells.** The default removes cells
  whose GMM assignment uncertainty exceeds 0.3 from the object entirely, not
  just from the cluster labels. Cell counts change silently between an object
  before and after clustering, which breaks any comparison that assumes a
  constant denominator.
