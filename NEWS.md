# MicroFaceR 1.1.0

Correctness release. It fixes two defects that silently produced wrong results,
so **any analysis run with 1.0.0 should be re-run from the raw CellProfiler
exports rather than from saved `.RDS` / `.RData` objects**, which carry the
error baked in.

## Results-affecting fixes

### `AddMetaData(by = ...)` no longer scrambles cells

`AddMetaData()` joined with `base::merge()`, which sorts its output by the join
column. Only `object$metadata` was reassigned; `object$data`, `object$assay`,
the embeddings and the cluster assignments were left in their original order.
The result was a silent row-for-row misalignment: metadata row *i* described a
different cell from assay row *i*. The row-count check in place did not catch
it, because the number of rows never changed.

The join is now done by index (`match()`), which cannot reorder. Two guards were
added: duplicate join keys now raise an error instead of silently expanding the
object, and unmatched keys raise a warning reporting how many cells were
affected.

### `ClusterCells(use = "pca")` no longer clusters on noise

Two separate defects in the same path:

* `.extract_clustering_data()` z-scored the PCA embeddings. PCs are already
  centred, and their variances are what orders them, so scaling gave the last,
  noise-dominated PC the same weight as the first. Scaling is now applied to raw
  features only, never to PCA embeddings. The same defect was present in
  `FindOptimalClusters()`'s own copy of the extraction code and is fixed there
  too.
* `ClusterCells()` then ran a second `prcomp(scale. = TRUE)` on that scaled
  matrix. The correlation matrix of uncorrelated unit-variance columns is close
  to the identity, so all eigenvalues came out roughly equal and
  `var_threshold = 0.85` selected an arbitrary fraction of a meaningless
  rotation. The second PCA is removed; the variance decomposition is read from
  the PCA that `ApplyPCA()` already stored.

### Cluster labels stay aligned with their cells

`.extract_clustering_data()` dropped rows containing `NA`/`Inf` and returned
only the shortened matrix, so cluster labels came back shorter than the object
while every other slot kept its original length. It now returns the row mask
alongside the data, and `ClusterCells()` drops the same cells from the object.
`.subset_cells()` also subsets the cluster assignments, which it previously left
at the old length when an object carrying clusters was re-clustered or filtered.

## Statistical fixes

* `MorphoEnrichment(test_method = "wilcox.test")` ran `kruskal.test()` while
  labelling the result `"wilcox.test"`. It now runs the requested test, and
  raises an error up front if the grouping variable does not have exactly two
  levels.
* `PlotViolins(add_sig = "pairwise")` displayed unadjusted p-values.
  `p.adjust.method` was passed through `ggsignif`'s `test.args` to
  `wilcox.test()`, which has no such argument and ignored it. The pairwise tests
  are now computed directly, adjusted across the full family of comparisons, and
  passed to `ggsignif` as fixed annotations.
* `FindOptimalClusters()`'s elbow method used `which.max()` on the successive
  within-cluster-sum-of-squares drop ratio. The elbow is where that ratio is at
  its *minimum*; `which.max()` selected the point where the curve steepens most,
  which is the least elbow-like point on it. Any `k` chosen by this method under
  1.0.0 should be re-derived.

## New

* `ValidateMicroFaceObject()` reports the row count of every per-cell slot and
  flags any that disagree. It catches length mismatches; it cannot detect pure
  reordering, which is now prevented at the point of mutation instead.
* `.validate_alignment()` asserts that invariant at the exit of `AddMetaData()`,
  `ClusterCells()` and `.subset_cells()`.
* `CheckMicroFaceDependencies()` reports which dependencies are installed.
* A `testthat` suite covering metadata alignment, the join guards, the scaling
  gate and the row-mask contract.

## Packaging

* `LoadPackages()` and `QuickLoad()` no longer call `library()` or
  `install.packages()`. Package code must do neither: `library()` alters the
  caller's search path and `install.packages()` writes into the user's library
  uninvited. Both now report what is missing and print the install command for
  the user to run. `install_missing` is accepted and ignored, with a message.
* Declared the previously undeclared dependencies (`matrixStats`, `scales`,
  `grDevices`, `grid`, `stats`, `tools`, `utils` as Imports; `cluster`, `MASS`,
  `pheatmap`, `ggsignif`, `readxl`, `png`, `jpeg`, `tiff`, `testthat` as
  Suggests). `FilterOutliers()` and `PlotProportions()` previously failed on a
  clean install.
* `PlotProportions()` no longer uses `dplyr` and `%>%`, neither of which was
  declared. The grouped cumulative label position is computed with
  `stats::ave()`.
* Added a `cluster` availability guard in `FindOptimalClusters()`; silhouette
  and gap statistic are skipped with a warning rather than failing part-way.
* Removed non-ASCII characters from all R sources.
* `NAMESPACE` and `man/` regenerated with roxygen2; `DESCRIPTION` author set.
