#' MicroFaceR: Single-Cell Morphology Analysis for Microglia
#'
#' @description Toolkit for analysing single-cell morphology data exported from
#' CellProfiler: ingestion, dimensionality reduction (PCA, UMAP, t-SNE),
#' clustering (GMM, K-means), morphological feature enrichment and plotting.
#'
#' @section Per-cell slot alignment:
#' A MicroFaceR object stores its cells across several parallel structures
#' (\code{object$metadata}, \code{object$data}, \code{object$assay}, the
#' embeddings under \code{reductions} and the cluster assignments under
#' \code{clusters}). Row \emph{i} of each must describe the same cell. Functions
#' that rewrite any of those slots join and subset by index and assert the
#' invariant before returning; see \code{\link{ValidateMicroFaceObject}}.
#'
#' @keywords internal
"_PACKAGE"

#' @import stats
#' @import utils
NULL
