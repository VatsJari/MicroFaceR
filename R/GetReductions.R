#' Get Reduced Dimensions for Plotting
#'
#' @description Extract reduced dimension embeddings (PCA, UMAP, t-SNE) combined
#' with metadata AND feature data for easy plotting and analysis.
#'
#' @param microface_obj A MicroFaceV2 object
#' @param reduction Which reduction to extract. Options: "pca", "umap", "tsne".
#'   Default: "umap"
#' @param components Which components to include. Can be:
#'   \itemize{
#'     \item{Numeric vector: e.g., 1:5 for first 5 components}
#'     \item{"all": All components (default)}
#'     \item{"2d": First 2 components for 2D plotting}
#'     \item{"3d": First 3 components for 3D plotting}
#'   }
#' @param include_metadata Logical. Include metadata columns? Default: TRUE
#' @param include_features Logical. Include feature data columns? Default: FALSE
#' @param features Character vector of specific features to include. If NULL,
#'   all features are included when \code{include_features = TRUE}. Default: NULL
#'
#' @return Data frame with reduced dimensions and optional metadata/features
#' @export
#'
#' @examples
#' \dontrun{
#' # Get UMAP coordinates with metadata
#' umap_data <- GetReductions(microglia, reduction = "umap")
#'
#' # Get PCA coordinates with all features
#' pca_data <- GetReductions(microglia,
#'                          reduction = "pca",
#'                          include_features = TRUE)
#'
#' # Get t-SNE coordinates with specific features only
#' tsne_data <- GetReductions(microglia,
#'                           reduction = "tsne",
#'                           include_features = TRUE,
#'                           features = c("Area_cell", "RI", "area_ratio"))
#' }
GetReductions <- function(microface_obj,
                          reduction = "umap",
                          components = "all",
                          include_metadata = TRUE,
                          include_features = FALSE,
                          features = NULL) {

  if (!inherits(microface_obj, "MicroFaceV2")) {
    stop("Input must be a MicroFaceV2 object")
  }

  # Check if reduction exists
  if (is.null(microface_obj$reductions[[reduction]])) {
    stop(sprintf("Reduction '%s' not found. Run Apply%s() first.",
                 reduction, toupper(reduction)))
  }

  # Get embeddings
  embeddings <- microface_obj$reductions[[reduction]]$embeddings

  # Select components
  if (is.numeric(components)) {
    if (max(components) > ncol(embeddings)) {
      stop(sprintf("Requested component %d exceeds available components (%d)",
                   max(components), ncol(embeddings)))
    }
    embeddings <- embeddings[, components, drop = FALSE]
  } else if (components == "2d") {
    embeddings <- embeddings[, 1:min(2, ncol(embeddings)), drop = FALSE]
  } else if (components == "3d") {
    embeddings <- embeddings[, 1:min(3, ncol(embeddings)), drop = FALSE]
  }
  # "all" keeps all components

  # Start with embeddings
  result <- embeddings

  # Add metadata if requested
  if (include_metadata && !is.null(microface_obj$object$metadata)) {
    result <- cbind(microface_obj$object$metadata, result)
  }

  # Add features if requested
  if (include_features && !is.null(microface_obj$object$data)) {
    if (!is.null(features)) {
      # Subset specific features
      available_features <- intersect(features, colnames(microface_obj$object$data))
      if (length(available_features) == 0) {
        warning("None of the specified features found in feature data.")
      } else {
        result <- cbind(result, microface_obj$object$data[, available_features, drop = FALSE])
      }
    } else {
      # Add all features
      result <- cbind(result, microface_obj$object$data)
    }
  }

  # Add computed features if available (they're already in microface_obj$object$data)
  # but just in case they're separate, check for them too
  if (include_features && !is.null(microface_obj$object$computed_features)) {
    if (!is.null(features)) {
      available_computed <- intersect(features, colnames(microface_obj$object$computed_features))
      if (length(available_computed) > 0) {
        result <- cbind(result, microface_obj$object$computed_features[, available_computed, drop = FALSE])
      }
    } else {
      # Only add computed features if not already in result
      computed_not_in_result <- setdiff(colnames(microface_obj$object$computed_features),
                                        colnames(result))
      if (length(computed_not_in_result) > 0) {
        result <- cbind(result, microface_obj$object$computed_features[, computed_not_in_result, drop = FALSE])
      }
    }
  }

  return(result)
}
