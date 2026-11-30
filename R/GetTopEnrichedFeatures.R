#' Get Top Enriched Features
#'
#' @description Extract the most enriched morphological features for each group
#' from enrichment results. Useful for identifying which features define each cluster
#' or condition.
#'
#' @param enrichment_results A result object from \code{\link{MorphoEnrichment}}.
#' @param n Integer. Number of top features to return per group. Default: 10.
#' @param by Character. Direction of enrichment to consider:
#'   \itemize{
#'     \item{\code{"both"}: Returns features with the highest absolute enrichment (both up and down).}
#'     \item{\code{"positive"}: Returns only features with positive enrichment (up-regulated).}
#'     \item{\code{"negative"}: Returns only features with negative enrichment (down-regulated).}
#'   }
#'   Default: \code{"both"}.
#'
#' @return A data frame with columns:
#'   \itemize{
#'     \item{\code{Group}: Group/cluster name.}
#'     \item{\code{Feature}: Morphological feature name.}
#'     \item{\code{Enrichment}: Enrichment score (z-score).}
#'     \item{\code{Direction}: "Up" or "Down".}
#'   }
#'   Returns \code{NULL} if no features match the criteria.
#' @export
#'
#' @examples
#' \dontrun{
#' enrichment <- MorphoEnrichment(microglia, group_by = "gmm_cluster")
#'
#' # Top 5 features per cluster (both directions)
#' top5 <- GetTopEnrichedFeatures(enrichment, n = 5)
#'
#' # Only positively enriched features
#' top_up <- GetTopEnrichedFeatures(enrichment, n = 5, by = "positive")
#'
#' # Only negatively enriched features
#' top_down <- GetTopEnrichedFeatures(enrichment, n = 5, by = "negative")
#' }
GetTopEnrichedFeatures <- function(enrichment_results, n = 10, by = "both") {

  if (is.null(enrichment_results$enrichment_matrix)) {
    stop("No enrichment matrix found in the results. Run MorphoEnrichment() first.")
  }

  mat <- enrichment_results$enrichment_matrix
  top_list <- list()

  for (grp in rownames(mat)) {
    vals <- mat[grp, ]

    if (by == "positive") {
      # Only positive enrichment
      vals <- vals[vals > 0]
      sorted <- sort(vals, decreasing = TRUE)
    } else if (by == "negative") {
      # Only negative enrichment
      vals <- vals[vals < 0]
      sorted <- sort(vals, decreasing = FALSE)  # most negative first
    } else {
      # Both directions, by absolute value
      sorted <- vals[order(abs(vals), decreasing = TRUE)]
    }

    # Take top n (or fewer if not enough)
    top <- head(sorted, min(n, length(sorted)))

    if (length(top) > 0) {
      top_list[[grp]] <- data.frame(
        Group = grp,
        Feature = names(top),
        Enrichment = as.numeric(top),
        Direction = ifelse(top > 0, "Up", "Down"),
        stringsAsFactors = FALSE
      )
    }
  }

  if (length(top_list) > 0) {
    result <- do.call(rbind, top_list)
    rownames(result) <- NULL
    return(result)
  } else {
    return(NULL)
  }
}
