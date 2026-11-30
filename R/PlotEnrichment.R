#' Plot Enrichment Heatmap
#'
#' @param enrichment_results A result object from MorphoEnrichment().
#' @param top_n_heatmap Optional integer. Number of top features to display.
#'   If provided, re-generates the heatmap using the stored enrichment matrix.
#' @param top_per_group Logical. If TRUE (default), selects top N per group by absolute enrichment.
#'   If FALSE, selects top N globally by p-value.
#' @param ... Additional arguments (unused).
#' @return ggplot2 object (invisibly).
#' @export
PlotEnrichment <- function(enrichment_results, top_n_heatmap = NULL, top_per_group = TRUE, ...) {

  # Robust input check: either is a list with required slots
  if (!is.list(enrichment_results) || is.null(enrichment_results$enrichment_matrix)) {
    stop("Input must be a result from MorphoEnrichment().")
  }

  # If top_n_heatmap is provided, re-generate the heatmap
  if (!is.null(top_n_heatmap) && is.numeric(top_n_heatmap) && top_n_heatmap > 0) {

    matrix_full <- enrichment_results$enrichment_matrix

    if (top_per_group) {
      selected <- c()
      for (grp in rownames(matrix_full)) {
        grp_vals <- matrix_full[grp, ]
        top_grp <- names(sort(abs(grp_vals), decreasing = TRUE))[1:min(top_n_heatmap, length(grp_vals))]
        selected <- union(selected, top_grp)
      }
      if (length(selected) == 0) {
        warning("No features selected. Using full matrix.")
        heatmat <- matrix_full
      } else {
        heatmat <- matrix_full[, selected, drop = FALSE]
        message("Showing top ", top_n_heatmap, " features per group (", ncol(heatmat), " unique)")
      }
    } else {
      # Global significance
      if (is.null(enrichment_results$statistics) || nrow(enrichment_results$statistics) == 0) {
        warning("Statistics not available. Falling back to per-group selection.")
        return(PlotEnrichment(enrichment_results, top_n_heatmap, top_per_group = TRUE, ...))
      }
      stat_df <- enrichment_results$statistics
      top_feats <- stat_df[order(stat_df$p_adjusted), "Feature"]
      top_feats <- head(top_feats, top_n_heatmap)
      top_feats <- intersect(top_feats, colnames(matrix_full))
      if (length(top_feats) == 0) {
        warning("No features matched. Falling back to per-group selection.")
        return(PlotEnrichment(enrichment_results, top_n_heatmap, top_per_group = TRUE, ...))
      }
      heatmat <- matrix_full[, top_feats, drop = FALSE]
      message("Showing top ", ncol(heatmat), " features by significance")
    }

    # Build heatmap from heatmat
    heatmap_df <- as.data.frame(as.table(heatmat))
    colnames(heatmap_df) <- c("Group", "Feature", "Enrichment")
    max_abs <- max(abs(heatmap_df$Enrichment), na.rm = TRUE)
    if (max_abs == 0 || is.na(max_abs)) max_abs <- 1

    p <- ggplot2::ggplot(heatmap_df,
                         ggplot2::aes(x = .data$Feature,
                                      y = .data$Group,
                                      fill = .data$Enrichment)) +
      ggplot2::geom_tile() +
      ggplot2::scale_fill_gradient2(
        low = "blue",
        mid = "white",
        high = "red",
        midpoint = 0,
        limit = c(-max_abs, max_abs),
        name = "Enrichment\n(Z-score)"
      ) +
      ggplot2::theme_minimal() +
      ggplot2::theme(
        axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, size = 8),
        axis.text.y = ggplot2::element_text(size = 10),
        axis.title = ggplot2::element_blank(),
        plot.title = ggplot2::element_text(hjust = 0.5, size = 14, face = "bold"),
        legend.position = "right"
      ) +
      ggplot2::labs(
        title = ifelse(!is.null(enrichment_results$parameters$group_by),
                       paste("Morphological Feature Enrichment\nGrouped by:",
                             enrichment_results$parameters$group_by),
                       "Morphological Feature Enrichment")
      )

    # Clustering
    if (nrow(heatmat) > 1 && ncol(heatmat) > 1) {
      tryCatch({
        row_order <- hclust(dist(heatmat))$order
        col_order <- hclust(dist(t(heatmat)))$order
        p <- p +
          ggplot2::scale_x_discrete(limits = colnames(heatmat)[col_order]) +
          ggplot2::scale_y_discrete(limits = rownames(heatmat)[row_order])
      }, error = function(e) {})
    }

    print(p)
    return(invisible(p))
  }

  # Otherwise, use stored heatmap
  if (is.null(enrichment_results$heatmap_plot)) {
    stop("No heatmap plot stored. Run MorphoEnrichment with show_heatmap=TRUE or provide top_n_heatmap.")
  }
  print(enrichment_results$heatmap_plot, ...)
  return(invisible(enrichment_results$heatmap_plot))
}
