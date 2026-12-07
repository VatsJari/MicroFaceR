#' Plot Stacked Bar Plot of Proportions
#'
#' @description Create a stacked bar plot showing the proportion of one categorical
#' variable (fill) across categories of another variable (x). Useful for visualizing
#' cluster composition across experimental conditions, time points, batches, etc.
#'
#' @param microface_obj A MicroFaceR object.
#' @param x Column name in metadata to use for the x-axis (grouping variable).
#' @param fill Column name in metadata to use for the fill (proportions within each x group).
#' @param facet_by Optional column name to facet the plot (wrap). Default: NULL.
#' @param palette Color palette for fill categories. Can be:
#'   \itemize{
#'     \item{Character vector of colors}
#'     \item{Name of an RColorBrewer palette (e.g., "Set1")}
#'     \item{Name of a viridis palette (e.g., "viridis")}
#'   }
#'   Default: NULL (uses default ggplot2 discrete palette).
#' @param x_label Label for x-axis. Default: NULL (uses column name).
#' @param fill_label Label for fill legend. Default: NULL (uses column name).
#' @param plot_title Custom plot title. Default: NULL (auto-generated).
#' @param show_percentages Logical. Add percentage labels on bars? Default: FALSE.
#' @param position Position adjustment for bars. Options: "stack", "dodge", "fill".
#'   Default: "fill" (proportions stacked to 1). If "dodge", shows counts instead.
#' @param ... Additional arguments passed to ggplot2 (e.g., `alpha`, `size`).
#'
#' @return A ggplot2 object.
#' @export
#'
#' @examples
#' \dontrun{
#' # Cluster composition across conditions
#' PlotProportions(microglia, x = "Condition", fill = "gmm_cluster")
#'
#' # Facet by time point
#' PlotProportions(microglia, x = "Condition", fill = "gmm_cluster", facet_by = "Timepoint")
#'
#' # Custom colors
#' PlotProportions(microglia, x = "Condition", fill = "gmm_cluster", palette = "Set2")
#' }
PlotProportions <- function(microface_obj,
                            x,
                            fill,
                            facet_by = NULL,
                            palette = NULL,
                            x_label = NULL,
                            fill_label = NULL,
                            plot_title = NULL,
                            show_percentages = FALSE,
                            position = "fill",
                            ...) {

  if (!inherits(microface_obj, "MicroFaceR")) {
    stop("Input must be a MicroFaceR object")
  }

  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required for plotting. Please install it: install.packages('ggplot2')")
  }

  # ---- Extract metadata ----
  meta <- microface_obj$object$metadata

  # Check that columns exist
  if (!x %in% colnames(meta)) {
    stop(sprintf("Column '%s' not found in metadata", x))
  }
  if (!fill %in% colnames(meta)) {
    stop(sprintf("Column '%s' not found in metadata", fill))
  }

  # Ensure both are factors (for proper ordering)
  meta[[x]] <- as.factor(meta[[x]])
  meta[[fill]] <- as.factor(meta[[fill]])

  # Remove rows with NA in either column
  meta <- meta[!is.na(meta[[x]]) & !is.na(meta[[fill]]), ]

  # ---- Compute proportions ----
  # Counts per x and fill
  counts <- table(meta[[x]], meta[[fill]])
  # Proportions within each x group
  props <- prop.table(counts, margin = 1)

  # Convert to data frame for ggplot
  plot_data <- as.data.frame(props)
  colnames(plot_data) <- c(x, fill, "Proportion")

  # ---- Build plot ----
  p <- ggplot2::ggplot(plot_data, ggplot2::aes(x = .data[[x]],
                                               y = .data[["Proportion"]],
                                               fill = .data[[fill]])) +
    ggplot2::geom_bar(stat = "identity", position = position, ...)

  # ---- Add percentage labels (only if requested) ----
  if (show_percentages && position == "fill") {
    # Compute label positions (cumulative sum per x group)
    plot_data <- plot_data[order(plot_data[[x]], plot_data[[fill]]), ]

    # Cumulative label position within each x group, in base R. This used
    # dplyr::group_by() piped with %>%; neither dplyr nor magrittr was declared
    # as a dependency, so the function crashed on a clean install.
    plot_data$label_pos <- stats::ave(
      plot_data$Proportion,
      plot_data[[x]],
      FUN = function(v) cumsum(v) - v / 2
    )
    plot_data$label <- ifelse(
      plot_data$Proportion > 0.05,
      paste0(round(plot_data$Proportion * 100), "%"),
      ""
    )

    p <- p + ggplot2::geom_text(
      data = plot_data,
      ggplot2::aes(y = label_pos, label = label),
      size = 3,
      color = "white"
    )
  }

  # ---- Faceting ----
  if (!is.null(facet_by)) {
    if (!facet_by %in% colnames(meta)) {
      warning(sprintf("Facet column '%s' not found in metadata. Ignoring faceting.", facet_by))
    } else {
      # We need to add the facet column to plot_data by merging
      facet_data <- unique(meta[, c(x, facet_by)])
      plot_data <- merge(plot_data, facet_data, by = x, all.x = TRUE)
      p <- p + ggplot2::facet_wrap(as.formula(paste("~", facet_by)))
    }
  }

  # ---- Color palette ----
  if (!is.null(palette)) {
    if (length(palette) == 1 && palette %in% rownames(RColorBrewer::brewer.pal.info)) {
      # RColorBrewer palette
      n_fill <- length(unique(plot_data[[fill]]))
      if (n_fill <= RColorBrewer::brewer.pal.info[palette, "maxcolors"]) {
        p <- p + ggplot2::scale_fill_brewer(palette = palette)
      } else {
        warning("Too many fill categories for the specified RColorBrewer palette.")
        p <- p + ggplot2::scale_fill_discrete()
      }
    } else if (length(palette) == 1 && palette %in% c("viridis", "magma", "plasma", "inferno", "cividis")) {
      p <- p + ggplot2::scale_fill_viridis_d(option = palette)
    } else if (is.character(palette) && length(palette) > 1) {
      p <- p + ggplot2::scale_fill_manual(values = palette)
    } else {
      p <- p + ggplot2::scale_fill_discrete()
    }
  }

  # ---- Labels and theme ----
  x_lab <- ifelse(is.null(x_label), x, x_label)
  fill_lab <- ifelse(is.null(fill_label), fill, fill_label)

  if (is.null(plot_title)) {
    plot_title <- sprintf("Proportions of %s across %s", fill, x)
  }

  p <- p +
    ggplot2::labs(title = plot_title,
                  x = x_lab,
                  y = "Proportion",
                  fill = fill_lab) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      plot.title = ggplot2::element_text(hjust = 0.5, size = 14, face = "bold"),
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
      axis.title = ggplot2::element_text(size = 12),
      legend.title = ggplot2::element_text(size = 12),
      legend.text = ggplot2::element_text(size = 10)
    )

  if (position == "fill") {
    p <- p + ggplot2::scale_y_continuous(labels = scales::percent)
  }

  return(p)
}
