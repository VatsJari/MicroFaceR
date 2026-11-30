#' Plot Reduced Dimensions with Advanced Options
#'
#' @description Advanced visualization of reduced dimensions (PCA, UMAP, t-SNE).
#' Can color points by multiple columns, size points by a variable, shape points
#' by a categorical variable, and create faceted plots. When \code{color_by}
#' contains multiple variables, creates a faceted plot showing each variable in
#' a separate panel.
#'
#' This function works with any metadata column, including cluster assignments
#' from \code{\link{ClusterCells}} (e.g., "gmm_cluster", "kmeans_cluster").
#'
#' @param microface_obj A MicroFaceV2 object
#' @param reduction Which reduction to plot. Options: "pca", "umap", "tsne".
#'   Default: "umap"
#' @param color_by Column name(s) to color points by. Can be:
#'   \itemize{
#'     \item{Single column name (e.g., "Condition", "RI", "gmm_cluster")}
#'     \item{Vector of column names (e.g., c("Cyto_Area", "RI")) - creates faceted plot}
#'   }
#'   If NULL, points are not colored. Default: NULL
#' @param size_by Column name to size points by. Points will be sized proportionally
#'   to this numeric variable. If NULL, all points have same size. Default: NULL
#' @param pt_size Base point size. Used when size_by is NULL or as minimum size
#'   when size_by is specified. When faceting with multiple color_by variables,
#'   this controls the base point size for all facets. Default: 1.5
#' @param size_range Range of point sizes when size_by is specified.
#'   Default: c(1, 6)
#' @param alpha Point transparency (0-1). Default: 0.7
#' @param shape_by Column name to shape points by. Points will have different
#'   shapes based on this categorical variable. Default: NULL
#' @param label Logical. Add centroid labels to the plot? Only works for
#'   categorical variables. Default: FALSE
#' @param label_size Label size. Default: 4
#' @param palette Color palette to use. Can be:
#'   \itemize{
#'     \item{Character vector of colors}
#'     \item{Name of RColorBrewer palette (e.g., "Set1", "Dark2")}
#'     \item{"viridis", "magma", "plasma", "inferno", "cividis" for viridis palettes}
#'   }
#' @param plot_title Plot title. If NULL, automatically generated. Default: NULL
#' @param facet_wrap Logical. When color_by has multiple columns, create faceted
#'   plot? Default: TRUE
#' @param facet_ncol Number of columns in faceted plot. Default: NULL (auto)
#' @param include_features Logical. Include feature data when searching for columns?
#'   Default: TRUE
#' @param show_legend Logical. Show plot legend? Default: TRUE
#' @param ... Additional arguments passed to ggplot2
#'
#' @return ggplot2 object or list of ggplot2 objects
#' @export
#'
#' @examples
#' \dontrun{
#' # Single variable coloring
#' PlotReductions(microglia, reduction = "umap", color_by = "Condition")
#'
#' # Visualize GMM clustering results
#' PlotReductions(microglia, reduction = "umap", color_by = "gmm_cluster",
#'                pt_size = 1.5, label = TRUE)
#'
#' # Show classification uncertainty
#' PlotReductions(microglia, reduction = "umap", color_by = "gmm_uncertainty",
#'                palette = "viridis", pt_size = 1.5)
#'
#' # Multiple variables (faceted plot)
#' PlotReductions(microglia, reduction = "tsne",
#'                color_by = c("Cyto_Area", "RI", "gmm_cluster"),
#'                pt_size = 1.2, facet_ncol = 2)
#' }
PlotReductions <- function(microface_obj,
                           reduction = "umap",
                           color_by = NULL,
                           size_by = NULL,
                           pt_size = 1.5,
                           size_range = c(1, 6),
                           alpha = 0.7,
                           shape_by = NULL,
                           label = FALSE,
                           label_size = 4,
                           palette = NULL,
                           plot_title = NULL,
                           facet_wrap = TRUE,
                           facet_ncol = NULL,
                           include_features = TRUE,
                           show_legend = TRUE,
                           ...) {

  if (!inherits(microface_obj, "MicroFaceV2")) {
    stop("Input must be a MicroFaceV2 object")
  }

  # Check if ggplot2 is available
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required for plotting. Please install it: install.packages('ggplot2')")
  }

  # Store color_by in a variable that won't be overwritten
  color_by_input <- color_by

  # Get reduction data with BOTH metadata and features
  plot_data <- GetReductions(microface_obj,
                             reduction = reduction,
                             components = "2d",
                             include_metadata = TRUE,
                             include_features = include_features)

  # Determine which components to use based on reduction type
  if (reduction == "pca") {
    possible_components <- c("PC1", "PC2", paste0("PC", 1:ncol(plot_data)))
  } else if (reduction == "umap") {
    possible_components <- c("UMAP_1", "UMAP_2", paste0("UMAP_", 1:ncol(plot_data)))
  } else if (reduction == "tsne") {
    possible_components <- c("tSNE_1", "tSNE_2", paste0("tSNE_", 1:ncol(plot_data)))
  } else {
    stop("reduction must be 'pca', 'umap', or 'tsne'")
  }

  # Find which components are actually in the data
  components <- intersect(possible_components, colnames(plot_data))

  # Check if we have at least 2 components
  if (length(components) < 2) {
    stop(sprintf("Not enough components available for %s. Found: %s",
                 reduction, paste(components, collapse = ", ")))
  }

  # Use first 2 components for plotting
  x_component <- components[1]
  y_component <- components[2]

  # ==========================================================================
  # CASE 1: Multiple color_by variables (faceted plot)
  # ==========================================================================
  if (!is.null(color_by_input) && length(color_by_input) > 1) {

    # Validate all color_by columns exist
    missing_cols <- setdiff(color_by_input, colnames(plot_data))
    if (length(missing_cols) > 0) {
      available <- GetAvailableColumns(microface_obj, categories = "all")
      similar_cols <- lapply(missing_cols, function(col) {
        grep(col, available$all_columns, ignore.case = TRUE, value = TRUE)
      })

      stop(sprintf(
        "Some columns not found: %s\nSimilar columns: %s",
        paste(missing_cols, collapse = ", "),
        paste(unlist(similar_cols), collapse = ", ")
      ))
    }

    if (facet_wrap) {
      # Create faceted plot
      plots <- lapply(color_by_input, function(var) {
        create_single_reduction_plot(
          plot_data = plot_data,
          x_component = x_component,
          y_component = y_component,
          color_by = var,
          size_by = size_by,
          pt_size = pt_size,
          size_range = size_range,
          alpha = alpha,
          shape_by = shape_by,
          label = label,
          label_size = label_size,
          palette = palette,
          plot_title = NULL,
          reduction = reduction,
          show_legend = show_legend,
          ...
        )
      })

      # Combine with patchwork if available
      if (requireNamespace("patchwork", quietly = TRUE)) {
        combined_plot <- patchwork::wrap_plots(plots, ncol = facet_ncol)

        # Add overall title
        if (is.null(plot_title)) {
          plot_title <- sprintf("%s - Multiple Variables",
                                switch(reduction,
                                       pca = "PCA Plot",
                                       umap = "UMAP Plot",
                                       tsne = "t-SNE Plot"))
        }
        combined_plot <- combined_plot +
          patchwork::plot_annotation(title = plot_title)

        return(combined_plot)

      } else {
        # Return list of plots if patchwork not available
        warning("Package 'patchwork' not installed. Returning list of individual plots.")
        names(plots) <- color_by_input
        return(plots)
      }

    } else {
      # Create overlaid plot with multiple colors (not recommended, but possible)
      warning("Multiple color_by variables without faceting may produce confusing plots.")

      # Create base plot
      p <- ggplot2::ggplot(plot_data,
                           ggplot2::aes(x = .data[[x_component]],
                                        y = .data[[y_component]]))

      # Add points for each variable
      for (i in seq_along(color_by_input)) {
        var <- color_by_input[i]

        # Create subset data for this variable
        subset_data <- plot_data[!is.na(plot_data[[var]]), ]

        # Add geom_point for this variable
        p <- p + ggplot2::geom_point(
          data = subset_data,
          ggplot2::aes(color = .data[[var]]),
          size = pt_size,
          alpha = alpha * 0.7,  # More transparent for overlaid plots
          show.legend = show_legend
        )
      }

      # Add labels and theme
      p <- add_reduction_plot_labels(p, reduction, color_by_input, plot_title, x_component, y_component)
      p <- apply_reduction_plot_theme(p, show_legend)

      return(p)
    }

  } else {
    # ========================================================================
    # CASE 2: Single color_by variable or no color_by
    # ========================================================================

    # If color_by is a vector of length 1, extract the single value
    if (!is.null(color_by_input) && length(color_by_input) == 1) {
      color_by_single <- color_by_input[1]
    } else {
      color_by_single <- color_by_input
    }

    p <- create_single_reduction_plot(
      plot_data = plot_data,
      x_component = x_component,
      y_component = y_component,
      color_by = color_by_single,
      size_by = size_by,
      pt_size = pt_size,
      size_range = size_range,
      alpha = alpha,
      shape_by = shape_by,
      label = label,
      label_size = label_size,
      palette = palette,
      plot_title = plot_title,
      reduction = reduction,
      show_legend = show_legend,
      ...
    )

    return(p)
  }
}

#' Helper function to create a single reduction plot
#' @noRd
create_single_reduction_plot <- function(plot_data,
                                         x_component,
                                         y_component,
                                         color_by = NULL,
                                         size_by = NULL,
                                         pt_size = 1.5,
                                         size_range = c(1, 6),
                                         alpha = 0.7,
                                         shape_by = NULL,
                                         label = FALSE,
                                         label_size = 4,
                                         palette = NULL,
                                         plot_title = NULL,
                                         reduction = NULL,
                                         show_legend = TRUE,
                                         ...) {

  # Create base plot with aesthetics
  if (!is.null(color_by) && !is.null(size_by) && !is.null(shape_by)) {
    # All three aesthetics
    p <- ggplot2::ggplot(plot_data,
                         ggplot2::aes(x = .data[[x_component]],
                                      y = .data[[y_component]],
                                      color = .data[[color_by]],
                                      size = .data[[size_by]],
                                      shape = as.factor(.data[[shape_by]])))

  } else if (!is.null(color_by) && !is.null(size_by)) {
    # Color and size
    p <- ggplot2::ggplot(plot_data,
                         ggplot2::aes(x = .data[[x_component]],
                                      y = .data[[y_component]],
                                      color = .data[[color_by]],
                                      size = .data[[size_by]]))

  } else if (!is.null(color_by) && !is.null(shape_by)) {
    # Color and shape
    p <- ggplot2::ggplot(plot_data,
                         ggplot2::aes(x = .data[[x_component]],
                                      y = .data[[y_component]],
                                      color = .data[[color_by]],
                                      shape = as.factor(.data[[shape_by]])))

  } else if (!is.null(size_by) && !is.null(shape_by)) {
    # Size and shape
    p <- ggplot2::ggplot(plot_data,
                         ggplot2::aes(x = .data[[x_component]],
                                      y = .data[[y_component]],
                                      size = .data[[size_by]],
                                      shape = as.factor(.data[[shape_by]])))

  } else if (!is.null(color_by)) {
    # Color only
    p <- ggplot2::ggplot(plot_data,
                         ggplot2::aes(x = .data[[x_component]],
                                      y = .data[[y_component]],
                                      color = .data[[color_by]]))

  } else if (!is.null(size_by)) {
    # Size only
    p <- ggplot2::ggplot(plot_data,
                         ggplot2::aes(x = .data[[x_component]],
                                      y = .data[[y_component]],
                                      size = .data[[size_by]]))

  } else if (!is.null(shape_by)) {
    # Shape only
    p <- ggplot2::ggplot(plot_data,
                         ggplot2::aes(x = .data[[x_component]],
                                      y = .data[[y_component]],
                                      shape = as.factor(.data[[shape_by]])))

  } else {
    # No aesthetics
    p <- ggplot2::ggplot(plot_data,
                         ggplot2::aes(x = .data[[x_component]],
                                      y = .data[[y_component]]))
  }

  # Add points with appropriate aesthetics and size control
  if (!is.null(color_by) || !is.null(size_by) || !is.null(shape_by)) {
    # With some aesthetics - need to handle size specially

    if (!is.null(size_by)) {
      # When size_by is specified, points are sized by variable
      p <- p + ggplot2::geom_point(alpha = alpha, show.legend = show_legend, ...)
    } else {
      # When no size_by, use pt_size
      p <- p + ggplot2::geom_point(size = pt_size, alpha = alpha, show.legend = show_legend, ...)
    }

  } else {
    # No aesthetics - plain points with pt_size
    p <- p + ggplot2::geom_point(size = pt_size, alpha = alpha, color = "black", ...)
  }

  # Apply scales based on aesthetics
  p <- apply_reduction_scales(p, color_by, size_by, shape_by, size_range, palette, plot_data)

  # Add labels if requested - only for categorical variables
  if (label && !is.null(color_by)) {
    # Check if the color_by column exists and is categorical
    if (color_by %in% colnames(plot_data)) {
      if (is.factor(plot_data[[color_by]]) || is.character(plot_data[[color_by]])) {
        p <- add_reduction_labels(p, plot_data, x_component, y_component, color_by, label_size)
      }
    }
  }

  # Add title and theme
  p <- add_reduction_plot_labels(p, reduction, color_by, plot_title, x_component, y_component)
  p <- apply_reduction_plot_theme(p, show_legend)

  return(p)
}

#' Helper function to check if a variable is categorical for reduction plots
#' @noRd
is_reduction_categorical <- function(x) {
  return(is.factor(x) || is.character(x) || is.logical(x))
}

#' Helper function to apply appropriate scales for reduction plots
#' @noRd
apply_reduction_scales <- function(p, color_by, size_by, shape_by, size_range, palette, plot_data) {

  # Color scale
  if (!is.null(color_by) && color_by %in% colnames(plot_data)) {
    color_data <- plot_data[[color_by]]
    is_numeric_color <- is.numeric(color_data)

    if (is_numeric_color) {
      # Continuous color scale
      if (!is.null(palette)) {
        if (palette %in% c("viridis", "magma", "plasma", "inferno", "cividis")) {
          if (requireNamespace("viridisLite", quietly = TRUE)) {
            p <- p + ggplot2::scale_color_viridis_c(option = palette)
          }
        } else if (length(palette) == 1 && requireNamespace("RColorBrewer", quietly = TRUE) &&
                   palette %in% rownames(RColorBrewer::brewer.pal.info)) {
          p <- p + ggplot2::scale_color_distiller(palette = palette)
        } else if (is.character(palette)) {
          p <- p + ggplot2::scale_color_gradientn(colors = palette)
        }
      } else {
        # Default viridis for continuous
        if (requireNamespace("viridisLite", quietly = TRUE)) {
          p <- p + ggplot2::scale_color_viridis_c()
        } else {
          p <- p + ggplot2::scale_color_gradient(low = "blue", high = "red")
        }
      }
    } else {
      # Categorical color scale
      if (!is.null(palette)) {
        if (length(palette) == 1 && requireNamespace("RColorBrewer", quietly = TRUE) &&
            palette %in% rownames(RColorBrewer::brewer.pal.info)) {
          n_colors <- length(unique(na.omit(color_data)))
          max_colors <- RColorBrewer::brewer.pal.info[palette, "maxcolors"]
          if (n_colors <= max_colors) {
            p <- p + ggplot2::scale_color_brewer(palette = palette)
          } else {
            warning(sprintf("Too many categories (%d) for palette '%s' (max %d). Using default.",
                            n_colors, palette, max_colors))
            p <- p + ggplot2::scale_color_discrete()
          }
        } else if (is.character(palette)) {
          if (length(palette) >= length(unique(na.omit(color_data)))) {
            p <- p + ggplot2::scale_color_manual(values = palette)
          } else {
            warning("Not enough colors in palette. Using default.")
            p <- p + ggplot2::scale_color_discrete()
          }
        }
      } else {
        # Default discrete palette
        p <- p + ggplot2::scale_color_discrete()
      }
    }
  }

  # Size scale
  if (!is.null(size_by)) {
    p <- p + ggplot2::scale_size(range = size_range)
  }

  # Shape scale
  if (!is.null(shape_by)) {
    p <- p + ggplot2::scale_shape_discrete()
  }

  return(p)
}

#' Helper function to add labels to reduction plot (FIXED)
#' @noRd
add_reduction_labels <- function(p, plot_data, x_component, y_component, color_by, label_size) {
  if (!requireNamespace("ggrepel", quietly = TRUE)) {
    warning("Package 'ggrepel' not installed. Labels will not be added.")
    return(p)
  }

  # Check if color_by column exists
  if (!color_by %in% colnames(plot_data)) {
    warning(sprintf("Column '%s' not found for labeling", color_by))
    return(p)
  }

  # Check if color_by is categorical
  if (!is.factor(plot_data[[color_by]]) && !is.character(plot_data[[color_by]])) {
    # For continuous variables, don't add labels
    return(p)
  }

  # Calculate centroids for each group
  centroids <- tryCatch({
    # Get unique groups (excluding NA)
    groups <- unique(plot_data[[color_by]])
    groups <- groups[!is.na(groups)]

    if (length(groups) == 0) {
      return(NULL)
    }

    # Calculate mean coordinates for each group
    centroids_list <- lapply(groups, function(grp) {
      idx <- which(plot_data[[color_by]] == grp)
      if (length(idx) == 0) return(NULL)
      data.frame(
        group = grp,
        x = mean(plot_data[idx, x_component], na.rm = TRUE),
        y = mean(plot_data[idx, y_component], na.rm = TRUE),
        stringsAsFactors = FALSE
      )
    })

    # Remove NULLs and combine
    centroids_list <- centroids_list[!sapply(centroids_list, is.null)]
    if (length(centroids_list) == 0) return(NULL)

    centroids_df <- do.call(rbind, centroids_list)
    colnames(centroids_df) <- c("group", x_component, y_component)
    centroids_df
  }, error = function(e) {
    warning("Could not calculate centroids for labels: ", e$message)
    return(NULL)
  })

  if (!is.null(centroids) && nrow(centroids) > 0) {
    p <- p + ggrepel::geom_label_repel(
      data = centroids,
      ggplot2::aes(x = .data[[x_component]],
                   y = .data[[y_component]],
                   label = group),
      size = label_size,
      box.padding = 0.5,
      point.padding = 0.5,
      show.legend = FALSE,
      max.overlaps = 20
    )
  }

  return(p)
}

#' Helper function to add plot labels for reduction plot
#' @noRd
add_reduction_plot_labels <- function(p, reduction, color_by = NULL, plot_title = NULL,
                                      x_component = NULL, y_component = NULL) {

  if (is.null(plot_title)) {
    if (!is.null(reduction)) {
      plot_title <- switch(reduction,
                           pca = "PCA Plot",
                           umap = "UMAP Plot",
                           tsne = "t-SNE Plot")
      if (!is.null(color_by)) {
        if (length(color_by) == 1) {
          plot_title <- paste(plot_title, "- Colored by", color_by)
        } else if (length(color_by) > 1) {
          plot_title <- paste(plot_title, "- Multiple Variables")
        }
      }
    } else {
      plot_title <- "Dimensionality Reduction Plot"
    }
  }

  p <- p + ggplot2::ggtitle(plot_title)

  # Only add axis labels if components are provided
  if (!is.null(x_component) && !is.null(y_component)) {
    p <- p + ggplot2::xlab(x_component) +
      ggplot2::ylab(y_component)
  }

  return(p)
}

#' Helper function to apply plot theme for reduction plot
#' @noRd
apply_reduction_plot_theme <- function(p, show_legend) {
  p <- p + ggplot2::theme_minimal() +
    ggplot2::theme(
      plot.title = ggplot2::element_text(hjust = 0.5, size = 14, face = "bold"),
      axis.title = ggplot2::element_text(size = 12),
      axis.text = ggplot2::element_text(size = 10),
      legend.title = ggplot2::element_text(size = 10),
      legend.text = ggplot2::element_text(size = 9),
      panel.grid = ggplot2::element_blank(),
      panel.border = ggplot2::element_rect(fill = NA, color = "black", linewidth = 0.5),
      legend.position = if (show_legend) "right" else "none"
    )

  return(p)
}

#' Quick Multi-Variable Plot for Reductions
#'
#' @description Convenience function for plotting multiple variables quickly
#' using faceted plots for dimensionality reductions.
#'
#' @param microface_obj A MicroFaceV2 object
#' @param reduction Which reduction to plot. Options: "pca", "umap", "tsne".
#' @param variables Vector of variable names to plot
#' @param ncol Number of columns in faceted plot
#' @param pt_size Point size for all facets. Default: 1.5
#' @param ... Additional arguments passed to PlotReductions
#'
#' @return ggplot2 object
#' @export
#'
#' @examples
#' \dontrun{
#' # Plot multiple morphological features
#' PlotMultiple(microglia, reduction = "tsne",
#'              variables = c("Cyto_Area", "RI", "area_ratio"),
#'              pt_size = 2.0)  # Larger points
#' }
PlotMultiple <- function(microface_obj,
                         reduction = "umap",
                         variables,
                         ncol = NULL,
                         pt_size = 1.5,
                         ...) {

  PlotReductions(microface_obj,
                 reduction = reduction,
                 color_by = variables,
                 facet_wrap = TRUE,
                 facet_ncol = ncol,
                 pt_size = pt_size,
                 ...)
}
