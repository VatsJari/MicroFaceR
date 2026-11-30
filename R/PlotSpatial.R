#' Plot Spatial Coordinates from MicroFaceV2 Object
#'
#' @description Visualize cell spatial coordinates (X and Y positions) with
#' extensive customization options. Can color points by any column from metadata
#' or feature data, including cluster assignments from GMM or K-means.
#'
#' @param microface_obj A MicroFaceV2 object
#' @param x_coord Column name for X coordinates. Default: "Center_X_soma.1"
#' @param y_coord Column name for Y coordinates. Default: "Center_Y_soma.1"
#' @param color_by Column name(s) to color points by. Can be:
#'   \itemize{
#'     \item{Single column name (e.g., "Condition", "RI", "gmm_cluster")}
#'     \item{Vector of column names (e.g., c("Cyto_Area", "RI")) - creates faceted plot}
#'   }
#'   If NULL, points are not colored. Default: NULL
#' @param size_by Column name to size points by. Points will be sized proportionally
#'   to this numeric variable. If NULL, all points have same size. Default: NULL
#' @param pt_size Base point size. Used when size_by is NULL or as minimum size
#'   when size_by is specified. Default: 1.5
#' @param size_range Range of point sizes when size_by is specified.
#'   Default: c(1, 6)
#' @param alpha Point transparency (0-1). Default: 0.7
#' @param shape_by Column name to shape points by. Points will have different
#'   shapes based on this categorical variable. Default: NULL
#' @param label Logical. Add labels to the plot? Default: FALSE
#' @param label_size Label size. Default: 4
#' @param palette Color palette to use. Can be:
#'   \itemize{
#'     \item{Character vector of colors}
#'     \item{Name of RColorBrewer palette}
#'     \item{"viridis", "magma", "plasma", "inferno", "cividis" for viridis palettes}
#'   }
#' @param plot_title Plot title. If NULL, automatically generated. Default: NULL
#' @param facet_by Column name(s) to facet by (e.g., "ImageNumber_cell"). Creates
#'   separate panels for each level of this variable. Can be a single column name
#'   or a vector of column names for multi-dimensional faceting.
#'   Default: NULL
#' @param facet_type Type of faceting: "wrap" for facet_wrap or "grid" for facet_grid.
#'   Default: "wrap"
#' @param facet_nrow Number of rows in faceted plot (for facet_wrap).
#'   Default: NULL (auto)
#' @param facet_ncol Number of columns in faceted plot (for facet_wrap).
#'   Default: NULL (auto)
#' @param facet_scales Should scales be fixed ("fixed"), free ("free"),
#'   or free in one dimension ("free_x", "free_y")? Default: "fixed"
#' @param include_features Logical. Include feature data when searching for columns?
#'   Default: TRUE
#' @param show_legend Logical. Show plot legend? Default: TRUE
#' @param aspect_ratio Aspect ratio of the plot (height/width). Set to NULL for
#'   automatic scaling based on coordinate ranges. Default: NULL
#' @param ... Additional arguments passed to ggplot2
#'
#' @return ggplot2 object
#' @export
#'
#' @examples
#' \dontrun{
#' # Basic spatial plot
#' PlotSpatial(microglia)
#'
#' # Color by GMM clusters
#' PlotSpatial(microglia, color_by = "gmm_cluster", pt_size = 1.5)
#'
#' # Color by K-means clusters
#' PlotSpatial(microglia, color_by = "kmeans_cluster", pt_size = 1.5)
#'
#' # Color by uncertainty
#' PlotSpatial(microglia, color_by = "gmm_uncertainty", palette = "viridis")
#'
#' # Facet by cluster to see spatial distribution of each cluster
#' PlotSpatial(microglia, color_by = "gmm_cluster", facet_by = "gmm_cluster")
#' }
PlotSpatial <- function(microface_obj,
                        x_coord = NULL,
                        y_coord = NULL,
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
                        facet_by = NULL,
                        facet_type = "wrap",
                        facet_nrow = NULL,
                        facet_ncol = NULL,
                        facet_scales = "fixed",
                        include_features = TRUE,
                        show_legend = TRUE,
                        aspect_ratio = NULL,
                        verbose = FALSE,
                        ...) {

  if (!inherits(microface_obj, "MicroFaceV2")) {
    stop("Input must be a MicroFaceV2 object")
  }

  # Check if ggplot2 is available
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required for plotting. Please install it: install.packages('ggplot2')")
  }

  # Get spatial data with metadata and features
  plot_data <- GetReductions(microface_obj,
                             reduction = "pca",  # Just to get metadata
                             components = "2d",
                             include_metadata = TRUE,
                             include_features = include_features)

  # Auto-detect spatial coordinate columns for the registry export format.
  # Preference: Cell centroid, then Soma centroid, then legacy collision names.
  .pick_coord <- function(cols, axis) {
    prefer <- c(sprintf("Location_Center_%s_cell", axis),
                sprintf("Location_Center_%s_soma", axis),
                sprintf("Center_%s_soma.1", axis),
                sprintf("Center_%s_cell", axis),
                sprintf("Center_%s_soma", axis),
                sprintf("Center_%s", axis))
    hit <- prefer[prefer %in% cols]
    if (length(hit) > 0) hit[1] else NULL
  }
  if (is.null(x_coord)) x_coord <- .pick_coord(colnames(plot_data), "X")
  if (is.null(y_coord)) y_coord <- .pick_coord(colnames(plot_data), "Y")
  if (is.null(x_coord) || is.null(y_coord)) {
    stop(sprintf(paste0("Could not auto-detect spatial coordinates. Set x_coord/y_coord ",
                        "explicitly. Available columns: %s"),
                 paste(head(colnames(plot_data), 20), collapse = ", ")))
  }
  if (verbose) cat(sprintf("Using coordinates: %s, %s\n", x_coord, y_coord))

  # Check if coordinate columns exist
  if (!x_coord %in% colnames(plot_data)) {
    stop(sprintf("X coordinate column '%s' not found. Available columns: %s",
                 x_coord, paste(head(colnames(plot_data), 20), collapse = ", ")))
  }
  if (!y_coord %in% colnames(plot_data)) {
    stop(sprintf("Y coordinate column '%s' not found. Available columns: %s",
                 y_coord, paste(head(colnames(plot_data), 20), collapse = ", ")))
  }

  # Handle multiple color_by variables (faceted plot)
  if (!is.null(color_by) && length(color_by) > 1) {
    if (verbose) cat("Creating faceted spatial plot for multiple variables...\n")

    # Create individual plots
    plots <- lapply(color_by, function(var) {
      create_single_spatial_plot(
        plot_data = plot_data,
        x_coord = x_coord,
        y_coord = y_coord,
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
        show_legend = show_legend,
        ...
      )
    })

    # Combine with patchwork if available
    if (requireNamespace("patchwork", quietly = TRUE)) {
      combined_plot <- patchwork::wrap_plots(plots, ncol = facet_ncol)

      if (is.null(plot_title)) {
        plot_title <- "Spatial Plot - Multiple Variables"
      }
      combined_plot <- combined_plot +
        patchwork::plot_annotation(title = plot_title)

      return(combined_plot)
    } else {
      warning("Package 'patchwork' not installed. Returning list of individual plots.")
      names(plots) <- color_by
      return(plots)
    }
  }

  # Single color_by variable
  p <- create_single_spatial_plot(
    plot_data = plot_data,
    x_coord = x_coord,
    y_coord = y_coord,
    color_by = color_by,
    size_by = size_by,
    pt_size = pt_size,
    size_range = size_range,
    alpha = alpha,
    shape_by = shape_by,
    label = label,
    label_size = label_size,
    palette = palette,
    plot_title = plot_title,
    show_legend = show_legend,
    ...
  )

  # Add faceting if requested
  if (!is.null(facet_by)) {
    if (length(facet_by) == 1) {
      if (facet_by %in% colnames(plot_data)) {
        if (facet_type == "wrap") {
          p <- p + ggplot2::facet_wrap(as.formula(paste("~", facet_by)),
                                       nrow = facet_nrow,
                                       ncol = facet_ncol,
                                       scales = facet_scales)
        } else if (facet_type == "grid") {
          p <- p + ggplot2::facet_grid(as.formula(paste("~", facet_by)),
                                       scales = facet_scales)
        }
      } else {
        warning(sprintf("Column '%s' not found for faceting", facet_by))
      }
    } else if (length(facet_by) == 2) {
      # Two-way faceting for grid
      if (all(facet_by %in% colnames(plot_data))) {
        p <- p + ggplot2::facet_grid(as.formula(paste(facet_by[1], "~", facet_by[2])),
                                     scales = facet_scales)
      } else {
        warning("One or more faceting columns not found")
      }
    } else {
      warning("facet_by can have at most 2 columns for grid faceting")
    }
  }

  # Add aspect ratio if specified
  if (!is.null(aspect_ratio)) {
    p <- p + ggplot2::coord_fixed(ratio = aspect_ratio)
  }

  return(p)
}

#' Helper function to create a single spatial plot
#' @noRd
create_single_spatial_plot <- function(plot_data,
                                       x_coord,
                                       y_coord,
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
                                       show_legend = TRUE,
                                       ...) {

  # Create base plot with aesthetics
  if (!is.null(color_by) && !is.null(size_by) && !is.null(shape_by)) {
    # All three aesthetics
    p <- ggplot2::ggplot(plot_data,
                         ggplot2::aes(x = .data[[x_coord]],
                                      y = -.data[[y_coord]],  # Negate Y for proper orientation
                                      color = .data[[color_by]],
                                      size = .data[[size_by]],
                                      shape = as.factor(.data[[shape_by]])))

  } else if (!is.null(color_by) && !is.null(size_by)) {
    # Color and size
    p <- ggplot2::ggplot(plot_data,
                         ggplot2::aes(x = .data[[x_coord]],
                                      y = -.data[[y_coord]],
                                      color = .data[[color_by]],
                                      size = .data[[size_by]]))

  } else if (!is.null(color_by) && !is.null(shape_by)) {
    # Color and shape
    p <- ggplot2::ggplot(plot_data,
                         ggplot2::aes(x = .data[[x_coord]],
                                      y = -.data[[y_coord]],
                                      color = .data[[color_by]],
                                      shape = as.factor(.data[[shape_by]])))

  } else if (!is.null(size_by) && !is.null(shape_by)) {
    # Size and shape
    p <- ggplot2::ggplot(plot_data,
                         ggplot2::aes(x = .data[[x_coord]],
                                      y = -.data[[y_coord]],
                                      size = .data[[size_by]],
                                      shape = as.factor(.data[[shape_by]])))

  } else if (!is.null(color_by)) {
    # Color only
    p <- ggplot2::ggplot(plot_data,
                         ggplot2::aes(x = .data[[x_coord]],
                                      y = -.data[[y_coord]],
                                      color = .data[[color_by]]))

  } else if (!is.null(size_by)) {
    # Size only
    p <- ggplot2::ggplot(plot_data,
                         ggplot2::aes(x = .data[[x_coord]],
                                      y = -.data[[y_coord]],
                                      size = .data[[size_by]]))

  } else if (!is.null(shape_by)) {
    # Shape only
    p <- ggplot2::ggplot(plot_data,
                         ggplot2::aes(x = .data[[x_coord]],
                                      y = -.data[[y_coord]],
                                      shape = as.factor(.data[[shape_by]])))

  } else {
    # No aesthetics
    p <- ggplot2::ggplot(plot_data,
                         ggplot2::aes(x = .data[[x_coord]],
                                      y = -.data[[y_coord]]))
  }

  # Add points
  if (!is.null(color_by) || !is.null(size_by) || !is.null(shape_by)) {
    if (!is.null(size_by)) {
      p <- p + ggplot2::geom_point(alpha = alpha, show.legend = show_legend, ...)
    } else {
      p <- p + ggplot2::geom_point(size = pt_size, alpha = alpha, show.legend = show_legend, ...)
    }
  } else {
    p <- p + ggplot2::geom_point(size = pt_size, alpha = alpha, color = "black", ...)
  }

  # Apply scales
  p <- apply_spatial_scales(p, color_by, size_by, shape_by, size_range, palette, plot_data)

  # Add labels if requested (only for categorical variables)
  if (label && !is.null(color_by)) {
    if (is.factor(plot_data[[color_by]]) || is.character(plot_data[[color_by]])) {
      p <- add_spatial_labels(p, plot_data, x_coord, y_coord, color_by, label_size)
    } else {
      warning(sprintf("Labels not added for continuous variable '%s'", color_by))
    }
  }

  # Add title and theme
  p <- add_spatial_plot_labels(p, color_by, plot_title, x_coord, y_coord)
  p <- apply_spatial_plot_theme(p, show_legend)

  return(p)
}

#' Helper function to apply spatial scales
#' @noRd
apply_spatial_scales <- function(p, color_by, size_by, shape_by, size_range, palette, plot_data) {

  # Color scale
  if (!is.null(color_by)) {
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
          n_colors <- length(unique(color_data))
          max_colors <- RColorBrewer::brewer.pal.info[palette, "maxcolors"]
          if (n_colors <= max_colors) {
            p <- p + ggplot2::scale_color_brewer(palette = palette)
          } else {
            p <- p + ggplot2::scale_color_discrete()
          }
        } else if (is.character(palette)) {
          if (length(palette) >= length(unique(color_data))) {
            p <- p + ggplot2::scale_color_manual(values = palette)
          } else {
            p <- p + ggplot2::scale_color_discrete()
          }
        }
      } else {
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

#' Helper function to add spatial labels
#' @noRd
add_spatial_labels <- function(p, plot_data, x_coord, y_coord, color_by, label_size) {
  if (requireNamespace("ggrepel", quietly = TRUE)) {

    # Check if color_by is categorical
    if (!is.factor(plot_data[[color_by]]) && !is.character(plot_data[[color_by]])) {
      return(p)
    }

    # Calculate centroids for each group
    centroids <- tryCatch({
      groups <- unique(plot_data[[color_by]])
      groups <- groups[!is.na(groups)]

      if (length(groups) == 0) return(NULL)

      centroids_list <- lapply(groups, function(grp) {
        idx <- which(plot_data[[color_by]] == grp)
        if (length(idx) == 0) return(NULL)
        c(
          group = grp,
          x = mean(plot_data[idx, x_coord], na.rm = TRUE),
          y = mean(-plot_data[idx, y_coord], na.rm = TRUE)
        )
      })

      centroids_list <- centroids_list[!sapply(centroids_list, is.null)]
      if (length(centroids_list) == 0) return(NULL)

      centroids_df <- do.call(rbind, centroids_list)
      centroids_df <- as.data.frame(centroids_df, stringsAsFactors = FALSE)
      centroids_df$x <- as.numeric(centroids_df$x)
      centroids_df$y <- as.numeric(centroids_df$y)
      colnames(centroids_df) <- c("group", x_coord, y_coord)

      centroids_df
    }, error = function(e) {
      warning("Could not calculate centroids for labels: ", e$message)
      return(NULL)
    })

    if (!is.null(centroids) && nrow(centroids) > 0) {
      p <- p + ggrepel::geom_label_repel(
        data = centroids,
        ggplot2::aes(x = .data[[x_coord]],
                     y = .data[[y_coord]],
                     label = group),
        size = label_size,
        box.padding = 0.5,
        point.padding = 0.5,
        show.legend = FALSE,
        max.overlaps = 20
      )
    }
  } else {
    warning("Package 'ggrepel' not installed. Labels will not be added.")
  }
  return(p)
}

#' Helper function to add spatial plot labels
#' @noRd
add_spatial_plot_labels <- function(p, color_by = NULL, plot_title = NULL, x_coord = NULL, y_coord = NULL) {

  if (is.null(plot_title)) {
    plot_title <- "Spatial Plot"
    if (!is.null(color_by)) {
      if (length(color_by) == 1) {
        plot_title <- paste(plot_title, "- Colored by", color_by)
      } else if (length(color_by) > 1) {
        plot_title <- paste(plot_title, "- Multiple Variables")
      }
    }
  }

  p <- p + ggplot2::ggtitle(plot_title)

  if (!is.null(x_coord) && !is.null(y_coord)) {
    p <- p + ggplot2::xlab(x_coord) +
      ggplot2::ylab(y_coord)
  }

  return(p)
}

#' Helper function to apply spatial plot theme
#' @noRd
apply_spatial_plot_theme <- function(p, show_legend) {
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
