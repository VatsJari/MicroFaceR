#' Plot 2-D Density of Cells in a Reduction or Spatial Space
#'
#' @description Draws a 2-D kernel density estimate of the cells as filled
#' polygon (contour) bins, coloured by density. The user can plot a
#' dimensionality reduction ("pca", "umap", "tsne"), the original spatial
#' coordinates ("spatial"), or any pair of numeric metadata / feature columns
#' ("custom"). The plot can be faceted by one or more metadata columns.
#'
#' @param microface_obj A MicroFaceR object.
#' @param space Which space to plot: "pca", "umap", "tsne", "spatial", "custom".
#' @param x_col,y_col Column names when \code{space = "custom"}.
#' @param facet_by Character vector of metadata columns to facet by. One or
#'   more columns are supported (e.g. \code{c("Condition", "Time_Point")}).
#' @param color_by Optional metadata column to colour the points by.
#' @param bins Number of contour levels. Default: 10.
#' @param n_grid Grid resolution for the density estimate. Default: 200.
#' @param normalise_per_facet If TRUE, each facet's density is normalised to
#'   its own peak; if FALSE, all facets share the same density range.
#' @param palette Fill palette: a viridis option name ("viridis", "magma",
#'   "plasma", "inferno", "cividis") or a two-colour vector.
#' @param contour_alpha Alpha of the white contour lines. Default: 0.45.
#' @param pt_size Point size (0 hides points).
#' @param pt_alpha Alpha of the points if shown.
#' @param x_label,y_label Optional axis labels.
#' @param plot_title Optional title.
#' @param facet_ncol,facet_nrow Optional number of columns / rows in the
#'   faceted layout.
#' @param show_legend Logical. Show the density colourbar? Default: TRUE.
#' @param ... Passed to \code{ggplot2::stat_density_2d_filled()}.
#'
#' @return A \code{ggplot2} object.
#' @export
PlotDensity <- function(microface_obj,
                        space = c("pca", "umap", "tsne", "spatial", "custom"),
                        x_col = NULL,
                        y_col = NULL,
                        facet_by = NULL,
                        color_by = NULL,
                        bins = 10,
                        n_grid = 200,
                        normalise_per_facet = TRUE,
                        palette = "magma",
                        contour_alpha = 0.45,
                        pt_size = 0,
                        pt_alpha = 0.25,
                        x_label = NULL,
                        y_label = NULL,
                        plot_title = NULL,
                        facet_ncol = NULL,
                        facet_nrow = NULL,
                        show_legend = TRUE,
                        ...) {

  space <- match.arg(space)

  if (!inherits(microface_obj, "MicroFaceR")) {
    stop("Input must be a MicroFaceR object")
  }
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required for plotting.")
  }
  if (!requireNamespace("MASS", quietly = TRUE)) {
    stop("Package 'MASS' is required for the 2-D density estimate.")
  }

  meta <- microface_obj$object$metadata

  # ---- resolve x / y columns ---------------------------------------------
  if (space == "pca") {
    if (is.null(microface_obj$reductions$pca)) stop("PCA not found. Run ApplyPCA() first.")
    emb <- as.data.frame(microface_obj$reductions$pca$embeddings)
    ve  <- microface_obj$reductions$pca$variance_explained
    x_col <- colnames(emb)[1]; y_col <- colnames(emb)[2]
    if (is.null(x_label)) x_label <- sprintf("%s (%.1f%% var)", x_col, 100 * ve[1])
    if (is.null(y_label)) y_label <- sprintf("%s (%.1f%% var)", y_col, 100 * ve[2])

  } else if (space == "umap") {
    if (is.null(microface_obj$reductions$umap)) stop("UMAP not found. Run ApplyUMAP() first.")
    emb <- as.data.frame(microface_obj$reductions$umap$embeddings)
    x_col <- colnames(emb)[1]; y_col <- colnames(emb)[2]
    if (is.null(x_label)) x_label <- x_col
    if (is.null(y_label)) y_label <- y_col

  } else if (space == "tsne") {
    if (is.null(microface_obj$reductions$tsne)) stop("t-SNE not found. Run ApplyTSNE() first.")
    emb <- as.data.frame(microface_obj$reductions$tsne$embeddings)
    x_col <- colnames(emb)[1]; y_col <- colnames(emb)[2]
    if (is.null(x_label)) x_label <- x_col
    if (is.null(y_label)) y_label <- y_col

  } else if (space == "spatial") {
    x_col <- "Center_X_soma.1"
    y_col <- "Center_Y_soma.1"
    if (!all(c(x_col, y_col) %in% colnames(meta))) {
      stop(sprintf("Spatial columns '%s' / '%s' not found in metadata.", x_col, y_col))
    }
    emb <- meta[, c(x_col, y_col), drop = FALSE]
    if (is.null(x_label)) x_label <- "X (px)"
    if (is.null(y_label)) y_label <- "Y (px)"

  } else if (space == "custom") {
    if (is.null(x_col) || is.null(y_col)) {
      stop("For space = 'custom', both x_col and y_col must be provided.")
    }
    src <- if (x_col %in% colnames(meta)) meta else microface_obj$object$data
    if (is.null(src)) stop("Custom columns not found.")
    if (!all(c(x_col, y_col) %in% colnames(src))) {
      stop(sprintf("Columns '%s' / '%s' not found.", x_col, y_col))
    }
    emb <- src[, c(x_col, y_col), drop = FALSE]
    if (is.null(x_label)) x_label <- x_col
    if (is.null(y_label)) y_label <- y_col
  }

  # ---- assemble plot data -------------------------------------------------
  plot_df <- data.frame(
    x = emb[[x_col]],
    y = emb[[y_col]],
    stringsAsFactors = FALSE
  )

  # Facet columns (one or more)
  if (!is.null(facet_by)) {
    miss <- setdiff(facet_by, colnames(meta))
    if (length(miss) > 0) {
      stop(sprintf("facet_by column(s) not found in metadata: %s",
                   paste(miss, collapse = ", ")))
    }
    for (fb in facet_by) plot_df[[fb]] <- meta[[fb]]
  }

  if (!is.null(color_by)) {
    if (!color_by %in% colnames(meta))
      stop(sprintf("color_by column '%s' not found in metadata.", color_by))
    plot_df[[color_by]] <- meta[[color_by]]
  }

  plot_df <- plot_df[!is.na(plot_df$x) & !is.na(plot_df$y), ]
  if (nrow(plot_df) == 0) stop("No cells remaining after removing NA coordinates.")

  # y is negated for spatial to match image orientation
  plot_df$y_plot <- if (space == "spatial") -plot_df$y else plot_df$y

  add_points <- is.numeric(pt_size) && pt_size > 0

  # Build the facet formula: "~ a + b" if multiple columns are given
  facet_formula <- NULL
  if (!is.null(facet_by)) {
    rhs <- paste(facet_by, collapse = " + ")
    facet_formula <- stats::as.formula(paste("~", rhs))
  }

  # ---- base plot ----------------------------------------------------------
  p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = .data$x, y = .data$y_plot))

  if (add_points) {
    if (!is.null(color_by)) {
      p <- p + ggplot2::geom_point(
        ggplot2::aes(colour = .data[[color_by]]),
        size = pt_size, alpha = pt_alpha, stroke = 0
      )
    } else {
      p <- p + ggplot2::geom_point(
        size = pt_size, alpha = pt_alpha, colour = "grey40", stroke = 0
      )
    }
  }

  # Density polygons
  if (normalise_per_facet && !is.null(facet_by)) {
    p <- p + ggplot2::stat_density_2d_filled(
      ggplot2::aes(fill = ggplot2::after_stat(nlevel)),
      contour_var = "ndensity", bins = bins, alpha = 0.85, ...
    ) +
      ggplot2::scale_fill_viridis_d(
        option = palette, name = "density\n(per-facet peak)",
        guide = ggplot2::guide_legend(reverse = TRUE,
                                      keyheight = ggplot2::unit(8, "pt"))
      )
  } else {
    p <- p + ggplot2::stat_density_2d_filled(
      bins = bins, alpha = 0.85, ...
    ) +
      ggplot2::scale_fill_viridis_d(
        option = palette, name = "density",
        guide = ggplot2::guide_legend(reverse = TRUE,
                                      keyheight = ggplot2::unit(8, "pt"))
      )
  }

  # White inner contour lines
  p <- p + ggplot2::stat_density_2d(
    colour = "white", alpha = contour_alpha,
    bins = bins, linewidth = 0.2, show.legend = FALSE
  )

  # Facet
  if (!is.null(facet_formula)) {
    p <- p + ggplot2::facet_wrap(facet_formula, scales = "free",
                                 ncol = facet_ncol, nrow = facet_nrow)
  }

  # Point colour scale
  if (add_points && !is.null(color_by)) {
    if (is.numeric(plot_df[[color_by]])) {
      p <- p + ggplot2::scale_colour_viridis_c(option = "plasma")
    } else {
      p <- p + ggplot2::scale_colour_brewer(palette = "Set1")
    }
  }

  # Title
  if (is.null(plot_title)) {
    plot_title <- switch(space,
                         pca = "PCA density",
                         umap = "UMAP density",
                         tsne = "t-SNE density",
                         spatial = "Spatial density",
                         custom = sprintf("Density of %s vs %s", x_col, y_col))
    if (!is.null(facet_by)) {
      plot_title <- paste0(plot_title, " by ", paste(facet_by, collapse = " + "))
    }
  }

  p <- p +
    ggplot2::labs(title = plot_title, x = x_label, y = y_label) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      plot.title = ggplot2::element_text(hjust = 0.5, face = "bold", size = 12),
      panel.grid.minor = ggplot2::element_blank(),
      legend.position = if (show_legend) "right" else "none",
      strip.text = ggplot2::element_text(face = "bold")
    )

  return(p)
}
