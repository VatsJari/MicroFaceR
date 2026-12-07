# Internal: pairwise tests with the p-value adjustment actually applied.
#
# ggsignif::geom_signif(test = ..., test.args = list(p.adjust.method = ...))
# does NOT adjust anything. It runs each comparison independently and prints the
# raw p-value; p.adjust.method is forwarded to wilcox.test(), which has no such
# argument and silently ignores it. So a plot asking for "fdr" displayed
# unadjusted p-values. The tests are therefore computed here, adjusted across
# the full family of comparisons, and handed to geom_signif as fixed
# annotations.
.pairwise_adjusted_labels <- function(df, pairs, test, p_adjust, label) {
  test_fun <- switch(test,
                     "wilcox.test" = stats::wilcox.test,
                     "t.test"      = stats::t.test,
                     stats::wilcox.test)

  raw_p <- vapply(pairs, function(pr) {
    sub <- df[df$x_val %in% pr, , drop = FALSE]
    sub$x_val <- factor(sub$x_val, levels = pr)
    if (length(unique(sub$x_val[!is.na(sub$y_val)])) < 2) return(NA_real_)
    tryCatch(test_fun(sub$y_val ~ sub$x_val)$p.value,
             error = function(e) NA_real_)
  }, numeric(1))

  adj_p <- stats::p.adjust(raw_p, method = p_adjust)

  if (identical(label, "p.signif")) {
    out <- rep("ns", length(adj_p))
    out[!is.na(adj_p) & adj_p <= 0.05]  <- "*"
    out[!is.na(adj_p) & adj_p <= 0.01]  <- "**"
    out[!is.na(adj_p) & adj_p <= 0.001] <- "***"
    out[!is.na(adj_p) & adj_p <= 1e-4]  <- "****"
    out
  } else {
    ifelse(is.na(adj_p), "ns",
           format.pval(adj_p, digits = 2, eps = 1e-16))
  }
}

#' Plot Violin + Box Plots of Any Feature by Metadata Group
#'
#' @description Creates violin plots with overlaid boxplots, where the x-axis
#' is any categorical column from the object's metadata and the y-axis is any
#' numeric column from the object (metadata, feature data, or computed
#' features). If \code{y} is a vector of feature names, a faceted multi-panel
#' figure is produced with one panel per feature.
#'
#' @param microface_obj A MicroFaceR object.
#' @param x Column name in metadata used for the x-axis.
#' @param y Column name (or vector of column names) of the numeric feature(s).
#' @param color_by Optional column name in metadata to colour violins by.
#' @param facet_by Optional column name in metadata to facet by.
#' @param split_by Optional column name in metadata to split violins within
#'   each x category.
#' @param ncol Number of columns in the faceted layout.
#' @param pt_size Jittered point size. Set to 0 to hide points.
#' @param alpha Violin transparency.
#' @param trim If TRUE, violins are trimmed to the data range.
#' @param add_points If TRUE, adds jittered single-cell points.
#' @param add_stats If TRUE, adds mean +/- SD crossbars.
#' @param add_sig Significance test: "none", "kruskal", "pairwise".
#' @param sig_test Statistical test for pairwise mode.
#' @param sig_p_adjust P-value adjustment method.
#' @param sig_label "p.signif" or "p.format".
#' @param sig_size Significance annotation text size.
#' @param palette Colour palette.
#' @param y_label, x_label Optional axis labels.
#' @param plot_title Optional title.
#' @param show_legend Show the colour legend?
#' @param scale_y Y-axis scale: "none", "log10", "sqrt".
#' @param ... Passed to \code{ggplot2::geom_violin()}.
#'
#' @return A \code{ggplot2} object.
#' @export
PlotViolins <- function(microface_obj,
                        x,
                        y,
                        color_by = NULL,
                        facet_by = NULL,
                        split_by = NULL,
                        ncol = NULL,
                        pt_size = 0.4,
                        alpha = 0.4,
                        trim = TRUE,
                        add_points = TRUE,
                        add_stats = TRUE,
                        add_sig = c("none", "kruskal", "pairwise"),
                        sig_test = "wilcox.test",
                        sig_p_adjust = "fdr",
                        sig_label = c("p.signif", "p.format"),
                        sig_size = 3,
                        palette = NULL,
                        y_label = NULL,
                        x_label = NULL,
                        plot_title = NULL,
                        show_legend = TRUE,
                        scale_y = "none",
                        ...) {

  add_sig   <- match.arg(add_sig)
  sig_label <- match.arg(sig_label)

  if (!inherits(microface_obj, "MicroFaceR")) {
    stop("Input must be a MicroFaceR object")
  }
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required for plotting.")
  }
  if (add_sig == "pairwise" && !requireNamespace("ggsignif", quietly = TRUE)) {
    stop("Package 'ggsignif' is required for add_sig = 'pairwise'.")
  }

  meta <- microface_obj$object$metadata
  if (!x %in% colnames(meta)) stop(sprintf("Column '%s' not found in metadata.", x))

  find_col <- function(name) {
    if (name %in% colnames(meta)) return(meta[[name]])
    if (!is.null(microface_obj$object$data) &&
        name %in% colnames(microface_obj$object$data))
      return(microface_obj$object$data[[name]])
    if (!is.null(microface_obj$object$computed_features) &&
        name %in% colnames(microface_obj$object$computed_features))
      return(microface_obj$object$computed_features[[name]])
    stop(sprintf("Column '%s' not found.", name))
  }

  if (is.null(color_by)) color_by <- x
  if (!color_by %in% colnames(meta))
    stop(sprintf("color_by column '%s' not found in metadata.", color_by))

  if (!is.null(facet_by) && !facet_by %in% colnames(meta))
    stop(sprintf("facet_by column '%s' not found in metadata.", facet_by))

  if (!is.null(split_by) && !split_by %in% colnames(meta))
    stop(sprintf("split_by column '%s' not found in metadata.", split_by))

  apply_palette <- function(p, palette) {
    if (is.null(palette)) return(p)
    if (length(palette) == 1 && requireNamespace("RColorBrewer", quietly = TRUE) &&
        palette %in% rownames(RColorBrewer::brewer.pal.info)) {
      return(p + ggplot2::scale_fill_brewer(palette = palette) +
               ggplot2::scale_colour_brewer(palette = palette))
    }
    if (length(palette) == 1 &&
        palette %in% c("viridis", "magma", "plasma", "inferno", "cividis") &&
        requireNamespace("viridisLite", quietly = TRUE)) {
      return(p + ggplot2::scale_fill_viridis_d(option = palette) +
               ggplot2::scale_colour_viridis_d(option = palette))
    }
    if (is.character(palette) && length(palette) > 1) {
      return(p + ggplot2::scale_fill_manual(values = palette) +
               ggplot2::scale_colour_manual(values = palette))
    }
    p
  }

  # Compute mean +/- SD with the user-facing column names kept intact.
  # `group_cols` is a character vector of the actual column names in `df`.
  compute_summary <- function(df, group_cols) {
    df <- df[!is.na(df$y_val), ]
    if (nrow(df) == 0) return(NULL)
    key <- interaction(df[, group_cols, drop = FALSE], drop = TRUE)
    parts <- split(df, key)
    out <- do.call(rbind, lapply(parts, function(d) {
      row <- data.frame(
        x_val = d$x_val[1],
        ymid  = mean(d$y_val, na.rm = TRUE),
        ymin  = mean(d$y_val, na.rm = TRUE) - stats::sd(d$y_val, na.rm = TRUE),
        ymax  = mean(d$y_val, na.rm = TRUE) + stats::sd(d$y_val, na.rm = TRUE),
        stringsAsFactors = FALSE
      )
      for (gc in setdiff(group_cols, "x_val")) row[[gc]] <- d[[gc]][1]
      row
    }))
    rownames(out) <- NULL
    out
  }

  sig_layer_single <- function(df, sig_mode, test, p_adjust, label, size) {
    if (sig_mode == "none") return(NULL)
    df <- df[!is.na(df$x_val) & !is.na(df$y_val), ]
    if (nrow(df) < 3 || length(unique(df$x_val)) < 2) return(NULL)

    if (sig_mode == "kruskal") {
      kw <- stats::kruskal.test(df$y_val ~ factor(df$x_val))
      p_lab <- sprintf("Kruskal-Wallis p = %s",
                       format.pval(kw$p.value, digits = 3, eps = 1e-16))
      y_max <- max(df$y_val, na.rm = TRUE)
      y_rng <- diff(range(df$y_val, na.rm = TRUE))
      return(ggplot2::annotate("text",
                               x = 1,
                               y = y_max + 0.05 * y_rng,
                               label = p_lab,
                               hjust = 0, vjust = 0,
                               size = size, fontface = "italic"))
    }
    if (sig_mode == "pairwise") {
      lvls <- levels(factor(df$x_val))
      if (length(lvls) < 2) return(NULL)
      pairs <- utils::combn(lvls, 2, simplify = FALSE)
      return(ggsignif::geom_signif(
        data = df,
        comparisons = pairs,
        annotations = .pairwise_adjusted_labels(df, pairs, test, p_adjust, label),
        textsize = size,
        step_increase = 0.08,
        tip_length = 0.01,
        vjust = 0.3
      ))
    }
    NULL
  }

  # ==========================================================================
  # SINGLE-FEATURE PATH
  # ==========================================================================
  if (length(y) == 1) {
    y_vals <- find_col(y)
    plot_df <- data.frame(
      x_val     = meta[[x]],
      y_val     = y_vals,
      color_val = meta[[color_by]],
      stringsAsFactors = FALSE
    )
    # Store the actual facet / split columns under their real names
    if (!is.null(facet_by)) plot_df[[facet_by]] <- meta[[facet_by]]
    if (!is.null(split_by)) plot_df[[split_by]] <- meta[[split_by]]

    plot_df <- plot_df[!is.na(plot_df$x_val) & !is.na(plot_df$y_val), ]
    if (nrow(plot_df) == 0) stop("No data after removing NA rows.")

    # Build summary with the real facet / split names
    grp_cols <- c("x_val")
    if (!is.null(split_by)) grp_cols <- c(grp_cols, split_by)
    if (!is.null(facet_by)) grp_cols <- c(grp_cols, facet_by)
    sum_df <- if (add_stats) compute_summary(plot_df, grp_cols) else NULL

    # Base plot
    if (!is.null(split_by)) {
      p <- ggplot2::ggplot(plot_df,
                           ggplot2::aes(x      = .data$x_val,
                                        y      = .data$y_val,
                                        fill   = .data$color_val,
                                        colour = .data[[split_by]],
                                        group  = interaction(.data$x_val,
                                                             .data[[split_by]],
                                                             drop = TRUE)))
    } else {
      p <- ggplot2::ggplot(plot_df,
                           ggplot2::aes(x      = .data$x_val,
                                        y      = .data$y_val,
                                        fill   = .data$color_val,
                                        colour = .data$color_val,
                                        group  = .data$x_val))
    }

    # Jittered points
    if (add_points && pt_size > 0) {
      p <- p + ggplot2::geom_point(
        data = plot_df,
        ggplot2::aes(x = .data$x_val, y = .data$y_val),
        colour = "grey40",
        size = pt_size, alpha = 0.35, show.legend = FALSE,
        inherit.aes = FALSE,
        position = ggplot2::position_jitter(width = 0.15, height = 0, seed = 1)
      )
    }

    # Violin + boxplot
    if (!is.null(split_by)) {
      p <- p + ggplot2::geom_violin(
        position = ggplot2::position_dodge(width = 0.7),
        alpha = alpha, trim = trim, linewidth = 0.3, ...
      ) + ggplot2::geom_boxplot(
        position = ggplot2::position_dodge(width = 0.7),
        width = 0.15, outlier.shape = NA, alpha = 0.7,
        colour = "grey20", fill = "white"
      )
    } else {
      p <- p + ggplot2::geom_violin(
        alpha = alpha, trim = trim, linewidth = 0.3, ...
      ) + ggplot2::geom_boxplot(
        width = 0.15, outlier.shape = NA, alpha = 0.7,
        colour = "grey20", fill = "white"
      )
    }

    # Mean +/- SD (own data, real facet column present)
    if (add_stats && !is.null(sum_df)) {
      if (!is.null(split_by)) {
        p <- p + ggplot2::geom_errorbar(
          data = sum_df,
          ggplot2::aes(x     = .data$x_val,
                       ymin  = .data$ymin,
                       ymax  = .data$ymax,
                       group = .data[[split_by]]),
          width = 0.15, linewidth = 0.4,
          position = ggplot2::position_dodge(width = 0.7),
          colour = "black", inherit.aes = FALSE
        )
      } else {
        p <- p + ggplot2::geom_errorbar(
          data = sum_df,
          ggplot2::aes(x    = .data$x_val,
                       ymin = .data$ymin,
                       ymax = .data$ymax),
          width = 0.15, linewidth = 0.4,
          colour = "black", inherit.aes = FALSE
        )
      }
    }

    if (add_sig != "none") {
      if (!is.null(split_by)) {
        warning("Significance annotations are only added when 'split_by' is NULL.")
      } else {
        sig_layer <- sig_layer_single(plot_df, add_sig, sig_test,
                                      sig_p_adjust, sig_label, sig_size)
        if (!is.null(sig_layer)) p <- p + sig_layer
      }
    }

    p <- apply_palette(p, palette)

    if (!is.null(facet_by)) {
      p <- p + ggplot2::facet_wrap(
        stats::as.formula(paste("~", facet_by)),
        scales = "free_y"
      )
    }

    if (scale_y == "log10") p <- p + ggplot2::scale_y_log10()
    if (scale_y == "sqrt")  p <- p + ggplot2::scale_y_sqrt()

    x_lab <- if (is.null(x_label)) x else x_label
    y_lab <- if (is.null(y_label)) y else y_label
    if (is.null(plot_title)) plot_title <- sprintf("%s by %s", y, x)

    p <- p +
      ggplot2::labs(title = plot_title, x = x_lab, y = y_lab,
                    fill = color_by, colour = color_by) +
      ggplot2::theme_minimal() +
      ggplot2::theme(
        plot.title = ggplot2::element_text(hjust = 0.5, face = "bold", size = 12),
        axis.text.x = ggplot2::element_text(angle = 30, hjust = 1),
        panel.grid.minor = ggplot2::element_blank(),
        legend.position = if (show_legend) "right" else "none"
      )

    return(p)
  }

  # ==========================================================================
  # MULTI-FEATURE PATH
  # ==========================================================================
  long_list <- lapply(y, function(fname) {
    vals <- find_col(fname)
    df <- data.frame(
      x_val     = meta[[x]],
      feature   = fname,
      y_val     = vals,
      color_val = meta[[color_by]],
      stringsAsFactors = FALSE
    )
    if (!is.null(facet_by)) df[[facet_by]] <- meta[[facet_by]]
    if (!is.null(split_by)) df[[split_by]] <- meta[[split_by]]
    df
  })
  long_df <- do.call(rbind, long_list)
  long_df <- long_df[!is.na(long_df$x_val) & !is.na(long_df$y_val), ]
  if (nrow(long_df) == 0) stop("No data after removing NA rows.")

  grp_cols <- c("x_val", "feature")
  if (!is.null(split_by)) grp_cols <- c(grp_cols, split_by)
  if (!is.null(facet_by)) grp_cols <- c(grp_cols, facet_by)
  sum_df <- if (add_stats) compute_summary(long_df, grp_cols) else NULL

  if (!is.null(split_by)) {
    p <- ggplot2::ggplot(long_df,
                         ggplot2::aes(x      = .data$x_val,
                                      y      = .data$y_val,
                                      fill   = .data$color_val,
                                      colour = .data[[split_by]],
                                      group  = interaction(.data$x_val,
                                                           .data[[split_by]],
                                                           .data$feature,
                                                           drop = TRUE)))
  } else {
    p <- ggplot2::ggplot(long_df,
                         ggplot2::aes(x      = .data$x_val,
                                      y      = .data$y_val,
                                      fill   = .data$color_val,
                                      colour = .data$color_val,
                                      group  = interaction(.data$x_val,
                                                           .data$feature,
                                                           drop = TRUE)))
  }

  if (add_points && pt_size > 0) {
    p <- p + ggplot2::geom_point(
      data = long_df,
      ggplot2::aes(x = .data$x_val, y = .data$y_val),
      colour = "grey40",
      size = pt_size, alpha = 0.35, show.legend = FALSE,
      inherit.aes = FALSE,
      position = ggplot2::position_jitter(width = 0.15, height = 0, seed = 1)
    )
  }

  if (!is.null(split_by)) {
    p <- p + ggplot2::geom_violin(
      position = ggplot2::position_dodge(width = 0.7),
      alpha = alpha, trim = trim, linewidth = 0.3, ...
    ) + ggplot2::geom_boxplot(
      position = ggplot2::position_dodge(width = 0.7),
      width = 0.15, outlier.shape = NA, alpha = 0.7,
      colour = "grey20", fill = "white"
    )
  } else {
    p <- p + ggplot2::geom_violin(
      alpha = alpha, trim = trim, linewidth = 0.3, ...
    ) + ggplot2::geom_boxplot(
      width = 0.15, outlier.shape = NA, alpha = 0.7,
      colour = "grey20", fill = "white"
    )
  }

  if (add_stats && !is.null(sum_df)) {
    if (!is.null(split_by)) {
      p <- p + ggplot2::geom_errorbar(
        data = sum_df,
        ggplot2::aes(x     = .data$x_val,
                     ymin  = .data$ymin,
                     ymax  = .data$ymax,
                     group = .data[[split_by]]),
        width = 0.15, linewidth = 0.4,
        position = ggplot2::position_dodge(width = 0.7),
        colour = "black", inherit.aes = FALSE
      )
    } else {
      p <- p + ggplot2::geom_errorbar(
        data = sum_df,
        ggplot2::aes(x    = .data$x_val,
                     ymin = .data$ymin,
                     ymax = .data$ymax),
        width = 0.15, linewidth = 0.4,
        colour = "black", inherit.aes = FALSE
      )
    }
  }

  if (add_sig != "none") {
    if (!is.null(split_by)) {
      warning("Significance annotations are only added when 'split_by' is NULL.")
    } else {
      sig_pieces <- lapply(y, function(fname) {
        sub_df <- long_df[long_df$feature == fname, c("x_val", "y_val", "feature")]
        sub_df <- sub_df[!is.na(sub_df$x_val) & !is.na(sub_df$y_val), ]
        if (nrow(sub_df) < 3 || length(unique(sub_df$x_val)) < 2) return(NULL)
        if (add_sig == "kruskal") {
          kw <- stats::kruskal.test(sub_df$y_val ~ factor(sub_df$x_val))
          y_max <- max(sub_df$y_val, na.rm = TRUE)
          y_rng <- diff(range(sub_df$y_val, na.rm = TRUE))
          return(ggplot2::annotate("text",
                                   x = 1,
                                   y = y_max + 0.05 * y_rng,
                                   label = sprintf("KW p = %s",
                                                   format.pval(kw$p.value, digits = 3, eps = 1e-16)),
                                   hjust = 0, vjust = 0,
                                   size = sig_size, fontface = "italic"))
        }
        if (add_sig == "pairwise") {
          lvls <- levels(factor(sub_df$x_val))
          if (length(lvls) < 2) return(NULL)
          pairs <- utils::combn(lvls, 2, simplify = FALSE)
          return(ggsignif::geom_signif(
            data = sub_df,
            comparisons = pairs,
            annotations = .pairwise_adjusted_labels(sub_df, pairs, sig_test,
                                                    sig_p_adjust, sig_label),
            textsize = sig_size,
            step_increase = 0.08,
            tip_length = 0.01,
            vjust = 0.3
          ))
        }
        NULL
      })
      for (pc in sig_pieces) if (!is.null(pc)) p <- p + pc
    }
  }

  p <- apply_palette(p, palette)

  facet_formula <- if (!is.null(facet_by)) {
    stats::as.formula(paste(facet_by, "~ feature"))
  } else {
    stats::as.formula("~ feature")
  }
  p <- p + ggplot2::facet_wrap(facet_formula, scales = "free_y", ncol = ncol)

  if (scale_y == "log10") p <- p + ggplot2::scale_y_log10()
  if (scale_y == "sqrt")  p <- p + ggplot2::scale_y_sqrt()

  x_lab <- if (is.null(x_label)) x else x_label
  y_lab <- if (is.null(y_label)) "Value" else y_label
  if (is.null(plot_title)) plot_title <- sprintf("Feature distributions by %s", x)

  p <- p +
    ggplot2::labs(title = plot_title, x = x_lab, y = y_lab,
                  fill = color_by, colour = color_by) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      plot.title = ggplot2::element_text(hjust = 0.5, face = "bold", size = 12),
      axis.text.x = ggplot2::element_text(angle = 30, hjust = 1),
      panel.grid.minor = ggplot2::element_blank(),
      legend.position = if (show_legend) "right" else "none",
      strip.text = ggplot2::element_text(face = "bold")
    )

  return(p)
}
