#' Morphological Feature Enrichment Analysis
#'
#' @param microface_obj A MicroFaceR object.
#' @param group_by Column name in metadata to group by (e.g., "gmm_cluster", "Condition").
#' @param features Character vector of specific features to analyze. If NULL, uses all numeric features.
#' @param exclude_features Character vector of patterns to exclude from feature selection.
#' @param scale_features Logical. Scale features to mean=0, sd=1? Default: TRUE.
#' @param test_method Statistical test: "kruskal.test", "anova", or "wilcox.test".
#' @param p_adjust_method Multiple testing correction: "fdr", "bonferroni", "holm", or "none".
#' @param effect_size Logical. Compute Cohen's d effect sizes? Default: TRUE.
#' @param heatmap_scale How to scale the heatmap: "row", "column", or "none".
#' @param heatmap_colors Color palette for heatmap (vector of 3 colors).
#' @param heatmap_title Custom heatmap title.
#' @param show_heatmap Logical. Display heatmap? Default: TRUE.
#' @param top_n_heatmap Integer. Number of top features to show. If NULL, shows all significant (<=100) or top 50 by variance.
#' @param top_per_group Logical. If TRUE (default), selects top N features per group (by absolute enrichment). If FALSE, selects top N globally by p-value.
#' @param verbose Logical. Print progress? Default: TRUE.
#' @return A list with enrichment results.
#' @export
MorphoEnrichment <- function(microface_obj,
                             group_by = "gmm_cluster",
                             features = NULL,
                             exclude_features = c("ImageNumber", "ObjectNumber", "Metadata_", "Center_X", "Center_Y"),
                             scale_features = TRUE,
                             test_method = "kruskal.test",
                             p_adjust_method = "fdr",
                             effect_size = TRUE,
                             heatmap_scale = "row",
                             heatmap_colors = c("blue", "white", "red"),
                             heatmap_title = NULL,
                             show_heatmap = TRUE,
                             top_n_heatmap = NULL,
                             top_per_group = TRUE,
                             verbose = TRUE) {

  if (!inherits(microface_obj, "MicroFaceR")) {
    stop("Input must be a MicroFaceR object")
  }

  if (!group_by %in% colnames(microface_obj$object$metadata)) {
    stop(sprintf("Column '%s' not found in metadata.", group_by))
  }

  if (verbose) {
    cat("\n", paste(rep("=", 60), collapse = ""), "\n")
    cat("MORPHOLOGICAL FEATURE ENRICHMENT ANALYSIS\n")
    cat(paste(rep("=", 60), collapse = ""), "\n")
    cat(sprintf("\nGrouping by: %s\n", group_by))
  }

  # ---- Extract data ----
  groups <- microface_obj$object$metadata[[group_by]]

  if (is.null(features)) {
    if (!is.null(microface_obj$object$assay) && ncol(microface_obj$object$assay) > 0) {
      feature_data <- microface_obj$object$assay
    } else if (!is.null(microface_obj$object$data) && ncol(microface_obj$object$data) > 0) {
      feature_data <- microface_obj$object$data
    } else {
      stop("No feature data found.")
    }
    if (is.matrix(feature_data)) feature_data <- as.data.frame(feature_data)
    exclude_pattern <- paste(exclude_features, collapse = "|")
    keep_cols <- !grepl(exclude_pattern, colnames(feature_data), ignore.case = TRUE)
    feature_data <- feature_data[, keep_cols, drop = FALSE]
    is_numeric <- vapply(feature_data, is.numeric, logical(1))
    if (sum(is_numeric) == 0) stop("No numeric features found.")
    feature_data <- feature_data[, is_numeric, drop = FALSE]
  } else {
    available <- intersect(features, colnames(microface_obj$object$data))
    if (length(available) == 0) stop("None of the specified features found.")
    feature_data <- microface_obj$object$data[, available, drop = FALSE]
  }

  if (verbose) {
    cat(sprintf("  Analyzing %d morphological features\n", ncol(feature_data)))
    cat(sprintf("  Number of groups: %d\n", length(unique(groups))))
    cat(sprintf("  Total cells: %d\n", nrow(feature_data)))
  }

  complete <- complete.cases(feature_data) & !is.na(groups)
  if (sum(!complete) > 0) {
    if (verbose) cat(sprintf("  Removed %d cells with missing data\n", sum(!complete)))
    feature_data <- feature_data[complete, , drop = FALSE]
    groups <- groups[complete]
  }

  if (scale_features) {
    if (verbose) cat("  Scaling features to mean = 0, sd = 1\n")
    feature_data_scaled <- as.data.frame(scale(feature_data))
    colnames(feature_data_scaled) <- colnames(feature_data)
  } else {
    feature_data_scaled <- feature_data
  }

  df <- feature_data_scaled
  df$Group <- as.factor(groups)

  # ---- Enrichment matrix ----
  if (verbose) cat("\n[1/4] Computing enrichment matrix...\n")
  enrichment_matrix <- aggregate(
    df[, colnames(feature_data_scaled), drop = FALSE],
    by = list(Group = df$Group),
    FUN = mean, na.rm = TRUE
  )
  rownames(enrichment_matrix) <- enrichment_matrix$Group
  enrichment_matrix <- as.matrix(enrichment_matrix[, -1, drop = FALSE])

  if (verbose) {
    cat(sprintf("  Enrichment matrix: %d groups x %d features\n",
                nrow(enrichment_matrix), ncol(enrichment_matrix)))
  }

  # ---- Statistical tests ----
  if (verbose) cat("\n[2/4] Performing statistical tests...\n")
  stat_results <- data.frame(
    Feature = colnames(feature_data_scaled),
    statistic = NA_real_,
    p_value = NA_real_,
    method = test_method,
    stringsAsFactors = FALSE
  )

  # wilcox.test compares exactly two groups. Check once, before the loop, rather
  # than failing per feature.
  if (test_method == "wilcox.test") {
    n_groups <- length(unique(stats::na.omit(df$Group)))
    if (n_groups != 2) {
      stop(sprintf(
        paste0("test_method = 'wilcox.test' compares exactly two groups, but Group has %d level(s). ",
               "Use test_method = 'kruskal.test' for three or more groups."),
        n_groups
      ))
    }
  }

  for (i in seq_len(ncol(feature_data_scaled))) {
    feature_name <- colnames(feature_data_scaled)[i]
    feature_values <- df[[feature_name]]
    if (test_method == "kruskal.test") {
      res <- tryCatch(kruskal.test(feature_values ~ df$Group), error = function(e) NULL)
      if (!is.null(res)) {
        stat_results$statistic[i] <- res$statistic
        stat_results$p_value[i] <- res$p.value
      }
    } else if (test_method == "anova") {
      res <- tryCatch(summary(aov(feature_values ~ df$Group))[[1]], error = function(e) NULL)
      if (!is.null(res)) {
        stat_results$statistic[i] <- res$`F value`[1]
        stat_results$p_value[i] <- res$`Pr(>F)`[1]
      }
    } else if (test_method == "wilcox.test") {
      # This branch used to call kruskal.test() while labelling the result
      # "wilcox.test" in stat_results$method, so every reported Wilcoxon test was
      # in fact a Kruskal-Wallis test. It now runs the test that was requested.
      res <- tryCatch(stats::wilcox.test(feature_values ~ df$Group),
                      error = function(e) NULL)
      if (!is.null(res)) {
        stat_results$statistic[i] <- res$statistic
        stat_results$p_value[i] <- res$p.value
      }
    }
  }
  stat_results <- stat_results[!is.na(stat_results$p_value), ]
  stat_results$p_adjusted <- p.adjust(stat_results$p_value, method = p_adjust_method)
  significant_features <- stat_results$Feature[stat_results$p_adjusted < 0.05]

  if (verbose) {
    cat(sprintf("  Test method: %s\n", test_method))
    cat(sprintf("  P-value adjustment: %s\n", p_adjust_method))
    cat(sprintf("  Significant features: %d / %d\n", length(significant_features), nrow(stat_results)))
  }

  # ---- Effect sizes ----
  effect_sizes <- NULL
  if (effect_size && nrow(enrichment_matrix) > 1) {
    if (verbose) cat("\n[3/4] Computing effect sizes (Cohen's d)...\n")
    effect_list <- list()
    group_levels <- levels(df$Group)
    for (feature in colnames(feature_data_scaled)) {
      for (grp in group_levels) {
        this_group <- df[df$Group == grp, feature]
        other <- df[df$Group != grp, feature]
        n1 <- length(this_group); n2 <- length(other)
        sd1 <- sd(this_group, na.rm = TRUE); sd2 <- sd(other, na.rm = TRUE)
        pooled_sd <- sqrt(((n1-1)*sd1^2 + (n2-1)*sd2^2) / (n1+n2-2))
        if (pooled_sd > 0 && !is.na(pooled_sd)) {
          cohens_d <- (mean(this_group, na.rm=TRUE) - mean(other, na.rm=TRUE)) / pooled_sd
        } else {
          cohens_d <- NA
        }
        effect_list[[length(effect_list)+1]] <- data.frame(
          Feature = feature,
          Group = grp,
          Cohens_d = cohens_d,
          stringsAsFactors = FALSE
        )
      }
    }
    effect_sizes <- do.call(rbind, effect_list)
    effect_sizes <- reshape(effect_sizes, idvar = "Feature", timevar = "Group", direction = "wide")
    colnames(effect_sizes) <- gsub("Cohens_d\\.", "", colnames(effect_sizes))
    if (verbose) cat("  Effect sizes computed.\n")
  }

  # ---- Heatmap ----
  if (verbose) cat("\n[4/4] Creating heatmap...\n")
  heatmap_plot <- NULL
  heatmap_data <- enrichment_matrix

  if (show_heatmap && nrow(enrichment_matrix) > 1 && ncol(enrichment_matrix) > 1) {
    if (!requireNamespace("ggplot2", quietly = TRUE)) {
      warning("Package 'ggplot2' not installed. Cannot create heatmap.")
    } else {
      display_matrix <- enrichment_matrix

      if (!is.null(top_n_heatmap) && is.numeric(top_n_heatmap) && top_n_heatmap > 0) {
        if (top_per_group) {
          # Per-group: select top N by absolute enrichment
          selected <- c()
          for (grp in rownames(display_matrix)) {
            grp_vals <- display_matrix[grp, ]
            top_grp <- names(sort(abs(grp_vals), decreasing = TRUE))[1:min(top_n_heatmap, length(grp_vals))]
            selected <- union(selected, top_grp)
          }
          display_matrix <- display_matrix[, selected, drop = FALSE]
          if (verbose) cat(sprintf("  Showing top %d features per group (total: %d unique)\n",
                                   top_n_heatmap, ncol(display_matrix)))
        } else {
          # Global significance
          if (nrow(stat_results) > 0) {
            top_feats <- stat_results[order(stat_results$p_adjusted), "Feature"]
            top_feats <- head(top_feats, top_n_heatmap)
            top_feats <- intersect(top_feats, colnames(display_matrix))
            if (length(top_feats) > 0) {
              display_matrix <- display_matrix[, top_feats, drop = FALSE]
              if (verbose) cat(sprintf("  Showing top %d features by significance\n", length(top_feats)))
            }
          }
        }
      } else {
        # Default: significant or top variance
        if (length(significant_features) > 0 && length(significant_features) <= 100) {
          display_matrix <- display_matrix[, significant_features, drop = FALSE]
          if (verbose) cat(sprintf("  Showing %d significant features\n", ncol(display_matrix)))
        } else if (length(significant_features) > 100) {
          if (verbose) cat("  Too many significant features. Showing top 50 by variance.\n")
          feature_vars <- apply(display_matrix, 2, var, na.rm = TRUE)
          top_vars <- names(sort(feature_vars, decreasing = TRUE)[1:50])
          display_matrix <- display_matrix[, top_vars, drop = FALSE]
        }
      }

      # Build heatmap
      heatmap_df <- as.data.frame(as.table(display_matrix))
      colnames(heatmap_df) <- c("Group", "Feature", "Enrichment")
      max_abs <- max(abs(heatmap_df$Enrichment), na.rm = TRUE)
      if (max_abs == 0 || is.na(max_abs)) max_abs <- 1

      heatmap_plot <- ggplot2::ggplot(heatmap_df,
                                      ggplot2::aes(x = .data$Feature,
                                                   y = .data$Group,
                                                   fill = .data$Enrichment)) +
        ggplot2::geom_tile() +
        ggplot2::scale_fill_gradient2(
          low = heatmap_colors[1],
          mid = heatmap_colors[2],
          high = heatmap_colors[3],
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
          title = ifelse(is.null(heatmap_title),
                         sprintf("Morphological Feature Enrichment\nGrouped by: %s", group_by),
                         heatmap_title)
        )

      if (heatmap_scale == "row" && nrow(display_matrix) > 1 && ncol(display_matrix) > 1) {
        tryCatch({
          row_order <- hclust(dist(display_matrix))$order
          col_order <- hclust(dist(t(display_matrix)))$order
          heatmap_plot <- heatmap_plot +
            ggplot2::scale_x_discrete(limits = colnames(display_matrix)[col_order]) +
            ggplot2::scale_y_discrete(limits = rownames(display_matrix)[row_order])
        }, error = function(e) {})
      }

      if (show_heatmap) print(heatmap_plot)
      if (verbose) cat("  Heatmap created.\n")
    }
  }

  result <- list(
    enrichment_matrix = enrichment_matrix,
    effect_sizes = effect_sizes,
    statistics = stat_results,
    significant_features = significant_features,
    heatmap_plot = heatmap_plot,
    heatmap_data = heatmap_data,
    parameters = list(
      group_by = group_by,
      scale_features = scale_features,
      test_method = test_method,
      p_adjust_method = p_adjust_method,
      heatmap_scale = heatmap_scale,
      top_n_heatmap = top_n_heatmap,
      top_per_group = top_per_group
    )
  )
  class(result) <- c("MicroFaceEnrichment", "list")  # include "list"
  return(invisible(result))
}
