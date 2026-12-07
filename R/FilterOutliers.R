#' Filter Outlier Cells from Morphometry Data
#'
#' @description
#' Identifies and optionally removes outlier cells from the assay matrix using
#' one of four methods: MAD (Median Absolute Deviation), IQR (Interquartile
#' Range), Mahalanobis distance, or a combined voting approach. Outliers are
#' first flagged in metadata, then optionally removed from the object.
#'
#' This function should be applied **after** \code{CleanAssayMatrix()} and
#' **before** \code{ApplyPCA()}.
#'
#' @param object A MicroFaceR object (list with \code{$object$assay} and
#'   \code{$object$metadata}).
#' @param method Character. Outlier detection method. One of:
#'   \itemize{
#'     \item \code{"mad"}  -  Median Absolute Deviation per feature (default).
#'       Flags cells exceeding \code{mad_threshold} MADs from the median.
#'       Robust to non-normal distributions.
#'     \item \code{"iqr"}  -  Interquartile Range per feature. Flags cells
#'       outside \code{iqr_multiplier} * IQR from Q1/Q3.
#'     \item \code{"mahalanobis"}  -  Multivariate distance in PCA space.
#'       Flags cells whose Mahalanobis distance exceeds a chi-squared
#'       threshold (\code{mahal_quantile}). Requires PCA to be run first.
#'     \item \code{"combined"}  -  Voting across MAD, IQR, and Mahalanobis.
#'       Flags cells identified as outliers by at least \code{min_votes}
#'       methods.
#'   }
#' @param mad_threshold Numeric. Number of MADs from median to flag a cell as
#'   an outlier in a given feature. Default \code{5} (conservative; ~1-2\%
#'   removal on typical morphometry data). Lower values = more aggressive
#'   filtering.
#' @param max_outlier_features Integer. Maximum number of features in which a
#'   cell must be an outlier to be flagged globally. Default \code{5}. A cell
#'   is flagged only if it is an outlier in at least this many features.
#'   Prevents removal of cells that are legitimately extreme in one measure.
#' @param iqr_multiplier Numeric. Multiplier for IQR method. Default \code{3}
#'   (more conservative than the standard 1.5 used for box plots).
#' @param mahal_quantile Numeric. Chi-squared quantile threshold for
#'   Mahalanobis method. Default \code{0.999} (flags top 0.1\% most extreme
#'   cells). Requires \code{method = "mahalanobis"} or \code{"combined"}.
#' @param mahal_n_pcs Integer or NULL. Number of PCs to use for Mahalanobis
#'   distance. If NULL, uses PCs explaining \code{var_threshold} variance.
#'   Default \code{NULL}.
#' @param mahal_var_threshold Numeric. Variance explained threshold for
#'   automatic PC selection in Mahalanobis method. Default \code{0.85}.
#' @param min_votes Integer. For \code{method = "combined"}, minimum number of
#'   methods (out of 3) that must flag a cell for it to be considered an
#'   outlier. Default \code{2}.
#' @param remove Logical. If \code{TRUE}, removes flagged outlier cells from
#'   the object. If \code{FALSE}, only flags them in metadata without removing.
#'   Default \code{TRUE}.
#' @param verbose Logical. Print progress messages. Default \code{TRUE}.
#'
#' @return A MicroFaceR object with:
#'   \itemize{
#'     \item \code{$object$metadata$is_outlier}  -  logical flag per cell
#'     \item \code{$object$metadata$outlier_method}  -  which method(s) flagged
#'       the cell
#'     \item \code{$object$metadata$outlier_n_features}  -  number of features
#'       in which the cell was extreme (MAD/IQR methods)
#'     \item If \code{remove = TRUE}: \code{$object$assay} and
#'       \code{$object$metadata} are subset to non-outlier cells
#'     \item \code{$outlier_summary}  -  a list with counts, percentages, and a
#'       QC plot
#'   }
#'
#' @details
#' \strong{Method recommendations:}
#' \itemize{
#'   \item Use \code{"mad"} as the default  -  it is robust to skewed
#'     morphometry distributions and does not assume normality.
#'   \item Use \code{"iqr"} if you prefer a non-parametric box-plot-style
#'     approach with a more intuitive threshold.
#'   \item Use \code{"mahalanobis"} if you want multivariate outlier removal
#'     that accounts for feature correlations. PCA must be run first.
#'   \item Use \code{"combined"} for the most conservative filtering  - 
#'     only cells consistently identified across methods are removed.
#' }
#'
#' \strong{Performance note:} For large datasets (>50,000 cells), MAD and IQR
#' are computed using vectorised column operations. Mahalanobis distance uses
#' a pre-computed covariance matrix rather than per-cell calculations.
#'
#' @examples
#' \dontrun{
#' # Recommended pipeline position:
#' microglia <- CleanAssayMatrix(microglia)
#' microglia <- FilterOutliers(microglia)   # <-- here, before PCA
#' microglia <- ApplyPCA(microglia)
#'
#' # Flag only, do not remove:
#' microglia <- FilterOutliers(microglia, remove = FALSE)
#'
#' # More aggressive MAD filtering:
#' microglia <- FilterOutliers(microglia, mad_threshold = 3,
#'                              max_outlier_features = 3)
#'
#' # Multivariate Mahalanobis (requires PCA first):
#' microglia <- ApplyPCA(microglia)
#' microglia <- FilterOutliers(microglia, method = "mahalanobis")
#'
#' # Combined voting:
#' microglia <- FilterOutliers(microglia, method = "combined", min_votes = 2)
#'
#' # Inspect the QC summary:
#' microglia$outlier_summary$plot
#' microglia$outlier_summary$n_outliers
#' microglia$outlier_summary$pct_removed
#' }
#'
#' @seealso \code{\link{CleanAssayMatrix}}, \code{\link{CheckPCAQuality}},
#'   \code{\link{ApplyPCA}}
#'
#' @export
FilterOutliers <- function(
    object,
    method              = "mad",
    mad_threshold       = 5,
    max_outlier_features = 5,
    iqr_multiplier      = 3,
    mahal_quantile      = 0.999,
    mahal_n_pcs         = NULL,
    mahal_var_threshold = 0.85,
    min_votes           = 2,
    remove              = TRUE,
    verbose             = TRUE
) {

  # -- 0. Input validation ----------------------------------------------------
  .fo_check_object(object)

  method <- match.arg(method, c("mad", "iqr", "mahalanobis", "combined"))

  if (method %in% c("mahalanobis", "combined")) {
    if (is.null(object$reductions$pca)) {
      stop(
        "PCA results not found. Run ApplyPCA() before using ",
        "method = '", method, "'.",
        call. = FALSE
      )
    }
  }

  assay <- object$object$assay
  n_cells    <- nrow(assay)
  n_features <- ncol(assay)

  if (verbose) {
    message(sprintf(
      "[FilterOutliers] Starting with %d cells x %d features | method = '%s'",
      n_cells, n_features, method
    ))
  }

  # -- 1. Run selected method(s) ----------------------------------------------
  outlier_flags <- switch(
    method,
    "mad"         = .fo_mad(assay, mad_threshold, max_outlier_features, verbose),
    "iqr"         = .fo_iqr(assay, iqr_multiplier, max_outlier_features, verbose),
    "mahalanobis" = .fo_mahalanobis(object, mahal_n_pcs, mahal_var_threshold,
                                    mahal_quantile, verbose),
    "combined"    = .fo_combined(object, assay, mad_threshold,
                                 max_outlier_features, iqr_multiplier,
                                 mahal_n_pcs, mahal_var_threshold,
                                 mahal_quantile, min_votes, verbose)
  )

  # outlier_flags is a data.frame with columns:
  #   is_outlier (logical), outlier_method (character), outlier_n_features (int)

  n_outliers <- sum(outlier_flags$is_outlier)
  pct_removed <- round(100 * n_outliers / n_cells, 2)

  if (verbose) {
    message(sprintf(
      "[FilterOutliers] Flagged %d outlier cells (%.2f%% of total).",
      n_outliers, pct_removed
    ))
    if (!remove) message("[FilterOutliers] remove = FALSE: cells flagged in metadata only.")
    if (remove)  message(sprintf("[FilterOutliers] Removing %d cells from object.", n_outliers))
  }

  # -- 2. Write flags to metadata ---------------------------------------------
  object$object$metadata$is_outlier         <- outlier_flags$is_outlier
  object$object$metadata$outlier_method     <- outlier_flags$outlier_method
  object$object$metadata$outlier_n_features <- outlier_flags$outlier_n_features

  # -- 3. Optionally remove outlier cells ------------------------------------
  if (remove && n_outliers > 0) {
    keep_idx <- !outlier_flags$is_outlier

    object$object$assay     <- assay[keep_idx, , drop = FALSE]
    object$object$metadata  <- object$object$metadata[keep_idx, , drop = FALSE]

    # Remove from raw data matrix if present
    if (!is.null(object$object$data)) {
      if (nrow(object$object$data) == n_cells) {
        object$object$data <- object$object$data[keep_idx, , drop = FALSE]
        if (verbose) message("[FilterOutliers] Subset object$object$data.")
      } else {
        warning(
          "object$object$data has a different number of rows than the assay (",
          nrow(object$object$data), " vs ", n_cells,
          ")  -  skipping subsetting of $data. Check for row misalignment.",
          call. = FALSE
        )
      }
    }

    # Remove from computed features if present
    if (!is.null(object$object$computed_features)) {
      if (nrow(object$object$computed_features) == n_cells) {
        object$object$computed_features <- object$object$computed_features[keep_idx, , drop = FALSE]
        if (verbose) message("[FilterOutliers] Subset object$object$computed_features.")
      } else {
        warning(
          "object$object$computed_features has a different number of rows than the assay (",
          nrow(object$object$computed_features), " vs ", n_cells,
          ")  -  skipping subsetting of $computed_features. Check for row misalignment.",
          call. = FALSE
        )
      }
    }

    # Invalidate downstream results that are now stale
    object$reductions <- list()
    object$clusters   <- list()
    if (verbose) message("[FilterOutliers] Note: PCA/UMAP/clustering results cleared (rerun after filtering).")
  }

  # -- 4. Build QC summary & plot ---------------------------------------------
  qc_plot <- .fo_plot(outlier_flags, method, n_cells, n_outliers, pct_removed, assay)

  object$outlier_summary <- list(
    method       = method,
    n_total      = n_cells,
    n_outliers   = n_outliers,
    n_kept       = n_cells - n_outliers,
    pct_removed  = pct_removed,
    removed      = remove,
    plot         = qc_plot,
    flags        = outlier_flags
  )

  if (verbose) message("[FilterOutliers] Done. Access QC plot via object$outlier_summary$plot")

  return(invisible(object))
}


# ==============================================================================
# INTERNAL HELPER FUNCTIONS
# ==============================================================================

# -- Validation -------------------------------------------------------------
.fo_check_object <- function(object) {
  if (!is.list(object))
    stop("'object' must be a MicroFaceR list object.", call. = FALSE)
  if (is.null(object$object$assay))
    stop("No assay matrix found. Run CleanAssayMatrix() first.", call. = FALSE)
  if (!is.matrix(object$object$assay) && !is.data.frame(object$object$assay))
    stop("object$object$assay must be a matrix or data.frame.", call. = FALSE)
}


# -- Helper: auto-select PCs explaining var_threshold variance --------------
.fo_select_pcs <- function(object, n_pcs, var_threshold) {
  embeddings <- object$reductions$pca$embeddings
  if (is.data.frame(embeddings)) embeddings <- as.matrix(embeddings)

  variance   <- object$reductions$pca$variance_explained

  if (!is.null(n_pcs)) {
    n_pcs <- min(n_pcs, ncol(embeddings))
  } else {
    cum_var <- cumsum(variance) / sum(variance)
    n_pcs   <- which(cum_var >= var_threshold)[1]
    if (is.na(n_pcs)) n_pcs <- ncol(embeddings)
  }
  embeddings[, seq_len(n_pcs), drop = FALSE]
}


# -- MAD method -------------------------------------------------------------
#' @keywords internal
.fo_mad <- function(assay, mad_threshold, max_outlier_features, verbose) {
  if (verbose) message("[FilterOutliers] Computing MAD scores across features...")

  # Vectorised: compute median and MAD per column
  col_medians <- matrixStats::colMedians(as.matrix(assay), na.rm = TRUE)
  col_mads    <- matrixStats::colMads(as.matrix(assay),    na.rm = TRUE)

  # Avoid division by zero for zero-MAD features (constant features)
  col_mads[col_mads == 0] <- NA

  # Compute MAD-normalised deviation: n_cells x n_features matrix
  dev_matrix <- abs(sweep(as.matrix(assay), 2, col_medians, "-"))
  dev_matrix <- sweep(dev_matrix, 2, col_mads, "/")

  # Per-cell: count how many features exceed threshold
  n_extreme <- rowSums(dev_matrix > mad_threshold, na.rm = TRUE)

  is_outlier <- n_extreme >= max_outlier_features

  data.frame(
    is_outlier         = is_outlier,
    outlier_method     = ifelse(is_outlier, "mad", NA_character_),
    outlier_n_features = as.integer(n_extreme),
    row.names          = rownames(assay)
  )
}


# -- IQR method -------------------------------------------------------------
#' @keywords internal
.fo_iqr <- function(assay, iqr_multiplier, max_outlier_features, verbose) {
  if (verbose) message("[FilterOutliers] Computing IQR bounds across features...")

  mat <- as.matrix(assay)
  q1  <- matrixStats::colQuantiles(mat, probs = 0.25, na.rm = TRUE)
  q3  <- matrixStats::colQuantiles(mat, probs = 0.75, na.rm = TRUE)
  iqr <- q3 - q1

  lower <- q1 - iqr_multiplier * iqr
  upper <- q3 + iqr_multiplier * iqr

  # Logical matrix: TRUE where cell is outside IQR bounds
  below <- sweep(mat, 2, lower, "<")
  above <- sweep(mat, 2, upper, ">")
  extreme_matrix <- below | above

  n_extreme  <- rowSums(extreme_matrix, na.rm = TRUE)
  is_outlier <- n_extreme >= max_outlier_features

  data.frame(
    is_outlier         = is_outlier,
    outlier_method     = ifelse(is_outlier, "iqr", NA_character_),
    outlier_n_features = as.integer(n_extreme),
    row.names          = rownames(assay)
  )
}


# -- Mahalanobis method -----------------------------------------------------
#' @keywords internal
.fo_mahalanobis <- function(object, n_pcs, var_threshold, quantile_thresh, verbose) {
  if (verbose) message("[FilterOutliers] Computing Mahalanobis distances in PCA space...")

  pc_mat <- .fo_select_pcs(object, n_pcs, var_threshold)
  n_pcs_used <- ncol(pc_mat)

  if (verbose) message(sprintf("  Using %d PCs for Mahalanobis distance.", n_pcs_used))

  # Robust covariance using MASS::cov.rob for outlier resistance
  if (requireNamespace("MASS", quietly = TRUE)) {
    cov_est <- MASS::cov.rob(pc_mat)
    center  <- cov_est$center
    cov_mat <- cov_est$cov
  } else {
    center  <- colMeans(pc_mat)
    cov_mat <- cov(pc_mat)
  }

  # Mahalanobis distance  -  uses pre-computed inverse covariance (faster)
  tryCatch({
    d2 <- mahalanobis(pc_mat, center = center, cov = cov_mat)
  }, error = function(e) {
    warning("Mahalanobis: singular covariance matrix. Adding small regularisation.",
            call. = FALSE)
    cov_mat <<- cov_mat + diag(1e-6, ncol(cov_mat))
    d2      <<- mahalanobis(pc_mat, center = center, cov = cov_mat)
  })

  # Chi-squared threshold with n_pcs degrees of freedom
  threshold  <- qchisq(quantile_thresh, df = n_pcs_used)
  is_outlier <- d2 > threshold

  data.frame(
    is_outlier         = is_outlier,
    outlier_method     = ifelse(is_outlier, "mahalanobis", NA_character_),
    outlier_n_features = as.integer(is_outlier),   # 1 = flagged, 0 = not
    mahal_d2           = round(d2, 4),
    row.names          = rownames(object$object$assay)
  )
}


# -- Combined voting method -------------------------------------------------
#' @keywords internal
.fo_combined <- function(object, assay, mad_threshold, max_outlier_features,
                         iqr_multiplier, mahal_n_pcs, mahal_var_threshold,
                         mahal_quantile, min_votes, verbose) {
  if (verbose) message("[FilterOutliers] Running combined method (MAD + IQR + Mahalanobis)...")

  res_mad   <- .fo_mad(assay, mad_threshold, max_outlier_features, verbose)
  res_iqr   <- .fo_iqr(assay, iqr_multiplier, max_outlier_features, verbose)
  res_mahal <- .fo_mahalanobis(object, mahal_n_pcs, mahal_var_threshold,
                               mahal_quantile, verbose)

  # Vote matrix
  votes <- as.integer(res_mad$is_outlier) +
    as.integer(res_iqr$is_outlier) +
    as.integer(res_mahal$is_outlier)

  is_outlier <- votes >= min_votes

  # Build method label showing which methods agreed
  method_labels <- mapply(function(m, i, h) {
    methods_flagged <- c(
      if (m) "mad"         else NULL,
      if (i) "iqr"         else NULL,
      if (h) "mahalanobis" else NULL
    )
    if (length(methods_flagged) == 0) NA_character_
    else paste(methods_flagged, collapse = "+")
  },
  m = res_mad$is_outlier,
  i = res_iqr$is_outlier,
  h = res_mahal$is_outlier,
  SIMPLIFY = TRUE
  )

  data.frame(
    is_outlier         = is_outlier,
    outlier_method     = ifelse(is_outlier, method_labels, NA_character_),
    outlier_n_features = as.integer(res_mad$outlier_n_features),  # MAD-based count
    votes              = as.integer(votes),
    row.names          = rownames(assay)
  )
}


# -- QC Plot ----------------------------------------------------------------
#' @keywords internal
.fo_plot <- function(outlier_flags, method, n_cells, n_outliers, pct_removed, assay) {

  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    warning("ggplot2 not available  -  skipping QC plot.", call. = FALSE)
    return(NULL)
  }

  status <- ifelse(outlier_flags$is_outlier, "Outlier", "Retained")

  # -- Panel A: bar chart of retained vs outlier --
  bar_df <- data.frame(
    Status = c("Retained", "Outlier"),
    Count  = c(n_cells - n_outliers, n_outliers),
    Pct    = c(100 - pct_removed, pct_removed)
  )
  bar_df$Status <- factor(bar_df$Status, levels = c("Retained", "Outlier"))

  p_bar <- ggplot2::ggplot(bar_df, ggplot2::aes(x = Status, y = Count, fill = Status)) +
    ggplot2::geom_bar(stat = "identity", width = 0.6, colour = "white") +
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%d\n(%.1f%%)", Count, Pct)),
                       vjust = -0.4, size = 3.5, fontface = "bold") +
    ggplot2::scale_fill_manual(values = c(Retained = "#4CACBC", Outlier = "#E05C5C")) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.15))) +
    ggplot2::labs(title = "Cells Retained vs Flagged",
                  x = NULL, y = "Number of cells") +
    ggplot2::theme_classic(base_size = 11) +
    ggplot2::theme(legend.position = "none",
                   plot.title = ggplot2::element_text(face = "bold"))

  # -- Panel B: distribution of outlier_n_features --
  feat_df <- data.frame(
    n_features = outlier_flags$outlier_n_features,
    Status     = status
  )

  p_feat <- ggplot2::ggplot(feat_df,
                            ggplot2::aes(x = n_features, fill = Status)) +
    ggplot2::geom_histogram(bins = 40, colour = "white", alpha = 0.85,
                            position = "identity") +
    ggplot2::scale_fill_manual(values = c(Retained = "#4CACBC", Outlier = "#E05C5C")) +
    ggplot2::labs(title = "Outlier Feature Count Distribution",
                  x = "Number of extreme features per cell",
                  y = "Number of cells",
                  fill = "Status") +
    ggplot2::theme_classic(base_size = 11) +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"),
                   legend.position = "right")

  # -- Panel C: top 6 most variable features  -  violin / jitter --
  # Pick top 6 features by variance to show outlier spread
  mat      <- as.matrix(assay)
  top_vars <- order(matrixStats::colVars(mat, na.rm = TRUE), decreasing = TRUE)[1:min(6, ncol(mat))]
  top_names <- colnames(mat)[top_vars]

  violin_df <- do.call(rbind, lapply(top_names, function(feat) {
    data.frame(
      Feature = feat,
      Value   = mat[, feat],
      Status  = status,
      stringsAsFactors = FALSE
    )
  }))

  # Truncate long feature names for readability
  violin_df$Feature <- factor(
    gsub("^Cells_|^Soma_|^AreaShape_|^Intensity_|^Texture_", "", violin_df$Feature),
    levels = unique(gsub("^Cells_|^Soma_|^AreaShape_|^Intensity_|^Texture_", "", top_names))
  )

  p_violin <- ggplot2::ggplot(violin_df,
                              ggplot2::aes(x = Feature, y = Value, fill = Status)) +
    ggplot2::geom_violin(alpha = 0.6, scale = "width", trim = TRUE) +
    ggplot2::scale_fill_manual(values = c(Retained = "#4CACBC", Outlier = "#E05C5C")) +
    ggplot2::labs(title = "Feature Distributions: Retained vs Outlier",
                  subtitle = "Top 6 highest-variance features",
                  x = NULL, y = "Feature value", fill = "Status") +
    ggplot2::theme_classic(base_size = 11) +
    ggplot2::theme(plot.title   = ggplot2::element_text(face = "bold"),
                   axis.text.x  = ggplot2::element_text(angle = 30, hjust = 1),
                   legend.position = "right")

  # -- Combine panels --
  if (requireNamespace("patchwork", quietly = TRUE)) {
    combined <- (p_bar | p_feat) / p_violin +
      patchwork::plot_annotation(
        title    = sprintf("FilterOutliers QC  -  method: '%s'", method),
        subtitle = sprintf(
          "%d cells total | %d outliers flagged (%.2f%%) | %d retained",
          n_cells, n_outliers, pct_removed, n_cells - n_outliers
        ),
        theme = ggplot2::theme(
          plot.title    = ggplot2::element_text(face = "bold", size = 13),
          plot.subtitle = ggplot2::element_text(colour = "grey40", size = 10)
        )
      )
  } else {
    # Fallback: just return the bar chart
    combined <- p_bar
    message("Install 'patchwork' for the full 3-panel QC plot.")
  }

  return(combined)
}
