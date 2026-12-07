#' Find Optimal Number of Clusters
#'
#' @description Determine the optimal number of clusters using multiple metrics:
#' Elbow method, Silhouette score, Gap statistic, and BIC for GMM.
#' This helps you choose the best k or resolution parameter before clustering.
#'
#' @param microface_obj A MicroFaceR object
#' @param use What to use for clustering. Options:
#'   \itemize{
#'     \item{"pca": Use PCA components (recommended)}
#'     \item{"features": Use raw features}
#'     \item{"custom": Provide custom matrix via custom_data parameter}
#'   }
#'   Default: "pca"
#' @param n_pcs Number of PCA components to use (if use = "pca").
#'   Default: 30
#' @param custom_data Custom data matrix (if use = "custom").
#'   Rows = cells, columns = features. Default: NULL
#' @param methods Which methods to use for optimal k determination.
#'   Options: "elbow", "silhouette", "gap", "bic", "all".
#'   Default: "all"
#' @param k_range Range of k values to test. Default: 2:15
#' @param n_boot Number of bootstrap samples for gap statistic.
#'   Default: 50
#' @param cluster_method Clustering method to use.
#'   Options: "kmeans", "gmm", "both". Default: "both"
#' @param seed Random seed for reproducibility. Default: 42
#' @param plot Logical. Generate diagnostic plots? Default: TRUE
#' @param verbose Logical. Print progress messages? Default: TRUE
#'
#' @return List containing optimal k recommendations and metrics
#' @export
#'
#' @examples
#' \dontrun{
#' # Find optimal clusters using PCA components
#' opt <- FindOptimalClusters(microglia, use = "pca", n_pcs = 30)
#'
#' # View recommendations
#' print(opt$recommended_k)
#'
#' # Plot diagnostics
#' opt$plot
#' }
FindOptimalClusters <- function(microface_obj,
                                use = "pca",
                                n_pcs = 30,
                                custom_data = NULL,
                                methods = "all",
                                k_range = 2:15,
                                n_boot = 50,
                                cluster_method = "both",
                                seed = 42,
                                plot = TRUE,
                                verbose = TRUE) {

  if (!inherits(microface_obj, "MicroFaceR")) {
    stop("Input must be a MicroFaceR object")
  }

  set.seed(seed)

  # Get clustering data
  if (verbose) cat("\nPreparing data for clustering...\n")

  clustering_data <- extract_clustering_data(microface_obj, use, n_pcs, custom_data, verbose)

  if (verbose) cat(sprintf("Data dimensions: %d cells x %d features\n",
                           nrow(clustering_data), ncol(clustering_data)))

  # Initialize results
  results <- list()
  optimal_k <- list()

  # Determine which methods to run
  if (methods == "all") {
    methods_to_run <- c("elbow", "silhouette", "gap", "bic")
  } else {
    methods_to_run <- methods
  }

  # Silhouette and gap statistic need the 'cluster' package, which is a
  # suggested dependency. Drop them with a clear message rather than failing
  # part-way through with a bare "there is no package called" error.
  needs_cluster <- intersect(methods_to_run, c("silhouette", "gap"))
  if (length(needs_cluster) > 0 && !requireNamespace("cluster", quietly = TRUE)) {
    warning(sprintf(
      "Package 'cluster' is not installed, so %s skipped. Install with: install.packages(\"cluster\")",
      paste(needs_cluster, collapse = " and ")
    ))
    methods_to_run <- setdiff(methods_to_run, needs_cluster)
  }

  # Method 1: Elbow Method (K-means)
  if ("elbow" %in% methods_to_run && (cluster_method %in% c("kmeans", "both"))) {
    if (verbose) cat("\n1. Computing Elbow Method...\n")
    results$elbow <- compute_elbow_method(clustering_data, k_range, verbose)
    optimal_k$elbow <- results$elbow$optimal_k
  }

  # Method 2: Silhouette Score (K-means)
  if ("silhouette" %in% methods_to_run && (cluster_method %in% c("kmeans", "both"))) {
    if (verbose) cat("\n2. Computing Silhouette Scores...\n")
    results$silhouette <- compute_silhouette_method(clustering_data, k_range, verbose)
    optimal_k$silhouette <- results$silhouette$optimal_k
  }

  # Method 3: Gap Statistic (K-means)
  if ("gap" %in% methods_to_run && (cluster_method %in% c("kmeans", "both"))) {
    if (verbose) cat("\n3. Computing Gap Statistic...\n")
    results$gap <- compute_gap_statistic(clustering_data, k_range, n_boot, verbose)
    optimal_k$gap <- results$gap$optimal_k
  }

  # Method 4: BIC for GMM
  if ("bic" %in% methods_to_run && (cluster_method %in% c("gmm", "both"))) {
    if (verbose) cat("\n4. Computing BIC for GMM...\n")
    results$bic <- compute_gmm_bic(clustering_data, k_range, verbose)
    optimal_k$bic <- results$bic$optimal_k
  }

  # Combine recommendations
  recommended_k <- list(
    elbow = optimal_k$elbow,
    silhouette = optimal_k$silhouette,
    gap = optimal_k$gap,
    bic = optimal_k$bic,
    consensus = get_consensus_k(optimal_k)
  )

  # Generate plots
  if (plot) {
    if (verbose) cat("\nGenerating diagnostic plots...\n")
    diagnostic_plot <- create_clustering_diagnostic_plot(results, k_range, cluster_method)
    print(diagnostic_plot)
  } else {
    diagnostic_plot <- NULL
  }

  # Return results
  return(list(
    recommended_k = recommended_k,
    metrics = results,
    k_range = k_range,
    clustering_data = clustering_data,
    plot = diagnostic_plot,
    cluster_method = cluster_method
  ))
}

#' Extract clustering data from MicroFaceR object
#' @noRd
extract_clustering_data <- function(microface_obj, use, n_pcs, custom_data, verbose) {

  if (use == "pca") {
    if (is.null(microface_obj$reductions$pca)) {
      stop("PCA not found. Run ApplyPCA() first.")
    }

    embeddings <- microface_obj$reductions$pca$embeddings
    if (ncol(embeddings) < n_pcs) {
      warning(sprintf("Only %d PCs available. Using all.", ncol(embeddings)))
      n_pcs <- ncol(embeddings)
    }
    data <- embeddings[, 1:n_pcs, drop = FALSE]

    if (verbose) cat(sprintf("Using first %d PCA components\n", n_pcs))

  } else if (use == "features") {
    if (is.null(microface_obj$object$data)) {
      stop("Feature data not found.")
    }
    data <- as.matrix(microface_obj$object$data)

    if (verbose) cat(sprintf("Using %d raw features\n", ncol(data)))

  } else if (use == "custom") {
    if (is.null(custom_data)) {
      stop("custom_data must be provided when use = 'custom'")
    }
    data <- as.matrix(custom_data)

    if (verbose) cat(sprintf("Using custom data: %d cells x %d features\n",
                             nrow(data), ncol(data)))
  } else {
    stop("use must be 'pca', 'features', or 'custom'")
  }

  # Scale raw features, but never scale PCA embeddings. PCs are already centred
  # and their variances carry the ordering that makes them meaningful; z-scoring
  # them hands the last, noise-dominated PC the same weight as the first, so the
  # k suggested below would be chosen on noise. This mirrors the same fix in
  # .extract_clustering_data() in ClusterCells.R.
  if (use != "pca") {
    data <- scale(data, center = TRUE, scale = TRUE)
  } else if (verbose) {
    cat("PCA embeddings used unscaled\n")
  }

  # kmeans() and Mclust() both fail on NA/Inf. These diagnostics do not write
  # labels back to the object, so dropping the rows here is safe.
  valid_rows <- complete.cases(data) & rowSums(is.infinite(data)) == 0
  if (sum(!valid_rows) > 0) {
    if (verbose) cat(sprintf("Removed %d cells with NA/Inf\n", sum(!valid_rows)))
    data <- data[valid_rows, , drop = FALSE]
  }

  return(data)
}

#' Compute elbow method for optimal k
#' @noRd
compute_elbow_method <- function(data, k_range, verbose) {

  wss <- sapply(k_range, function(k) {
    if (verbose) cat(sprintf("  Testing k = %d...\n", k))
    km <- kmeans(data, centers = k, nstart = 25, iter.max = 100)
    return(km$tot.withinss)
  })

  # Find the elbow from the rate of change.
  #
  # wss falls as k grows, so diffs is negative and diffs_ratio compares each
  # drop with the one before it. The elbow is where the curve FLATTENS, that is
  # where a drop is small relative to the drop before it, so the ratio is at its
  # MINIMUM. which.max() picked the opposite point: the k where the fall steepens
  # most, which is the least elbow-like point on the curve.
  diffs <- diff(wss)
  diffs_ratio <- abs(diffs[-1] / diffs[-length(diffs)])
  optimal_k <- k_range[which.min(diffs_ratio) + 1]

  return(list(
    k_values = k_range,
    wss = wss,
    optimal_k = optimal_k
  ))
}

#' Compute silhouette scores for optimal k
#' @noRd
compute_silhouette_method <- function(data, k_range, verbose) {

  if (!requireNamespace("cluster", quietly = TRUE)) {
    stop("Package 'cluster' is required. Install with: install.packages('cluster')")
  }

  avg_silhouette <- sapply(k_range, function(k) {
    if (verbose) cat(sprintf("  Testing k = %d...\n", k))
    km <- kmeans(data, centers = k, nstart = 25, iter.max = 100)
    sil <- cluster::silhouette(km$cluster, dist(data))
    return(mean(sil[, 3]))
  })

  optimal_k <- k_range[which.max(avg_silhouette)]

  return(list(
    k_values = k_range,
    avg_silhouette = avg_silhouette,
    optimal_k = optimal_k
  ))
}

#' Compute gap statistic for optimal k
#' @noRd
compute_gap_statistic <- function(data, k_range, n_boot, verbose) {

  if (!requireNamespace("cluster", quietly = TRUE)) {
    stop("Package 'cluster' is required. Install with: install.packages('cluster')")
  }

  gap_result <- cluster::clusGap(
    data,
    FUN = kmeans,
    nstart = 25,
    K.max = max(k_range),
    B = n_boot,
    verbose = FALSE
  )

  # Find optimal k using the "first local maximum" method
  gap_values <- gap_result$Tab[, "gap"]
  se_values <- gap_result$Tab[, "SE.sim"]

  optimal_k <- cluster::maxSE(gap_values, se_values, method = "firstSEmax")

  return(list(
    k_values = 1:max(k_range),
    gap = gap_values,
    se = se_values,
    optimal_k = optimal_k
  ))
}

#' Compute BIC for GMM models
#' @noRd
compute_gmm_bic <- function(data, k_range, verbose) {

  if (!requireNamespace("mclust", quietly = TRUE)) {
    stop("Package 'mclust' is required for GMM. Install with: install.packages('mclust')")
  }

  # For high-dimensional data, use PCA first
  if (ncol(data) > 50) {
    if (verbose) cat("  Reducing dimensionality with PCA for GMM...\n")
    pca_result <- prcomp(data, center = TRUE, scale. = TRUE)
    data_reduced <- pca_result$x[, 1:min(50, ncol(data))]
    if (verbose) cat(sprintf("  Reduced to %d dimensions\n", ncol(data_reduced)))
  } else {
    data_reduced <- data
  }

  bic_values <- sapply(k_range, function(k) {
    if (verbose) cat(sprintf("  Testing k = %d...\n", k))

    # Try different covariance models
    tryCatch({
      # Use VVV model (unconstrained) for GMM
      gmm_fit <- mclust::Mclust(data_reduced, G = k, modelNames = "VVV",
                                verbose = FALSE)
      return(gmm_fit$bic)
    }, error = function(e) {
      if (verbose) cat(sprintf("    Warning: Could not fit GMM for k=%d\n", k))
      return(NA)
    })
  })

  # Remove NAs
  valid_idx <- !is.na(bic_values)
  if (sum(valid_idx) == 0) {
    stop("GMM fitting failed for all k values")
  }

  bic_values <- bic_values[valid_idx]
  k_range_valid <- k_range[valid_idx]
  optimal_k <- k_range_valid[which.max(bic_values)]

  return(list(
    k_values = k_range_valid,
    bic = bic_values,
    optimal_k = optimal_k
  ))
}

#' Get consensus optimal k from multiple methods
#' @noRd
get_consensus_k <- function(optimal_k) {

  valid_ks <- unlist(optimal_k[!sapply(optimal_k, is.null)])

  if (length(valid_ks) == 0) {
    return(NULL)
  }

  # Use median as consensus
  consensus <- round(median(valid_ks))

  # Also provide mode (most frequent)
  k_table <- table(valid_ks)
  mode_k <- as.numeric(names(k_table)[which.max(k_table)])

  return(list(
    median = consensus,
    mode = mode_k,
    all = valid_ks,
    n_methods = length(valid_ks)
  ))
}

#' Create diagnostic plot for clustering methods
#' @noRd
create_clustering_diagnostic_plot <- function(results, k_range, cluster_method) {

  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required for plotting")
  }

  plots <- list()

  # Elbow plot
  if (!is.null(results$elbow)) {
    p1 <- ggplot2::ggplot(data.frame(k = results$elbow$k_values,
                                     wss = results$elbow$wss),
                          ggplot2::aes(x = k, y = wss)) +
      ggplot2::geom_point(size = 2) +
      ggplot2::geom_line() +
      ggplot2::geom_vline(xintercept = results$elbow$optimal_k,
                          linetype = "dashed", color = "red") +
      ggplot2::labs(title = "Elbow Method",
                    x = "Number of Clusters (k)",
                    y = "Total Within-Cluster Sum of Squares") +
      ggplot2::theme_minimal() +
      ggplot2::annotate("text", x = results$elbow$optimal_k,
                        y = max(results$elbow$wss),
                        label = paste("k =", results$elbow$optimal_k),
                        color = "red", hjust = -0.2)
    plots$elbow <- p1
  }

  # Silhouette plot
  if (!is.null(results$silhouette)) {
    p2 <- ggplot2::ggplot(data.frame(k = results$silhouette$k_values,
                                     silhouette = results$silhouette$avg_silhouette),
                          ggplot2::aes(x = k, y = silhouette)) +
      ggplot2::geom_point(size = 2) +
      ggplot2::geom_line() +
      ggplot2::geom_vline(xintercept = results$silhouette$optimal_k,
                          linetype = "dashed", color = "blue") +
      ggplot2::labs(title = "Silhouette Score",
                    x = "Number of Clusters (k)",
                    y = "Average Silhouette Width") +
      ggplot2::theme_minimal() +
      ggplot2::annotate("text", x = results$silhouette$optimal_k,
                        y = max(results$silhouette$avg_silhouette),
                        label = paste("k =", results$silhouette$optimal_k),
                        color = "blue", hjust = -0.2)
    plots$silhouette <- p2
  }

  # Gap statistic plot
  if (!is.null(results$gap)) {
    gap_df <- data.frame(k = results$gap$k_values,
                         gap = results$gap$gap,
                         upper = results$gap$gap + results$gap$se,
                         lower = results$gap$gap - results$gap$se)

    p3 <- ggplot2::ggplot(gap_df, ggplot2::aes(x = k, y = gap)) +
      ggplot2::geom_point(size = 2) +
      ggplot2::geom_line() +
      ggplot2::geom_ribbon(ggplot2::aes(ymin = lower, ymax = upper), alpha = 0.2) +
      ggplot2::geom_vline(xintercept = results$gap$optimal_k,
                          linetype = "dashed", color = "green") +
      ggplot2::labs(title = "Gap Statistic",
                    x = "Number of Clusters (k)",
                    y = "Gap Value") +
      ggplot2::theme_minimal() +
      ggplot2::annotate("text", x = results$gap$optimal_k,
                        y = max(results$gap$gap),
                        label = paste("k =", results$gap$optimal_k),
                        color = "green", hjust = -0.2)
    plots$gap <- p3
  }

  # BIC plot for GMM
  if (!is.null(results$bic)) {
    p4 <- ggplot2::ggplot(data.frame(k = results$bic$k_values,
                                     bic = results$bic$bic),
                          ggplot2::aes(x = k, y = bic)) +
      ggplot2::geom_point(size = 2) +
      ggplot2::geom_line() +
      ggplot2::geom_vline(xintercept = results$bic$optimal_k,
                          linetype = "dashed", color = "purple") +
      ggplot2::labs(title = "GMM BIC Score",
                    x = "Number of Clusters (k)",
                    y = "Bayesian Information Criterion") +
      ggplot2::theme_minimal() +
      ggplot2::annotate("text", x = results$bic$optimal_k,
                        y = max(results$bic$bic, na.rm = TRUE),
                        label = paste("k =", results$bic$optimal_k),
                        color = "purple", hjust = -0.2)
    plots$bic <- p4
  }

  # Combine plots
  if (length(plots) == 1) {
    return(plots[[1]])
  } else if (length(plots) == 2) {
    if (requireNamespace("patchwork", quietly = TRUE)) {
      return(plots[[1]] + plots[[2]])
    }
  } else if (length(plots) >= 3) {
    if (requireNamespace("patchwork", quietly = TRUE)) {
      return((plots[[1]] + plots[[2]]) / (plots[[3]] + plots[[4]]))
    }
  }

  # Return first plot if patchwork not available
  return(plots[[1]])
}
