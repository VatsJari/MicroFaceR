#' Cluster Cells Using Gaussian Mixture Models (GMM) or K-means
#'
#' @description Perform clustering on cells using GMM (default) or K-means.
#' GMM provides probabilistic cluster assignments with uncertainty estimates.
#'
#' @param microface_obj A MicroFaceR object
#' @param method Clustering method. Options: "gmm" (default), "kmeans"
#' @param use What to use for clustering. Options: "pca", "features", "custom"
#' @param var_threshold Variance explained threshold for selecting number of PCs
#' @param n_pcs Manual number of PCA components (overrides var_threshold)
#' @param n_clusters Number of clusters. If NULL and method="gmm", Mclust automatically
#'   selects optimal number using BIC. If a single number, fits exactly that many clusters.
#' @param g_range Range of clusters to test when n_clusters = NULL (G = min:max)
#' @param use_bic_selection Logical. When n_clusters = NULL, use BIC to select optimal
#'   number of clusters? If FALSE, fits all models and reports BIC without auto-selection.
#'   Default: TRUE
#' @param uncertainty_threshold Filter cells with uncertainty > this value
#' @param filter_low_confidence Logical. Remove low confidence cells?
#' @param gmm_modelType Type of GMM covariance model
#' @param nstart Number of random starts for K-means
#' @param iter_max Maximum iterations for K-means
#' @param seed Random seed
#' @param verbose Logical. Print progress messages?
#'
#' @return MicroFaceR object with clustering results
#' @export
#'
#' @examples
#' \dontrun{
#' # Auto-select clusters using BIC
#' microglia <- ClusterCells(microglia, method = "gmm")
#'
#' # Force exactly 8 clusters
#' microglia <- ClusterCells(microglia, method = "gmm", n_clusters = 8)
#'
#' # Fit multiple G values without auto-selection
#' microglia <- ClusterCells(microglia, method = "gmm", g_range = 2:10, use_bic_selection = FALSE)
#' }
ClusterCells <- function(microface_obj,
                         method = "gmm",
                         use = "pca",
                         var_threshold = 0.85,
                         n_pcs = NULL,
                         n_clusters = NULL,
                         g_range = 1:20,
                         use_bic_selection = TRUE,
                         uncertainty_threshold = 0.3,
                         filter_low_confidence = TRUE,
                         gmm_modelType = "VVV",
                         nstart = 25,
                         iter_max = 100,
                         seed = 42,
                         verbose = TRUE) {

  if (!inherits(microface_obj, "MicroFaceR")) {
    stop("Input must be a MicroFaceR object")
  }

  if (!method %in% c("gmm", "kmeans")) {
    stop("method must be 'gmm' or 'kmeans'")
  }

  set.seed(seed)

  if (verbose) {
    cat("\n", paste(rep("=", 60), collapse = ""), "\n")
    cat(toupper(method), "CLUSTERING\n")
    cat(paste(rep("=", 60), collapse = ""), "\n")
  }

  # Step 1: Extract and prepare data
  if (verbose) cat("\n[1/5] Preparing data for clustering...\n")

  extracted <- .extract_clustering_data(microface_obj, use, n_pcs, NULL, verbose)
  raw_data <- extracted$data

  # .extract_clustering_data() drops cells carrying NA/Inf. Those cells must be
  # dropped from the object as well. Otherwise metadata, data, assay and the
  # embeddings keep their original length while the cluster labels come back
  # shorter, and every label is silently offset against the cell it describes.
  if (any(!extracted$valid_rows)) {
    if (verbose) {
      cat(sprintf("  Dropping %d cell(s) with NA/Inf from the object so every slot stays aligned\n",
                  sum(!extracted$valid_rows)))
    }
    microface_obj <- .subset_cells(microface_obj, which(extracted$valid_rows))
  }

  if (verbose) {
    cat(sprintf("  Data dimensions: %d cells x %d features\n",
                nrow(raw_data), ncol(raw_data)))
  }

  # Step 2: For GMM with PCA, determine how many PCs to cluster on
  if (method == "gmm" && use == "pca") {
    if (verbose) cat("\n[2/5] Determining number of PCs...\n")

    # The variance decomposition is read from the PCA that ApplyPCA() already
    # computed and stored.
    #
    # A second prcomp() must NOT be run here. The previous implementation
    # z-scored the PCA embeddings in .extract_clustering_data() and then ran
    # prcomp(scale. = TRUE) on the result. Two things go wrong. Scaling destroys
    # the variance ordering that makes PCs meaningful, so noise in PC30 is given
    # the same weight as signal in PC1. And the correlation matrix of
    # uncorrelated unit-variance columns is close to the identity, so every
    # eigenvalue comes out roughly equal and var_threshold selects an arbitrary
    # fraction of a meaningless rotation instead of a real variance cut.
    variance_explained <- microface_obj$reductions$pca$variance_explained
    cum_variance <- microface_obj$reductions$pca$cumulative_variance

    if (is.null(variance_explained) || is.null(cum_variance)) {
      stop("The stored PCA carries no variance decomposition. Re-run ApplyPCA().")
    }

    # raw_data holds the first ncol(raw_data) PCs, so truncate to match.
    n_available <- ncol(raw_data)
    variance_explained <- variance_explained[seq_len(n_available)]
    cum_variance <- cum_variance[seq_len(n_available)]

    if (is.null(n_pcs)) {
      optimal_n_pcs <- which(cum_variance >= var_threshold)[1]
      if (is.na(optimal_n_pcs)) {
        optimal_n_pcs <- n_available
      }
      if (verbose) {
        cat(sprintf("  Using %d PCs (explains %.1f%% of variance)\n",
                    optimal_n_pcs, cum_variance[optimal_n_pcs] * 100))
      }
    } else {
      optimal_n_pcs <- min(n_pcs, n_available)
      if (verbose) {
        cat(sprintf("  Using specified %d PCs (explains %.1f%% of variance)\n",
                    optimal_n_pcs, cum_variance[optimal_n_pcs] * 100))
      }
    }

    # Cluster on the stored PC embeddings themselves, unscaled.
    clustering_data <- raw_data[, seq_len(optimal_n_pcs), drop = FALSE]

    # Store PCA info
    pca_info <- list(
      n_pcs = optimal_n_pcs,
      var_threshold = var_threshold,
      variance_explained = variance_explained[seq_len(optimal_n_pcs)],
      cumulative_variance = cum_variance[optimal_n_pcs],
      loadings = microface_obj$reductions$pca$loadings,
      source = "ApplyPCA embeddings, unscaled; no second PCA"
    )

  } else if (method == "gmm" && use != "pca") {
    clustering_data <- raw_data
    optimal_n_pcs <- ncol(clustering_data)
    pca_info <- NULL
    if (verbose) {
      cat(sprintf("\n[2/5] Using all %d dimensions for clustering\n", optimal_n_pcs))
    }
  } else if (method == "kmeans") {
    clustering_data <- raw_data
    optimal_n_pcs <- NULL
    pca_info <- NULL
    if (verbose) cat("\n[2/5] Data prepared for K-means\n")
  }

  # Step 3: Run clustering
  if (method == "gmm") {
    if (verbose) cat("\n[3/5] Running GMM clustering...\n")

    if (!requireNamespace("mclust", quietly = TRUE)) {
      stop("Package 'mclust' is required for GMM. Install with: install.packages('mclust')")
    }

    # Determine G parameter for Mclust
    if (is.null(n_clusters)) {
      if (use_bic_selection) {
        # Auto-select number of clusters using BIC
        if (verbose) cat(sprintf("  Automatically selecting number of clusters using BIC (G = %d:%d)...\n",
                                 min(g_range), max(g_range)))
        gmm_result <- mclust::Mclust(clustering_data,
                                     G = g_range,
                                     modelNames = gmm_modelType,
                                     verbose = FALSE)
        n_clusters_selected <- gmm_result$G
        if (verbose) {
          cat(sprintf("  Selected %d clusters (BIC = %.2f)\n", n_clusters_selected, gmm_result$bic))
        }
      } else {
        # Fit all models in g_range without automatic selection
        if (verbose) cat(sprintf("  Fitting models for G = %d:%d (no BIC selection)...\n",
                                 min(g_range), max(g_range)))

        # Fit models for each G and store results
        gmm_results_list <- list()
        best_bic <- -Inf
        best_result <- NULL

        for (g in g_range) {
          if (verbose) cat(sprintf("    Fitting G = %d...\n", g))
          result <- tryCatch({
            mclust::Mclust(clustering_data,
                           G = g,
                           modelNames = gmm_modelType,
                           verbose = FALSE)
          }, error = function(e) {
            if (verbose) cat(sprintf("      Failed: %s\n", e$message))
            return(NULL)
          })

          if (!is.null(result)) {
            gmm_results_list[[as.character(g)]] <- result
            if (result$bic > best_bic) {
              best_bic <- result$bic
              best_result <- result
            }
          }
        }

        if (is.null(best_result)) {
          stop("GMM fitting failed for all G values")
        }

        gmm_result <- best_result
        n_clusters_selected <- gmm_result$G

        if (verbose) {
          cat(sprintf("\n  Best model: G = %d (BIC = %.2f)\n", n_clusters_selected, best_bic))
          cat("  All BIC values:\n")
          for (g in names(gmm_results_list)) {
            cat(sprintf("    G = %s: BIC = %.2f\n", g, gmm_results_list[[g]]$bic))
          }
        }
      }
    } else {
      # Use specified number of clusters
      if (verbose) cat(sprintf("  Using specified number of clusters: G = %d\n", n_clusters))
      gmm_result <- mclust::Mclust(clustering_data,
                                   G = n_clusters,
                                   modelNames = gmm_modelType,
                                   verbose = FALSE)
      n_clusters_selected <- n_clusters
    }

    cluster_labels <- gmm_result$classification
    uncertainty <- gmm_result$uncertainty

    if (verbose) {
      cat(sprintf("  Model: %s\n", gmm_result$modelName))
      cat(sprintf("  BIC: %.2f\n", gmm_result$bic))
      cat(sprintf("  Log-likelihood: %.2f\n", gmm_result$loglik))
      cat("\n  Cluster sizes (before filtering):\n")
      print(table(cluster_labels))
      cat(sprintf("\n  Uncertainty summary (before filtering):\n"))
      print(summary(uncertainty))
    }

    # Step 4: Filter low confidence cells
    if (filter_low_confidence && !is.null(uncertainty_threshold)) {
      if (verbose) cat("\n[4/5] Filtering low confidence cells...\n")

      keep_idx <- which(uncertainty <= uncertainty_threshold)
      n_removed <- length(cluster_labels) - length(keep_idx)
      n_kept <- length(keep_idx)

      if (verbose) {
        cat(sprintf("  Uncertainty threshold: %.2f\n", uncertainty_threshold))
        cat(sprintf("  Keeping %d / %d cells (%.1f%%)\n",
                    n_kept, length(cluster_labels),
                    100 * n_kept / length(cluster_labels)))
        if (n_removed > 0) {
          cat(sprintf("  Removed %d low-confidence cells\n", n_removed))
        }
      }

      if (n_removed > 0) {
        cluster_labels_filt <- cluster_labels[keep_idx]
        uncertainty_filt <- uncertainty[keep_idx]
        clustering_data_filt <- clustering_data[keep_idx, , drop = FALSE]
        microface_obj <- .subset_cells(microface_obj, keep_idx)
      } else {
        cluster_labels_filt <- cluster_labels
        uncertainty_filt <- uncertainty
        clustering_data_filt <- clustering_data
      }
    } else {
      cluster_labels_filt <- cluster_labels
      uncertainty_filt <- uncertainty
      clustering_data_filt <- clustering_data
      if (verbose) cat("\n[4/5] Skipping filtering step\n")
    }

    # Step 5: Store results
    if (verbose) cat("\n[5/5] Storing results...\n")

    microface_obj$clusters <- list(
      method = "gmm",
      timestamp = Sys.time(),
      parameters = list(
        use = use,
        var_threshold = if(use == "pca" && is.null(n_pcs)) var_threshold else NULL,
        n_pcs = if(use == "pca") optimal_n_pcs else NULL,
        n_clusters = n_clusters_selected,
        g_range = if(is.null(n_clusters)) g_range else NULL,
        use_bic_selection = if(is.null(n_clusters)) use_bic_selection else NULL,
        uncertainty_threshold = if(filter_low_confidence) uncertainty_threshold else NULL,
        filter_low_confidence = filter_low_confidence,
        gmm_modelType = gmm_modelType,
        seed = seed
      ),
      optimal_n_pcs = if(use == "pca") optimal_n_pcs else NULL,
      pca_info = pca_info,
      gmm = list(
        clusters = cluster_labels_filt,
        uncertainty = uncertainty_filt,
        modelName = gmm_result$modelName,
        BIC = gmm_result$bic,
        loglik = gmm_result$loglik,
        parameters = gmm_result$parameters,
        z = gmm_result$z
      )
    )

    # Add to metadata
    microface_obj$object$metadata$gmm_cluster <- as.factor(cluster_labels_filt)
    microface_obj$object$metadata$gmm_uncertainty <- uncertainty_filt

    if (verbose) {
      cat("\n", paste(rep("=", 60), collapse = ""), "\n")
      cat("GMM CLUSTERING COMPLETE\n")
      cat(paste(rep("=", 60), collapse = ""), "\n")
      cat(sprintf("\nFinal results:\n"))
      cat(sprintf("  Cells after filtering: %d\n", length(cluster_labels_filt)))
      cat(sprintf("  Number of clusters: %d\n", n_clusters_selected))
      cat(sprintf("  Average uncertainty: %.3f\n", mean(uncertainty_filt)))
      cat("\nFinal cluster sizes:\n")
      print(table(cluster_labels_filt))
    }

  } else if (method == "kmeans") {
    # K-means clustering
    if (verbose) cat("\n[3/4] Running K-means clustering...\n")

    if (is.null(n_clusters)) {
      if (verbose) cat("  No n_clusters specified. Using default k = 5\n")
      n_clusters <- 5
    }

    kmeans_result <- kmeans(clustering_data,
                            centers = n_clusters,
                            nstart = nstart,
                            iter.max = iter_max)

    cluster_labels <- kmeans_result$cluster

    if (verbose) {
      cat(sprintf("  Between SS / Total SS: %.2f%%\n",
                  100 * kmeans_result$betweenss / kmeans_result$totss))
      cat("\n  Cluster sizes:\n")
      print(table(cluster_labels))
    }

    if (verbose) cat("\n[4/4] Storing results...\n")

    microface_obj$clusters <- list(
      method = "kmeans",
      timestamp = Sys.time(),
      parameters = list(
        use = use,
        n_pcs = if(use == "pca") n_pcs else NULL,
        n_clusters = n_clusters,
        nstart = nstart,
        iter_max = iter_max,
        seed = seed
      ),
      kmeans = list(
        clusters = cluster_labels,
        centers = kmeans_result$centers,
        withinss = kmeans_result$withinss,
        totss = kmeans_result$totss,
        tot_withinss = kmeans_result$tot.withinss,
        betweenss = kmeans_result$betweenss,
        size = kmeans_result$size,
        iter = kmeans_result$iter
      )
    )

    microface_obj$object$metadata$kmeans_cluster <- as.factor(cluster_labels)

    if (verbose) {
      cat("\n", paste(rep("=", 60), collapse = ""), "\n")
      cat("K-MEANS CLUSTERING COMPLETE\n")
      cat(paste(rep("=", 60), collapse = ""), "\n")
      cat(sprintf("\nFinal results:\n"))
      cat(sprintf("  Number of clusters: %d\n", n_clusters))
      cat("\nCluster sizes:\n")
      print(table(cluster_labels))
    }
  }

  # Cluster labels, metadata and every other per-cell slot must agree in length.
  .validate_alignment(microface_obj, context = "ClusterCells", strict = TRUE)

  return(microface_obj)
}

# =============================================================================
# INTERNAL HELPER FUNCTIONS (not exported)
# =============================================================================

#' Extract clustering data from MicroFaceR object
#' @keywords internal
.extract_clustering_data <- function(microface_obj, use, n_pcs, custom_data, verbose) {

  if (use == "pca") {
    if (is.null(microface_obj$reductions$pca)) {
      stop("PCA not found. Run ApplyPCA() first.")
    }

    # Get embeddings - handle both matrix and dataframe
    embeddings <- microface_obj$reductions$pca$embeddings

    # Convert to matrix if it's a dataframe
    if (is.data.frame(embeddings)) {
      embeddings <- as.matrix(embeddings)
    }

    # Check if we have embeddings
    if (is.null(embeddings) || ncol(embeddings) == 0) {
      stop("PCA embeddings are empty. Check your PCA results.")
    }

    # Determine number of PCs to use
    # FIXED: Handle NULL n_pcs properly
    if (is.null(n_pcs)) {
      # Use all PCs when n_pcs is NULL
      n_pcs_use <- ncol(embeddings)
      if (verbose) {
        cat(sprintf("  Using all %d PCA components\n", n_pcs_use))
      }
    } else {
      # Use specified number of PCs
      n_pcs_use <- min(n_pcs, ncol(embeddings))
      if (verbose) {
        cat(sprintf("  Using first %d PCA components\n", n_pcs_use))
      }
      if (n_pcs_use < n_pcs && verbose) {
        warning(sprintf("Only %d PCs available. Using all.", ncol(embeddings)))
      }
    }

    data <- embeddings[, 1:n_pcs_use, drop = FALSE]

  } else if (use == "features") {
    if (is.null(microface_obj$object$data)) {
      stop("Feature data not found.")
    }
    data <- as.matrix(microface_obj$object$data)

    if (verbose) cat(sprintf("  Using %d raw features\n", ncol(data)))

  } else if (use == "custom") {
    if (is.null(custom_data)) {
      stop("custom_data must be provided when use = 'custom'")
    }
    data <- as.matrix(custom_data)

    if (verbose) cat(sprintf("  Using custom data: %d cells x %d features\n",
                             nrow(data), ncol(data)))
  } else {
    stop("use must be 'pca', 'features', or 'custom'")
  }

  # Scale raw features onto a common scale, but never scale PCA embeddings.
  #
  # PCs are already centred, and their variances are exactly the information
  # that orders them. z-scoring them gives the last, noise-dominated PC the same
  # weight as the first, which is the defect that made clustering on "pca"
  # effectively cluster on noise.
  if (use != "pca") {
    data <- scale(data, center = TRUE, scale = TRUE)
  } else if (verbose) {
    cat("  PCA embeddings used unscaled (scaling would flatten the variance ordering)\n")
  }

  # Check for NA/Inf. valid_rows is returned alongside the data so that the
  # caller can drop exactly the same cells from the object; dropping them here
  # alone leaves the object and the cluster labels in different index spaces.
  valid_rows <- complete.cases(data) & rowSums(is.infinite(data)) == 0
  if (sum(!valid_rows) > 0) {
    if (verbose) cat(sprintf("  Removed %d cells with NA/Inf\n", sum(!valid_rows)))
    data <- data[valid_rows, , drop = FALSE]
  }

  return(list(data = data, valid_rows = valid_rows))
}

#' Helper function to subset cells in MicroFaceR object
#' @keywords internal
.subset_cells <- function(microface_obj, keep_idx) {

  if (is.logical(keep_idx)) {
    keep_idx <- which(keep_idx)
  }

  # Subset data
  if (!is.null(microface_obj$object$data)) {
    microface_obj$object$data <- microface_obj$object$data[keep_idx, , drop = FALSE]
  }

  if (!is.null(microface_obj$object$metadata)) {
    microface_obj$object$metadata <- microface_obj$object$metadata[keep_idx, , drop = FALSE]
  }

  if (!is.null(microface_obj$object$computed_features)) {
    microface_obj$object$computed_features <- microface_obj$object$computed_features[keep_idx, , drop = FALSE]
  }

  if (!is.null(microface_obj$object$assay)) {
    microface_obj$object$assay <- microface_obj$object$assay[keep_idx, , drop = FALSE]
  }

  # Subset reductions if they exist
  if (!is.null(microface_obj$reductions$pca)) {
    if (!is.null(microface_obj$reductions$pca$embeddings)) {
      if (is.data.frame(microface_obj$reductions$pca$embeddings)) {
        microface_obj$reductions$pca$embeddings <- microface_obj$reductions$pca$embeddings[keep_idx, , drop = FALSE]
      } else {
        microface_obj$reductions$pca$embeddings <- microface_obj$reductions$pca$embeddings[keep_idx, , drop = FALSE]
      }
    }
  }

  if (!is.null(microface_obj$reductions$umap)) {
    if (!is.null(microface_obj$reductions$umap$embeddings)) {
      microface_obj$reductions$umap$embeddings <- microface_obj$reductions$umap$embeddings[keep_idx, , drop = FALSE]
    }
  }

  if (!is.null(microface_obj$reductions$tsne)) {
    if (!is.null(microface_obj$reductions$tsne$embeddings)) {
      microface_obj$reductions$tsne$embeddings <- microface_obj$reductions$tsne$embeddings[keep_idx, , drop = FALSE]
    }
  }

  # Cluster assignments are per-cell too. Before this was handled, subsetting an
  # object that already carried clusters (a re-run, or low-confidence filtering)
  # left the cluster vectors at the old length while every other slot shrank.
  if (!is.null(microface_obj$clusters$gmm$clusters)) {
    microface_obj$clusters$gmm$clusters <-
      microface_obj$clusters$gmm$clusters[keep_idx]
  }
  if (!is.null(microface_obj$clusters$gmm$uncertainty)) {
    microface_obj$clusters$gmm$uncertainty <-
      microface_obj$clusters$gmm$uncertainty[keep_idx]
  }
  if (!is.null(microface_obj$clusters$gmm$z)) {
    microface_obj$clusters$gmm$z <-
      microface_obj$clusters$gmm$z[keep_idx, , drop = FALSE]
  }
  if (!is.null(microface_obj$clusters$kmeans$clusters)) {
    microface_obj$clusters$kmeans$clusters <-
      microface_obj$clusters$kmeans$clusters[keep_idx]
  }

  # Subsetting touches every per-cell slot; a slot missed here is a silent
  # desynchronisation, so check before handing the object back.
  .validate_alignment(microface_obj, context = ".subset_cells", strict = TRUE)

  return(microface_obj)
}
