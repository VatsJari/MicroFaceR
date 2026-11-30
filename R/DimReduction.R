#' Apply Principal Component Analysis (PCA) to MicroFaceV2 Object
#'
#' @description Performs PCA on the assay matrix of a MicroFaceV2 object.
#' Computes principal components and stores them in the object for downstream analysis.
#' Automatically handles NA and infinite values by either removing or imputing them.
#'
#' @param microface_obj A MicroFaceV2 object created by \code{ProcessCellprofilerData}
#' @param n_pcs Number of principal components to compute. Default: 50
#' @param features Features to use for PCA. Can be:
#'   \itemize{
#'     \item{Character vector of specific feature names}
#'     \item{NULL to use all numeric features in assay matrix (default)}
#'     \item{"computed" to use only computed features}
#'     \item{"original" to use only original (non-computed) features}
#'   }
#' @param center Logical. Center the data? Default: TRUE (recommended)
#' @param scale Logical. Scale the data? Default: TRUE (recommended)
#' @param na.action How to handle NA values. Options:
#'   \itemize{
#'     \item{"omit": Remove cells with any NA values (default)}
#'     \item{"impute": Impute NA values with column median}
#'     \item{"fail": Throw an error if NAs are present}
#'   }
#' @param remove_infinite Logical. Remove infinite values? Default: TRUE
#' @param verbose Logical. Print progress messages? Default: TRUE
#'
#' @return Updated MicroFaceV2 object with PCA results stored in \code{$reductions$pca}
#' @export
#'
#' @examples
#' \dontrun{
#' # Basic PCA
#' microglia <- ApplyPCA(microglia)
#'
#' # PCA with specific number of components
#' microglia <- ApplyPCA(microglia, n_pcs = 30)
#'
#' # PCA using only computed features
#' microglia <- ApplyPCA(microglia, features = "computed")
#'
#' # PCA with NA imputation
#' microglia <- ApplyPCA(microglia, na.action = "impute")
#'
#' # Access PCA results
#' pca_results <- microglia$reductions$pca
#' head(pca_results$embeddings)  # Cell embeddings
#' head(pca_results$loadings)    # Feature loadings
#' pca_results$variance_explained  # Variance per PC
#' }
ApplyPCA <- function(microface_obj,
                     n_pcs = 50,
                     features = NULL,
                     center = TRUE,
                     scale = TRUE,
                     na.action = "omit",
                     remove_infinite = TRUE,
                     verbose = TRUE) {

  if (!inherits(microface_obj, "MicroFaceV2")) {
    stop("Input must be a MicroFaceV2 object")
  }

  log_msg <- function(...) {
    if (verbose) message(paste0("[MicroFaceV2] ", ...))
  }

  # Check if assay matrix exists
  if (is.null(microface_obj$object$assay) || ncol(microface_obj$object$assay) == 0) {
    stop("No assay matrix found. Run ProcessCellprofilerData() first.")
  }

  # Get data for PCA
  assay_data <- microface_obj$object$assay

  # Subset features if specified
  if (!is.null(features)) {
    if (is.character(features)) {
      if (length(features) == 1) {
        if (features == "computed") {
          # Use only computed features
          computed_features <- microface_obj$object$computed_features
          if (is.null(computed_features) || ncol(computed_features) == 0) {
            stop("No computed features found. Set compute_features=TRUE in ProcessCellprofilerData()")
          }
          feature_names <- colnames(computed_features)
        } else if (features == "original") {
          # Use only original (non-computed) features
          computed_features <- microface_obj$object$computed_features
          if (!is.null(computed_features) && ncol(computed_features) > 0) {
            feature_names <- setdiff(colnames(microface_obj$object$data),
                                     colnames(computed_features))
          } else {
            feature_names <- colnames(microface_obj$object$data)
          }
        } else {
          # Use specific feature names
          feature_names <- features
        }
      } else {
        # Multiple specific features
        feature_names <- features
      }

      # Check which features exist in assay
      available_features <- intersect(feature_names, colnames(assay_data))
      if (length(available_features) == 0) {
        stop("None of the specified features found in assay matrix.")
      }

      # Subset the data
      assay_data <- assay_data[, available_features, drop = FALSE]
      log_msg(sprintf("Using %d specified features for PCA", length(available_features)))
    }
  }

  # Check data dimensions
  n_cells <- nrow(assay_data)
  n_features <- ncol(assay_data)

  if (n_cells == 0 || n_features == 0) {
    stop("No data available for PCA.")
  }

  # 1. CHECK FOR NA AND INFINITE VALUES --------------------------------------
  log_msg("Checking data quality...")

  # Check for infinite values
  has_infinite <- any(is.infinite(assay_data))
  if (has_infinite && remove_infinite) {
    # Replace infinite values with NA
    assay_data[is.infinite(assay_data)] <- NA
    log_msg("  Replaced infinite values with NA")
  } else if (has_infinite) {
    warning("Data contains infinite values which may cause PCA to fail. Consider setting remove_infinite = TRUE")
  }

  # Check for NA values
  has_na <- any(is.na(assay_data))
  na_count <- sum(is.na(assay_data))

  if (has_na) {
    log_msg(sprintf("  Found %d NA values (%.2f%% of data)",
                    na_count, na_count / (n_cells * n_features) * 100))

    if (na.action == "fail") {
      stop("Data contains NA values. Use na.action = 'omit' or 'impute'")
    } else if (na.action == "omit") {
      # Remove cells with any NA values
      cells_without_na <- complete.cases(assay_data)
      cells_removed <- sum(!cells_without_na)

      if (cells_removed > 0) {
        assay_data <- assay_data[cells_without_na, , drop = FALSE]
        log_msg(sprintf("  Removed %d cells with NA values (%.1f%% of cells)",
                        cells_removed, cells_removed / n_cells * 100))

        # Store which cells were kept
        kept_cells <- which(cells_without_na)
        removed_cells <- which(!cells_without_na)
      }
    } else if (na.action == "impute") {
      # Impute NA values with column median
      log_msg("  Imputing NA values with column medians...")

      # Function to impute column
      impute_column <- function(x) {
        if (any(is.na(x))) {
          x[is.na(x)] <- median(x, na.rm = TRUE)
        }
        return(x)
      }

      # Apply imputation to each column
      assay_data <- apply(assay_data, 2, impute_column)

      # Check if imputation was successful
      if (any(is.na(assay_data))) {
        warning("Some NA values could not be imputed (all values in column may be NA)")
        # Remove columns that are all NA
        all_na_cols <- apply(assay_data, 2, function(x) all(is.na(x)))
        if (any(all_na_cols)) {
          assay_data <- assay_data[, !all_na_cols, drop = FALSE]
          log_msg(sprintf("  Removed %d columns that were all NA", sum(all_na_cols)))
        }
      }
    } else {
      stop("na.action must be one of: 'omit', 'impute', or 'fail'")
    }
  } else {
    log_msg("  No NA values found")
  }

  # 2. CHECK FOR ZERO-VARIANCE FEATURES --------------------------------------
  # Remove features with zero or near-zero variance
  col_var <- apply(assay_data, 2, var, na.rm = TRUE)
  zero_var_features <- which(col_var == 0 | is.na(col_var))

  if (length(zero_var_features) > 0) {
    log_msg(sprintf("  Removing %d features with zero variance", length(zero_var_features)))
    assay_data <- assay_data[, -zero_var_features, drop = FALSE]
  }

  # Update dimensions after cleaning
  n_cells <- nrow(assay_data)
  n_features <- ncol(assay_data)

  if (n_cells == 0) {
    stop("No cells remaining after data cleaning.")
  }

  if (n_features == 0) {
    stop("No features remaining after data cleaning.")
  }

  # Adjust n_pcs if necessary
  max_pcs <- min(n_cells, n_features)
  if (n_pcs > max_pcs) {
    n_pcs <- max_pcs
    log_msg(sprintf("  Reducing n_pcs to %d (max possible given data dimensions)", n_pcs))
  }

  log_msg(sprintf("Performing PCA on %d cells × %d features", n_cells, n_features))

  # 3. PERFORM PCA ------------------------------------------------------------
  log_msg("Computing PCA...")

  # Check for any remaining issues
  if (any(is.na(assay_data))) {
    stop("Data still contains NA values after cleaning. Try different na.action setting.")
  }

  if (any(is.infinite(assay_data)) && remove_infinite) {
    stop("Data still contains infinite values. Check your data.")
  }

  # Perform PCA using prcomp
  pca_result <- tryCatch({
    stats::prcomp(assay_data,
                  center = center,
                  scale. = scale,
                  rank. = n_pcs)
  }, error = function(e) {
    # Provide more informative error message
    if (grepl("infinite or missing values", e$message)) {
      stop(sprintf("PCA failed: %s\nCheck for NA/infinite values in your data. Current NA count: %d, Infinite count: %d",
                   e$message,
                   sum(is.na(assay_data)),
                   sum(is.infinite(assay_data))))
    } else {
      stop(sprintf("PCA failed: %s", e$message))
    }
  })

  # 4. CALCULATE AND STORE RESULTS --------------------------------------------
  # Calculate variance explained
  sdev <- pca_result$sdev
  variance_explained <- (sdev^2) / sum(pca_result$sdev^2)
  cumulative_variance <- cumsum(variance_explained)

  # Create embeddings dataframe with proper row names
  embeddings_df <- as.data.frame(pca_result$x)
  if (exists("kept_cells")) {
    # Create full embedding matrix with NAs for removed cells
    full_embeddings <- matrix(NA,
                              nrow = length(cells_without_na),
                              ncol = ncol(embeddings_df))
    rownames(full_embeddings) <- rownames(microface_obj$object$assay)
    full_embeddings[kept_cells, ] <- as.matrix(embeddings_df)
    colnames(full_embeddings) <- colnames(embeddings_df)
    embeddings_df <- as.data.frame(full_embeddings)
  }

  # Store results in a structured format
  pca_output <- list(
    embeddings = embeddings_df,  # Cell embeddings
    loadings = as.data.frame(pca_result$rotation),  # Feature loadings
    center = if (center) pca_result$center else NULL,
    scale = if (scale) pca_result$scale else NULL,
    sdev = sdev,
    variance_explained = variance_explained,
    cumulative_variance = cumulative_variance,
    total_variance = sum(pca_result$sdev^2),
    parameters = list(
      n_pcs = n_pcs,
      n_cells_original = if (exists("cells_without_na")) length(cells_without_na) else n_cells,
      n_cells_used = n_cells,
      n_features_original = ncol(microface_obj$object$assay),
      n_features_used = n_features,
      features_used = colnames(assay_data),
      center = center,
      scale = scale,
      na.action = na.action,
      remove_infinite = remove_infinite
    ),
    quality_control = list(
      na_count = if (exists("na_count")) na_count else 0,
      cells_removed = if (exists("cells_removed")) cells_removed else 0,
      zero_var_features_removed = if (exists("zero_var_features")) length(zero_var_features) else 0,
      kept_cells = if (exists("kept_cells")) kept_cells else 1:n_cells,
      removed_cells = if (exists("removed_cells")) removed_cells else NULL
    )
  )

  # Initialize reductions list if it doesn't exist
  if (is.null(microface_obj$reductions)) {
    microface_obj$reductions <- list()
  }

  # Store PCA results
  microface_obj$reductions$pca <- pca_output

  # Print summary
  log_msg("PCA completed successfully!")
  log_msg(sprintf("  PCs computed: %d", n_pcs))
  log_msg(sprintf("  Total variance captured: %.1f%%",
                  sum(variance_explained) * 100))
  log_msg(sprintf("  Variance in PC1: %.1f%%", variance_explained[1] * 100))
  log_msg(sprintf("  Variance in PC2: %.1f%%", variance_explained[2] * 100))

  # QC summary
  if (exists("cells_removed") && cells_removed > 0) {
    log_msg(sprintf("  QC: Removed %d cells (%.1f%%) due to NA values",
                    cells_removed, cells_removed / pca_output$parameters$n_cells_original * 100))
  }

  if (exists("zero_var_features") && length(zero_var_features) > 0) {
    log_msg(sprintf("  QC: Removed %d zero-variance features",
                    length(zero_var_features)))
  }

  # Suggest elbow point if more than 5 PCs
  if (n_pcs >= 5) {
    elbow <- which.max(diff(cumulative_variance[1:min(10, n_pcs)]))
    log_msg(sprintf("  Suggested elbow point: PC%d (%.1f%% cumulative variance)",
                    elbow, cumulative_variance[elbow] * 100))
  }

  return(microface_obj)
}

#' Check Data Quality Before PCA
#'
#' @description Diagnostic function to check for data quality issues that might
#' affect PCA performance.
#'
#' @param microface_obj A MicroFaceV2 object
#' @param features Features to check. NULL checks all features.
#' @param plot Logical. Create diagnostic plots? Default: TRUE
#'
#' @return List with quality metrics
#' @export
#'
#' @examples
#' \dontrun{
#' # Check data quality
#' qc <- CheckPCAQuality(microglia)
#'
#' # Check specific features
#' qc <- CheckPCAQuality(microglia, features = c("Area_cell", "RI"))
#' }
CheckPCAQuality <- function(microface_obj, features = NULL, plot = TRUE) {
  if (!inherits(microface_obj, "MicroFaceV2")) {
    stop("Input must be a MicroFaceV2 object")
  }

  if (is.null(microface_obj$object$assay) || ncol(microface_obj$object$assay) == 0) {
    stop("No assay matrix found.")
  }

  # Get data
  assay_data <- microface_obj$object$assay

  # Subset features if specified
  if (!is.null(features)) {
    available_features <- intersect(features, colnames(assay_data))
    if (length(available_features) == 0) {
      stop("None of the specified features found.")
    }
    assay_data <- assay_data[, available_features, drop = FALSE]
  }

  # Calculate quality metrics
  qc_metrics <- list(
    n_cells = nrow(assay_data),
    n_features = ncol(assay_data),
    na_count = sum(is.na(assay_data)),
    infinite_count = sum(is.infinite(assay_data)),
    na_percentage = sum(is.na(assay_data)) / (nrow(assay_data) * ncol(assay_data)) * 100,
    zero_variance_features = names(which(apply(assay_data, 2, var, na.rm = TRUE) == 0)),
    feature_means = colMeans(assay_data, na.rm = TRUE),
    feature_sds = apply(assay_data, 2, sd, na.rm = TRUE),
    feature_ranges = apply(assay_data, 2, function(x) {
      if (all(is.na(x))) return(c(NA, NA))
      range(x, na.rm = TRUE)
    })
  )

  # Print summary
  cat("Data Quality Check for PCA\n")
  cat("==========================\n")
  cat(sprintf("Cells: %d\n", qc_metrics$n_cells))
  cat(sprintf("Features: %d\n", qc_metrics$n_features))
  cat(sprintf("NA values: %d (%.2f%%)\n",
              qc_metrics$na_count, qc_metrics$na_percentage))
  cat(sprintf("Infinite values: %d\n", qc_metrics$infinite_count))
  cat(sprintf("Zero-variance features: %d\n", length(qc_metrics$zero_variance_features)))

  if (length(qc_metrics$zero_variance_features) > 0) {
    cat("  Features with zero variance:\n")
    for (feat in qc_metrics$zero_variance_features) {
      cat(sprintf("    - %s\n", feat))
    }
  }

  # Create diagnostic plots if requested
  if (plot && requireNamespace("ggplot2", quietly = TRUE)) {
    # Plot 1: NA distribution
    na_by_feature <- colSums(is.na(assay_data))
    na_df <- data.frame(
      feature = names(na_by_feature),
      na_count = na_by_feature,
      stringsAsFactors = FALSE
    )

    p1 <- ggplot2::ggplot(na_df, ggplot2::aes(x = reorder(feature, -na_count), y = na_count)) +
      ggplot2::geom_bar(stat = "identity", fill = "steelblue") +
      ggplot2::theme_minimal() +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)) +
      ggplot2::labs(x = "Feature", y = "NA Count",
                    title = "NA Values by Feature")

    # Plot 2: Feature variance
    var_by_feature <- apply(assay_data, 2, var, na.rm = TRUE)
    var_df <- data.frame(
      feature = names(var_by_feature),
      variance = var_by_feature,
      stringsAsFactors = FALSE
    )

    p2 <- ggplot2::ggplot(var_df, ggplot2::aes(x = reorder(feature, -variance), y = variance)) +
      ggplot2::geom_bar(stat = "identity", fill = "darkred") +
      ggplot2::theme_minimal() +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)) +
      ggplot2::labs(x = "Feature", y = "Variance",
                    title = "Feature Variance")

    # Plot 3: Correlation heatmap (if not too many features)
    if (ncol(assay_data) <= 30) {
      cor_matrix <- cor(assay_data, use = "pairwise.complete.obs")
      if (requireNamespace("pheatmap", quietly = TRUE)) {
        pheatmap::pheatmap(cor_matrix,
                           main = "Feature Correlation Matrix",
                           fontsize_row = 8,
                           fontsize_col = 8)
      }
    }

    # Show plots
    print(p1)
    print(p2)
  }

  invisible(qc_metrics)
}

#' Clean Assay Matrix
#'
#' @description Clean the assay matrix by removing or imputing problematic values.
#' Useful as a preprocessing step before PCA or other analyses.
#'
#' @param microface_obj A MicroFaceV2 object
#' @param remove_na Logical. Remove cells with NA values? Default: TRUE
#' @param impute_na Logical. Impute NA values with median? Default: FALSE
#' @param remove_infinite Logical. Remove infinite values? Default: TRUE
#' @param remove_zero_var Logical. Remove zero-variance features? Default: TRUE
#' @param verbose Logical. Print progress messages? Default: TRUE
#'
#' @return Updated MicroFaceV2 object with cleaned assay matrix
#' @export
#'
#' @examples
#' \dontrun{
#' # Clean data
#' microglia <- CleanAssayMatrix(microglia)
#'
#' # Clean with imputation
#' microglia <- CleanAssayMatrix(microglia, remove_na = FALSE, impute_na = TRUE)
#' }
CleanAssayMatrix <- function(microface_obj,
                             remove_na = TRUE,
                             impute_na = FALSE,
                             remove_infinite = TRUE,
                             remove_zero_var = TRUE,
                             verbose = TRUE) {

  if (!inherits(microface_obj, "MicroFaceV2")) {
    stop("Input must be a MicroFaceV2 object")
  }

  log_msg <- function(...) {
    if (verbose) message(paste0("[MicroFaceV2] ", ...))
  }

  if (is.null(microface_obj$object$assay)) {
    stop("No assay matrix found.")
  }

  assay_data <- microface_obj$object$assay
  original_dims <- dim(assay_data)

  log_msg(sprintf("Starting with %d cells × %d features", original_dims[1], original_dims[2]))

  # 1. Handle infinite values
  if (remove_infinite) {
    has_infinite <- any(is.infinite(assay_data))
    if (has_infinite) {
      assay_data[is.infinite(assay_data)] <- NA
      log_msg("Converted infinite values to NA")
    }
  }

  # 2. Handle NA values
  has_na <- any(is.na(assay_data))
  if (has_na) {
    na_count <- sum(is.na(assay_data))
    log_msg(sprintf("Found %d NA values (%.2f%%)", na_count,
                    na_count / prod(original_dims) * 100))

    if (remove_na && impute_na) {
      warning("Both remove_na and impute_na are TRUE. Will remove cells first, then impute remaining NAs.")
    }

    if (remove_na) {
      # Remove cells with any NA values
      cells_to_keep <- complete.cases(assay_data)
      cells_removed <- sum(!cells_to_keep)

      if (cells_removed > 0) {
        assay_data <- assay_data[cells_to_keep, , drop = FALSE]
        log_msg(sprintf("Removed %d cells with NA values", cells_removed))

        # Also subset metadata if it exists
        if (!is.null(microface_obj$object$metadata) &&
            nrow(microface_obj$object$metadata) == original_dims[1]) {
          microface_obj$object$metadata <- microface_obj$object$metadata[cells_to_keep, , drop = FALSE]
        }

        # Update computed features if they exist
        if (!is.null(microface_obj$object$computed_features) &&
            nrow(microface_obj$object$computed_features) == original_dims[1]) {
          microface_obj$object$computed_features <- microface_obj$object$computed_features[cells_to_keep, , drop = FALSE]
        }

        # Update data if it exists
        if (!is.null(microface_obj$object$data) &&
            nrow(microface_obj$object$data) == original_dims[1]) {
          microface_obj$object$data <- microface_obj$object$data[cells_to_keep, , drop = FALSE]
        }
      }
    }

    # Check for remaining NAs
    has_na <- any(is.na(assay_data))
    if (has_na && impute_na) {
      # Impute remaining NAs with column median
      log_msg("Imputing remaining NA values with column medians")

      impute_column <- function(x) {
        if (any(is.na(x))) {
          x[is.na(x)] <- median(x, na.rm = TRUE)
        }
        return(x)
      }

      assay_data <- apply(assay_data, 2, impute_column)
    }
  }

  # 3. Remove zero-variance features
  if (remove_zero_var) {
    col_var <- apply(assay_data, 2, var, na.rm = TRUE)
    zero_var_cols <- which(col_var == 0 | is.na(col_var))

    if (length(zero_var_cols) > 0) {
      assay_data <- assay_data[, -zero_var_cols, drop = FALSE]
      log_msg(sprintf("Removed %d zero-variance features", length(zero_var_cols)))
    }
  }

  # 4. Final check
  final_dims <- dim(assay_data)
  cells_removed <- original_dims[1] - final_dims[1]
  features_removed <- original_dims[2] - final_dims[2]

  log_msg(sprintf("Cleaning complete: %d cells × %d features", final_dims[1], final_dims[2]))
  log_msg(sprintf("  Cells removed: %d (%.1f%%)", cells_removed, cells_removed / original_dims[1] * 100))
  log_msg(sprintf("  Features removed: %d (%.1f%%)", features_removed, features_removed / original_dims[2] * 100))

  # Update the assay matrix
  microface_obj$object$assay <- assay_data

  # Store cleaning information
  microface_obj$object$assay_cleaning <- list(
    original_dims = original_dims,
    final_dims = final_dims,
    cells_removed = cells_removed,
    features_removed = features_removed,
    remove_na = remove_na,
    impute_na = impute_na,
    remove_infinite = remove_infinite,
    remove_zero_var = remove_zero_var
  )

  return(microface_obj)
}





#' Apply UMAP Dimensionality Reduction to MicroFaceV2 Object
#'
#' @description Performs UMAP (Uniform Manifold Approximation and Projection)
#' on a MicroFaceV2 object. Can run UMAP on PCA embeddings or directly on features.
#'
#' @param microface_obj A MicroFaceV2 object
#' @param reduction Which reduction to use as input. Options:
#'   \itemize{
#'     \item{"pca": Use PCA embeddings (default)}
#'     \item{"features": Use the scaled assay matrix directly}
#'   }
#' @param n_neighbors Size of local neighborhood for UMAP. Default: 30
#' @param n_components Number of UMAP dimensions to compute. Default: 2
#' @param min_dist Minimum distance between points in low-dimensional space.
#'   Smaller values result in more clustered embeddings. Default: 0.3
#' @param metric Distance metric to use. Default: "euclidean"
#' @param spread Effective scale of embedded points. Default: 1.0
#' @param seed Random seed for reproducibility. Default: 42
#' @param verbose Logical. Print progress messages? Default: TRUE
#'
#' @return Updated MicroFaceV2 object with UMAP results stored in \code{$reductions$umap}
#' @export
#'
#' @examples
#' \dontrun{
#' # UMAP on PCA (recommended)
#' microglia <- ApplyPCA(microglia)
#' microglia <- ApplyUMAP(microglia)
#'
#' # UMAP directly on features (no PCA)
#' microglia <- ApplyUMAP(microglia, reduction = "features")
#'
#' # Custom UMAP parameters
#' microglia <- ApplyUMAP(microglia,
#'                       n_neighbors = 15,
#'                       min_dist = 0.1,
#'                       n_components = 3)
#'
#' # Access UMAP results
#' umap_results <- microglia$reductions$umap
#' head(umap_results$embeddings)
#' }
ApplyUMAP <- function(microface_obj,
                      reduction = "pca",
                      n_neighbors = 30,
                      n_components = 2,
                      min_dist = 0.3,
                      metric = "euclidean",
                      spread = 1.0,
                      seed = 42,
                      verbose = TRUE) {

  if (!inherits(microface_obj, "MicroFaceV2")) {
    stop("Input must be a MicroFaceV2 object")
  }

  log_msg <- function(...) {
    if (verbose) message(paste0("[MicroFaceV2] ", ...))
  }

  # Check if uwot package is available
  if (!requireNamespace("uwot", quietly = TRUE)) {
    stop("Package 'uwot' is required for UMAP. Please install it: install.packages('uwot')")
  }

  # Get input data based on reduction type
  if (reduction == "pca") {
    if (is.null(microface_obj$reductions$pca)) {
      stop("PCA not found. Run ApplyPCA() first or use reduction = 'features'")
    }
    input_data <- as.matrix(microface_obj$reductions$pca$embeddings)
    log_msg(sprintf("Using PCA embeddings (%d cells × %d PCs) for UMAP",
                    nrow(input_data), ncol(input_data)))
  } else if (reduction == "features") {
    if (is.null(microface_obj$object$assay) || ncol(microface_obj$object$assay) == 0) {
      stop("No assay matrix found. Run ProcessCellprofilerData() first.")
    }
    input_data <- microface_obj$object$assay
    log_msg(sprintf("Using feature matrix (%d cells × %d features) for UMAP",
                    nrow(input_data), ncol(input_data)))
  } else {
    stop("reduction must be either 'pca' or 'features'")
  }

  # Set seed for reproducibility
  set.seed(seed)

  log_msg("Running UMAP...")
  log_msg(sprintf("  Parameters: n_neighbors=%d, min_dist=%.2f, n_components=%d",
                  n_neighbors, min_dist, n_components))

  # Run UMAP
  umap_result <- uwot::umap(input_data,
                            n_neighbors = n_neighbors,
                            n_components = n_components,
                            min_dist = min_dist,
                            metric = metric,
                            spread = spread,
                            verbose = verbose,
                            ret_model = TRUE)

  # Extract embeddings
  if (n_components == 2) {
    colnames(umap_result$embedding) <- c("UMAP_1", "UMAP_2")
  } else if (n_components == 3) {
    colnames(umap_result$embedding) <- c("UMAP_1", "UMAP_2", "UMAP_3")
  } else {
    colnames(umap_result$embedding) <- paste0("UMAP_", 1:n_components)
  }

  # Store results
  umap_output <- list(
    embeddings = as.data.frame(umap_result$embedding),
    parameters = list(
      reduction = reduction,
      n_neighbors = n_neighbors,
      n_components = n_components,
      min_dist = min_dist,
      metric = metric,
      spread = spread,
      seed = seed
    ),
    model = umap_result
  )

  # Initialize reductions list if needed
  if (is.null(microface_obj$reductions)) {
    microface_obj$reductions <- list()
  }

  # Store UMAP results
  microface_obj$reductions$umap <- umap_output

  log_msg("UMAP completed successfully!")
  log_msg(sprintf("  UMAP dimensions: %d", n_components))
  log_msg(sprintf("  Output stored in microface_obj$reductions$umap"))

  return(microface_obj)
}

#' Apply t-SNE Dimensionality Reduction to MicroFaceV2 Object
#'
#' @description Performs t-Distributed Stochastic Neighbor Embedding (t-SNE)
#' on a MicroFaceV2 object. Can run t-SNE on PCA embeddings or directly on features.
#'
#' @param microface_obj A MicroFaceV2 object
#' @param reduction Which reduction to use as input. Options:
#'   \itemize{
#'     \item{"pca": Use PCA embeddings (default)}
#'     \item{"features": Use the scaled assay matrix directly}
#'   }
#' @param perplexity Perplexity parameter (typically 5-50). Default: 30
#' @param n_components Number of t-SNE dimensions to compute. Default: 2
#' @param max_iter Maximum number of iterations. Default: 1000
#' @param theta Speed/accuracy trade-off (0 = exact, higher = faster). Default: 0.5
#' @param seed Random seed for reproducibility. Default: 42
#' @param verbose Logical. Print progress messages? Default: TRUE
#'
#' @return Updated MicroFaceV2 object with t-SNE results stored in \code{$reductions$tsne}
#' @export
#'
#' @examples
#' \dontrun{
#' # t-SNE on PCA (recommended)
#' microglia <- ApplyPCA(microglia)
#' microglia <- ApplyTSNE(microglia)
#'
#' # t-SNE directly on features
#' microglia <- ApplyTSNE(microglia, reduction = "features")
#'
#' # Custom t-SNE parameters
#' microglia <- ApplyTSNE(microglia,
#'                       perplexity = 20,
#'                       max_iter = 2000,
#'                       n_components = 3)
#'
#' # Access t-SNE results
#' tsne_results <- microglia$reductions$tsne
#' head(tsne_results$embeddings)
#' }
ApplyTSNE <- function(microface_obj,
                      reduction = "pca",
                      perplexity = 30,
                      n_components = 2,
                      max_iter = 1000,
                      theta = 0.5,
                      seed = 42,
                      verbose = TRUE) {

  if (!inherits(microface_obj, "MicroFaceV2")) {
    stop("Input must be a MicroFaceV2 object")
  }

  log_msg <- function(...) {
    if (verbose) message(paste0("[MicroFaceV2] ", ...))
  }

  # Check if Rtsne package is available
  if (!requireNamespace("Rtsne", quietly = TRUE)) {
    stop("Package 'Rtsne' is required for t-SNE. Please install it: install.packages('Rtsne')")
  }

  # Get input data based on reduction type
  if (reduction == "pca") {
    if (is.null(microface_obj$reductions$pca)) {
      stop("PCA not found. Run ApplyPCA() first or use reduction = 'features'")
    }
    input_data <- as.matrix(microface_obj$reductions$pca$embeddings)
    log_msg(sprintf("Using PCA embeddings (%d cells × %d PCs) for t-SNE",
                    nrow(input_data), ncol(input_data)))
  } else if (reduction == "features") {
    if (is.null(microface_obj$object$assay) || ncol(microface_obj$object$assay) == 0) {
      stop("No assay matrix found. Run ProcessCellprofilerData() first.")
    }
    input_data <- microface_obj$object$assay
    log_msg(sprintf("Using feature matrix (%d cells × %d features) for t-SNE",
                    nrow(input_data), ncol(input_data)))
  } else {
    stop("reduction must be either 'pca' or 'features'")
  }

  # Check perplexity
  n_cells <- nrow(input_data)
  if (perplexity >= n_cells) {
    perplexity <- floor((n_cells - 1) / 3)
    log_msg(sprintf("Adjusting perplexity to %d (max for %d cells)", perplexity, n_cells))
  }

  # Set seed for reproducibility
  set.seed(seed)

  log_msg("Running t-SNE...")
  log_msg(sprintf("  Parameters: perplexity=%d, max_iter=%d, n_components=%d",
                  perplexity, max_iter, n_components))

  # Run t-SNE
  tsne_result <- Rtsne::Rtsne(input_data,
                              dims = n_components,
                              perplexity = perplexity,
                              theta = theta,
                              max_iter = max_iter,
                              verbose = verbose,
                              check_duplicates = FALSE)

  # Create embeddings dataframe
  if (n_components == 2) {
    colnames(tsne_result$Y) <- c("tSNE_1", "tSNE_2")
  } else if (n_components == 3) {
    colnames(tsne_result$Y) <- c("tSNE_1", "tSNE_2", "tSNE_3")
  } else {
    colnames(tsne_result$Y) <- paste0("tSNE_", 1:n_components)
  }

  # Store results
  tsne_output <- list(
    embeddings = as.data.frame(tsne_result$Y),
    parameters = list(
      reduction = reduction,
      perplexity = perplexity,
      n_components = n_components,
      max_iter = max_iter,
      theta = theta,
      seed = seed,
      n_cells = n_cells
    ),
    model = tsne_result
  )

  # Initialize reductions list if needed
  if (is.null(microface_obj$reductions)) {
    microface_obj$reductions <- list()
  }

  # Store t-SNE results
  microface_obj$reductions$tsne <- tsne_output

  log_msg("t-SNE completed successfully!")
  log_msg(sprintf("  Final error: %.4f", tsne_result$itercosts[length(tsne_result$itercosts)]))
  log_msg(sprintf("  Output stored in microface_obj$reductions$tsne"))

  return(microface_obj)
}

