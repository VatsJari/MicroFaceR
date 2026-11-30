#' Process CellProfiler Outputs with Custom Merge Columns
#'
#' This is the main workhorse function for processing CellProfiler data.
#' It merges soma and cell data, cleans columns, detects images and their dimensions,
#' applies scale bar conversion (if provided), computes derived features,
#' and builds the MicroFaceV2 object.
#'
#' @param soma_file Path to soma measurements file
#' @param cell_file Path to cell measurements file
#' @param merge_cols_soma Character vector of column names from soma data to merge on
#' @param merge_cols_cell Character vector of column names from cell data to merge on
#' @param metadata Optional metadata (data.frame, file path, or column names)
#' @param remove_patterns Patterns to remove from column names (default: c("CenterMass", "Edge"))
#' @param keep_coordinates Keep X/Y coordinates in metadata? Default: TRUE
#' @param coordinate_cols Spatial coordinate column names (default: c("Center_X_soma.1", "Center_Y_soma.1"))
#' @param compute_features Compute derived morphological features? Default: TRUE
#' @param scale_bar Conversion factor from pixels to microns (µm/pixel). Default: NULL
#' @param verbose Print progress messages? Default: TRUE
#' @param suffix_soma Suffix to add to soma column names
#' @param suffix_cell Suffix to add to cell column names
#' @param delim Delimiter for input files ("auto", "\\t", ",")
#' @param image_path Optional manual path to background image
#' @param image_column_patterns Patterns to identify image path/file columns
#'
#' @return A MicroFaceV2 object (list with class "MicroFaceV2")
#' @export
ProcessCPDataMergeCol <- function(soma_file,
                                  cell_file,
                                  merge_cols_soma,
                                  merge_cols_cell,
                                  metadata = NULL,
                                  remove_patterns = c("CenterMass", "Edge"),
                                  keep_coordinates = TRUE,
                                  coordinate_cols = c("Center_X_soma.1", "Center_Y_soma.1"),
                                  compute_features = TRUE,
                                  scale_bar = NULL,
                                  verbose = TRUE,
                                  suffix_soma = "_soma",
                                  suffix_cell = "_cell",
                                  delim = "auto",
                                  image_path = NULL,
                                  image_column_patterns = c("PathName", "FileName")) {

  # ---------- Define log_msg FIRST ----------
  log_msg <- function(...) {
    if (verbose) message(paste0("[MicroFaceV2] ", ...))
  }
  # ------------------------------------------

  # Initialize result structure
  result <- list(
    raw_soma = NULL,
    raw_cell = NULL,
    merged_data = NULL,
    filtered_data = NULL,
    object = list(
      metadata = NULL,
      data = NULL,
      computed_features = NULL,
      assay = NULL,
      feature_info = NULL
    ),
    images = NULL,
    parameters = list(
      soma_file = soma_file,
      cell_file = cell_file,
      merge_cols_soma = merge_cols_soma,
      merge_cols_cell = merge_cols_cell,
      remove_patterns = remove_patterns,
      coordinate_cols = coordinate_cols,
      scale_bar = scale_bar
    )
  )

  if (!is.null(scale_bar)) {
    log_msg(sprintf("Scale bar provided: 1 pixel = %.4f µm", scale_bar))
    log_msg("  Length measurements will be multiplied by scale_bar")
    log_msg("  Area measurements will be multiplied by scale_bar^2")
    log_msg("  Coordinate columns will NOT be scaled (they remain in pixels)")
  }

  # Determine delimiter
  if (delim == "auto") {
    if (grepl("\\.csv$", soma_file, ignore.case = TRUE)) {
      delim <- ","
    } else {
      delim <- "\t"
    }
  }

  # ==========================================================================
  # STEP 1: LOAD DATA
  # ==========================================================================
  log_msg("Step 1/8: Loading data files...")

  tryCatch({
    if (!file.exists(soma_file)) {
      stop(sprintf("Soma file not found: %s", soma_file))
    }
    result$raw_soma <- readr::read_delim(soma_file, delim = delim,
                                         escape_double = FALSE, trim_ws = TRUE)

    if (!file.exists(cell_file)) {
      stop(sprintf("Cell file not found: %s", cell_file))
    }
    result$raw_cell <- readr::read_delim(cell_file, delim = delim,
                                         escape_double = FALSE, trim_ws = TRUE)

    log_msg(sprintf("  Loaded %d rows from soma file", nrow(result$raw_soma)))
    log_msg(sprintf("  Loaded %d rows from cell file", nrow(result$raw_cell)))

  }, error = function(e) {
    stop(sprintf("Error loading data files: %s", e$message))
  })

  # ==========================================================================
  # STEP 2: VALIDATE MERGE COLUMNS (case‑insensitive matching)
  # ==========================================================================
  log_msg("Step 2/8: Validating merge columns...")

  adjust_colnames <- function(df, target_cols) {
    for (i in seq_along(target_cols)) {
      target <- target_cols[i]
      if (!target %in% colnames(df)) {
        match_idx <- grep(paste0("^", target, "$"), colnames(df), ignore.case = TRUE)
        if (length(match_idx) == 1) {
          colnames(df)[match_idx] <- target
        }
      }
    }
    return(df)
  }

  result$raw_soma <- adjust_colnames(result$raw_soma, merge_cols_soma)
  result$raw_cell <- adjust_colnames(result$raw_cell, merge_cols_cell)

  missing_soma <- setdiff(merge_cols_soma, colnames(result$raw_soma))
  missing_cell <- setdiff(merge_cols_cell, colnames(result$raw_cell))
  if (length(missing_soma) > 0) {
    stop(sprintf("Missing merge columns in soma data: %s", paste(missing_soma, collapse = ", ")))
  }
  if (length(missing_cell) > 0) {
    stop(sprintf("Missing merge columns in cell data: %s", paste(missing_cell, collapse = ", ")))
  }

  # ==========================================================================
  # STEP 3: RENAME COLUMNS – ADD SUFFIX TO ALL COLUMNS
  # ==========================================================================
  log_msg("Step 3/8: Adding suffixes to all columns...")

  add_suffix_all <- function(df, suffix) {
    colnames(df) <- paste0(colnames(df), suffix)
    return(df)
  }

  result$raw_soma <- add_suffix_all(result$raw_soma, suffix_soma)
  result$raw_cell <- add_suffix_all(result$raw_cell, suffix_cell)

  merge_cols_soma_suffixed <- paste0(merge_cols_soma, suffix_soma)
  merge_cols_cell_suffixed <- paste0(merge_cols_cell, suffix_cell)

  # ==========================================================================
  # STEP 4: MERGE DATA
  # ==========================================================================
  log_msg("Step 4/8: Merging soma and cell data...")

  if (!all(merge_cols_cell_suffixed %in% colnames(result$raw_cell))) {
    stop("Suffixed merge columns not found in cell data.")
  }
  if (!all(merge_cols_soma_suffixed %in% colnames(result$raw_soma))) {
    stop("Suffixed merge columns not found in soma data.")
  }

  result$merged_data <- merge(
    result$raw_cell, result$raw_soma,
    by.x = merge_cols_cell_suffixed,
    by.y = merge_cols_soma_suffixed,
    all = TRUE
  )

  log_msg(sprintf("  Merged data: %d rows, %d columns",
                  nrow(result$merged_data), ncol(result$merged_data)))

  # ==========================================================================
  # STEP 5: CLEAN COLUMN NAMES (remove common prefixes)
  # ==========================================================================
  log_msg("Step 5/8: Cleaning column names...")

  colnames(result$merged_data) <- gsub("^AreaShape_", "", colnames(result$merged_data))
  colnames(result$merged_data) <- gsub("^Intensity_", "", colnames(result$merged_data))
  colnames(result$merged_data) <- gsub("^Location_", "", colnames(result$merged_data))
  colnames(result$merged_data) <- gsub("^Neighbors_", "", colnames(result$merged_data))
  colnames(result$merged_data) <- gsub("^Texture_", "", colnames(result$merged_data))

  # ==========================================================================
  # STEP 5.5: RENAME SPECIFIC SKELETON COLUMNS (BEFORE FILTERING)
  # ==========================================================================
  log_msg("Step 5.5/8: Renaming specific skeleton columns...")

  rename_mapping <- list(
    # Old skeleton column names -> new names
    "ObjectSkeleton_NumberBranchEnds_MorphologicalSkeleton_Iba_soma" = "Endpoints",
    "ObjectSkeleton_NumberNonTrunkBranches_MorphologicalSkeleton_Iba_soma" = "Non_Trunk_Branch",
    "ObjectSkeleton_NumberTrunks_MorphologicalSkeleton_Iba_soma" = "Trunk_Branch",
    "ObjectSkeleton_TotalObjectSkeletonLength_MorphologicalSkeleton_Iba_soma" = "Skeleton_Length"
  )

  # Apply renaming
  for (old_name in names(rename_mapping)) {
    if (old_name %in% colnames(result$merged_data)) {
      # Store the new name to use later in metadata exclusions
      new_name <- rename_mapping[[old_name]]
      colnames(result$merged_data)[colnames(result$merged_data) == old_name] <- new_name
      log_msg(sprintf("  Renamed '%s' to '%s'", old_name, new_name))
    }
  }

  # ==========================================================================
  # STEP 6: FILTER COLUMNS
  # ==========================================================================
  log_msg("Step 6/8: Filtering columns...")

  # Remove columns matching remove_patterns
  pattern_regex <- paste(remove_patterns, collapse = "|")
  cols_to_keep <- !grepl(pattern_regex, colnames(result$merged_data), ignore.case = TRUE)
  result$filtered_data <- result$merged_data[, cols_to_keep, drop = FALSE]

  # ---- REMOVE ALL UNWANTED COORDINATE COLUMNS (_X_, _Y_, _Z_) ----
  coord_pattern <- "_(X|Y|Z)_"
  coord_cols_to_remove <- grep(coord_pattern, colnames(result$filtered_data),
                               ignore.case = TRUE, value = TRUE)
  coord_cols_to_keep <- intersect(coordinate_cols, colnames(result$filtered_data))
  coord_cols_to_remove <- setdiff(coord_cols_to_remove, coord_cols_to_keep)

  if (length(coord_cols_to_remove) > 0) {
    result$filtered_data <- result$filtered_data[, !colnames(result$filtered_data) %in% coord_cols_to_remove, drop = FALSE]
    log_msg(sprintf("  Removed %d unwanted coordinate columns (kept only: %s)",
                    length(coord_cols_to_remove),
                    paste(coord_cols_to_keep, collapse = ", ")))
  }

  # Remove additional unwanted columns (these are always removed)
  columns_to_remove <- c(
    "Center_X_soma", "Center_Z_soma", "Center_Y_soma",
    "Center_X_cell", "Center_Z_cell", "Center_Y_cell",
    "MADOG_Iba_cell", "MaxX_OG_Iba_cell", "MaxY_OG_Iba_cell", "MaxZ_OG_Iba_cell",
    "MaxZ_OG_Iba_soma", "MaxY_OG_Iba_soma", "MaxX_OG_Iba_soma",
    "Number_Object_Number_soma"
  )
  existing_to_remove <- intersect(columns_to_remove, colnames(result$filtered_data))
  if (length(existing_to_remove) > 0) {
    result$filtered_data <- result$filtered_data[, !colnames(result$filtered_data) %in% existing_to_remove, drop = FALSE]
  }

  # ==========================================================================
  # STEP 6.5: DETECT IMAGE PATHS AND DIMENSIONS (using merged_data)
  # ==========================================================================
  log_msg("Step 6.5/8: Detecting image paths and dimensions...")

  all_cols <- colnames(result$merged_data)

  # ---- Image path detection ----
  path_cols <- grep(paste0("^", image_column_patterns[1]), all_cols, value = TRUE, ignore.case = TRUE)
  file_cols <- grep(paste0("^", image_column_patterns[2]), all_cols, value = TRUE, ignore.case = TRUE)

  if (!is.null(image_path)) {
    if (!file.exists(image_path)) {
      warning(sprintf("Manual image_path '%s' does not exist.", image_path))
    }
    result$images <- list(
      full_path = image_path,
      path_name = NA,
      file_name = basename(image_path),
      image_number = NA
    )
    log_msg(sprintf("  Using manual image path: %s", image_path))
  } else if (length(path_cols) > 0 && length(file_cols) > 0) {
    get_suffix <- function(col, prefix) {
      suffix <- sub(paste0("^", prefix, "_?"), "", col, ignore.case = TRUE)
      if (suffix == col) suffix <- ""
      return(suffix)
    }
    path_suffixes <- sapply(path_cols, function(x) get_suffix(x, image_column_patterns[1]))
    file_suffixes <- sapply(file_cols, function(x) get_suffix(x, image_column_patterns[2]))
    common_suffix <- intersect(path_suffixes, file_suffixes)

    if (length(common_suffix) > 0) {
      suffix <- common_suffix[1]
      path_col <- path_cols[which(path_suffixes == suffix)[1]]
      file_col <- file_cols[which(file_suffixes == suffix)[1]]

      path_vals <- result$merged_data[[path_col]]
      file_vals <- result$merged_data[[file_col]]
      full_paths <- file.path(path_vals, file_vals)
      unique_paths <- unique(full_paths)

      if (length(unique_paths) == 1) {
        result$images <- list(
          full_path = unique_paths[1],
          path_name = unique(path_vals)[1],
          file_name = unique(file_vals)[1],
          image_number = NA
        )
        log_msg(sprintf("  Detected single image: %s", unique_paths[1]))
      } else {
        result$images <- list(
          unique_paths = unique_paths,
          path_column = path_col,
          file_column = file_col,
          full_paths_per_cell = full_paths,
          default_path = unique_paths[1]
        )
        log_msg(sprintf("  Detected %d unique images. Use 'image_number' in PlotImageSpatial.", length(unique_paths)))
      }
    } else {
      warning("Could not pair PathName and FileName columns.")
    }
  } else {
    warning("No PathName or FileName columns found for image detection.")
  }

  # ---- Image dimension detection ----
  width_cols <- grep("^Width_", all_cols, value = TRUE, ignore.case = TRUE)
  height_cols <- grep("^Height_", all_cols, value = TRUE, ignore.case = TRUE)

  img_width <- NULL
  img_height <- NULL
  if (length(width_cols) > 0 && length(height_cols) > 0) {
    get_suffix <- function(col) {
      parts <- strsplit(col, "_")[[1]]
      if (length(parts) > 1) paste(parts[-1], collapse = "_") else ""
    }
    w_suffixes <- sapply(width_cols, get_suffix)
    h_suffixes <- sapply(height_cols, get_suffix)
    common <- intersect(w_suffixes, h_suffixes)
    if (length(common) > 0) {
      suffix <- common[1]
      w_col <- width_cols[which(w_suffixes == suffix)[1]]
      h_col <- height_cols[which(h_suffixes == suffix)[1]]
      img_width <- unique(result$merged_data[[w_col]])[1]
      img_height <- unique(result$merged_data[[h_col]])[1]
      log_msg(sprintf("  Detected image dimensions: %d × %d pixels", img_width, img_height))
    }
  }

  if (!is.null(result$images)) {
    result$images$width <- img_width
    result$images$height <- img_height
  } else {
    result$images <- list(width = img_width, height = img_height)
  }

  # ==========================================================================
  # STEP 6.6: APPLY SCALE BAR CONVERSION (DO NOT SCALE COORDINATES)
  # ==========================================================================
  if (!is.null(scale_bar)) {
    log_msg("Step 6.6/8: Applying scale bar conversion...")

    length_patterns <- c("Perimeter", "Diameter", "Length", "Width",
                         "MajorAxisLength", "MinorAxisLength",
                         "MaxFeretDiameter", "MinFeretDiameter",
                         "Radius", "Distance", "Skeleton_Length")
    area_patterns <- c("Area", "Cyto_Area")

    length_cols <- grep(paste(length_patterns, collapse = "|"),
                        colnames(result$filtered_data),
                        ignore.case = TRUE, value = TRUE)
    area_cols <- grep(paste(area_patterns, collapse = "|"),
                      colnames(result$filtered_data),
                      ignore.case = TRUE, value = TRUE)

    coord_pattern <- paste(coordinate_cols, collapse = "|")
    length_cols <- setdiff(length_cols, grep(coord_pattern, length_cols, value = TRUE))

    if (length(length_cols) > 0) {
      for (col in length_cols) {
        result$filtered_data[[col]] <- result$filtered_data[[col]] * scale_bar
      }
      log_msg(sprintf("  Scaled %d length/distance columns (× %.4f)",
                      length(length_cols), scale_bar))
    }

    if (length(area_cols) > 0) {
      scale_area <- scale_bar^2
      for (col in area_cols) {
        result$filtered_data[[col]] <- result$filtered_data[[col]] * scale_area
      }
      log_msg(sprintf("  Scaled %d area columns (× %.6f)",
                      length(area_cols), scale_area))
    }

    log_msg("  Coordinate columns remain in pixels (not scaled)")
  }

  # ==========================================================================
  # STEP 7: COMPUTE DERIVED FEATURES
  # ==========================================================================
  if (compute_features) {
    log_msg("Step 7/8: Computing derived features...")

    computed <- data.frame(row.names = 1:nrow(result$filtered_data))

    if ("Perimeter_cell" %in% colnames(result$filtered_data) &&
        "Area_cell" %in% colnames(result$filtered_data)) {
      computed$RI <- (result$filtered_data$Perimeter_cell / result$filtered_data$Area_cell) /
        (2 * sqrt(pi / result$filtered_data$Area_cell))
    }

    if ("Area_cell" %in% colnames(result$filtered_data) &&
        "Area_soma" %in% colnames(result$filtered_data)) {
      computed$area_ratio <- result$filtered_data$Area_cell / result$filtered_data$Area_soma
    }

    if ("MaxFeretDiameter_cell" %in% colnames(result$filtered_data) &&
        "MinFeretDiameter_cell" %in% colnames(result$filtered_data)) {
      computed$Length_Width_Ratio_cell <- result$filtered_data$MaxFeretDiameter_cell /
        result$filtered_data$MinFeretDiameter_cell
    }

    if ("MajorAxisLength_cell" %in% colnames(result$filtered_data) &&
        "MinorAxisLength_cell" %in% colnames(result$filtered_data)) {
      computed$Aspect_Ratio_cell <- result$filtered_data$MajorAxisLength_cell /
        result$filtered_data$MinorAxisLength_cell
    }

    if ("Area_cell" %in% colnames(result$filtered_data) &&
        "Area_soma" %in% colnames(result$filtered_data)) {
      computed$Cyto_Area <- result$filtered_data$Area_cell - result$filtered_data$Area_soma
    }

    result$object$computed_features <- computed
    log_msg(sprintf("  Computed %d derived features", ncol(computed)))
  }

  # ==========================================================================
  # STEP 8: CREATE MICROFACEV2 OBJECT
  # ==========================================================================
  log_msg("Step 8/8: Creating MicroFaceV2 object structure...")

  all_colnames <- colnames(result$filtered_data)

  # ---- Identify metadata columns ----
  # We will exclude the renamed skeleton columns from metadata (they are now in data)
  exclude_from_metadata <- c("Endpoints", "Non_Trunk_Branch", "Trunk_Branch", "Skeleton_Length")

  # Include: Metadata_*, ImageNumber, ObjectNumber, FileName, PathName, Width, Height
  metadata_cols <- grep("Metadata_", all_colnames, ignore.case = TRUE, value = TRUE)

  id_patterns <- c("ImageNumber", "ObjectNumber", "FileName", "PathName", "Width", "Height")
  for (pat in id_patterns) {
    pat_cols <- grep(paste0("^", pat), all_colnames, ignore.case = TRUE, value = TRUE)
    metadata_cols <- c(metadata_cols, pat_cols)
  }

  # Add coordinates if requested
  if (keep_coordinates) {
    existing_coords <- intersect(coordinate_cols, all_colnames)
    metadata_cols <- c(metadata_cols, existing_coords)
  }

  # Add columns containing "Number" (cell counts, etc.) EXCEPT the excluded ones
  number_cols <- grep("Number", all_colnames, ignore.case = TRUE, value = TRUE)
  # Remove the excluded ones
  number_cols <- setdiff(number_cols, exclude_from_metadata)

  metadata_cols <- c(metadata_cols, number_cols)

  metadata_cols <- unique(metadata_cols)

  existing_metadata <- intersect(metadata_cols, all_colnames)
  result$object$metadata <- result$filtered_data[, existing_metadata, drop = FALSE]

  data_cols <- setdiff(all_colnames, existing_metadata)
  result$object$data <- result$filtered_data[, data_cols, drop = FALSE]

  if (!is.null(result$object$computed_features)) {
    result$object$data <- cbind(result$object$data, result$object$computed_features)
  }

  # Create assay matrix
  numeric_cols <- sapply(result$object$data, is.numeric)
  if (sum(numeric_cols) > 0) {
    assay_data <- as.matrix(result$object$data[, numeric_cols, drop = FALSE])
    col_var <- apply(assay_data, 2, var, na.rm = TRUE)
    keep_vars <- col_var > 0 & !is.na(col_var)
    assay_data <- assay_data[, keep_vars, drop = FALSE]
    if (ncol(assay_data) > 0) {
      result$object$assay <- scale(assay_data)
    } else {
      result$object$assay <- matrix(nrow = nrow(assay_data), ncol = 0)
    }
  } else {
    result$object$assay <- matrix(nrow = nrow(result$object$data), ncol = 0)
  }

  # Reorder metadata columns
  metadata_prefix_cols <- grep("Metadata_", colnames(result$object$metadata),
                               ignore.case = TRUE, value = TRUE)
  char_cols <- names(result$object$metadata)[sapply(result$object$metadata,
                                                    function(x) is.character(x) || is.factor(x))]
  char_cols <- setdiff(char_cols, metadata_prefix_cols)
  coord_cols <- grep("Center|X|Y|Z", names(result$object$metadata),
                     value = TRUE, ignore.case = TRUE)
  num_cols <- names(result$object$metadata)[sapply(result$object$metadata, is.numeric)]
  num_cols <- setdiff(num_cols, c(coord_cols, metadata_prefix_cols, char_cols))

  new_order <- c(metadata_prefix_cols, char_cols, coord_cols, num_cols)
  new_order <- new_order[new_order %in% colnames(result$object$metadata)]
  result$object$metadata <- result$object$metadata[, new_order, drop = FALSE]

  # Final summary
  log_msg("Processing complete!")
  log_msg(sprintf("  Total cells: %d", nrow(result$object$metadata)))
  log_msg(sprintf("  Metadata columns: %d", ncol(result$object$metadata)))
  log_msg(sprintf("  Feature columns: %d", ncol(result$object$data)))
  if (!is.null(scale_bar)) {
    log_msg(sprintf("  Scale bar applied: 1 pixel = %.4f µm", scale_bar))
    log_msg("  Coordinates remain in pixels (not scaled)")
  }
  if (!is.null(result$images$width) && !is.null(result$images$height)) {
    log_msg(sprintf("  Image dimensions: %d × %d pixels", result$images$width, result$images$height))
  }

  class(result) <- c("MicroFaceV2", "list")
  return(result)
}
