#' Add Metadata to MicroFaceR Object
#'
#' @description Add additional metadata to an existing MicroFaceR object.
#' This function allows you to add sample-level information, experimental conditions,
#' batch information, time points, or any other annotations to your microglia data.
#'
#' @param microface_obj A MicroFaceR object created by \code{\link{ProcessCellprofilerData}}
#' @param metadata Data to add as metadata. Can be:
#'   \itemize{
#'     \item{A data frame or list with metadata (must have matching rows or merge column)}
#'     \item{A path to a file containing metadata (CSV, TSV, or Excel)}
#'     \item{A character vector of column names from the existing data to move to metadata}
#'   }
#' @param by Column name to merge by. If NULL and metadata is a data frame with matching
#'   row count, assumes row order matches. If metadata is column names, this parameter
#'   is ignored.
#' @param verbose Logical. Print messages? Default: TRUE
#'
#' @return Updated MicroFaceR object with added metadata
#' @export
#'
#' @examples
#' \dontrun{
#' # Example 1: Add metadata from a data frame by matching ImageNumber
#' sample_info <- data.frame(
#'   ImageNumber_cell = c(1, 2, 3),
#'   Condition = c("Control", "Treatment", "Control"),
#'   Timepoint = c("24h", "24h", "48h")
#' )
#' microglia <- AddMetaData(microglia, sample_info, by = "ImageNumber_cell")
#'
#' # Example 2: Add metadata from a CSV file
#' microglia <- AddMetaData(microglia, "sample_metadata.csv", by = "ImageNumber_cell")
#'
#' # Example 3: Move specific columns from data to metadata
#' microglia <- AddMetaData(microglia, c("Area_cell", "Perimeter_cell"))
#' }
AddMetaData <- function(microface_obj, metadata, by = NULL, verbose = TRUE) {

  # ---------- Validate input ----------
  if (!inherits(microface_obj, "MicroFaceR")) {
    stop("Input must be a MicroFaceR object")
  }

  log_msg <- function(...) {
    if (verbose) message(paste0("[MicroFaceR] ", ...))
  }

  # ---------- CASE 1: Metadata is column names to move from data to metadata ----------
  if (is.character(metadata) && length(metadata) > 1 &&
      all(metadata %in% colnames(microface_obj$object$data))) {

    cols_to_move <- intersect(metadata, colnames(microface_obj$object$data))

    if (length(cols_to_move) == 0) {
      warning("None of the specified columns found in data")
      return(microface_obj)
    }

    log_msg(sprintf("Moving %d columns from data to metadata", length(cols_to_move)))

    # Move columns from data to metadata
    microface_obj$object$metadata <- cbind(
      microface_obj$object$metadata,
      microface_obj$object$data[, cols_to_move, drop = FALSE]
    )

    # Remove from data
    microface_obj$object$data <- microface_obj$object$data[
      , !colnames(microface_obj$object$data) %in% cols_to_move,
      drop = FALSE
    ]

    # Update assay if needed
    if (!is.null(microface_obj$object$assay)) {
      # Remove moved columns from assay
      assay_cols <- colnames(microface_obj$object$assay)
      cols_to_keep <- setdiff(assay_cols, cols_to_move)
      if (length(cols_to_keep) > 0) {
        microface_obj$object$assay <- microface_obj$object$assay[, cols_to_keep, drop = FALSE]
      }
    }

    log_msg(sprintf("Moved columns: %s", paste(cols_to_move, collapse = ", ")))
    return(microface_obj)
  }

  # ---------- CASE 2: Metadata is a file path ----------
  if (is.character(metadata) && length(metadata) == 1 && file.exists(metadata)) {
    log_msg(sprintf("Reading metadata from file: %s", metadata))

    # Determine file type from extension
    ext <- tolower(tools::file_ext(metadata))

    tryCatch({
      if (ext == "csv") {
        metadata_df <- read.csv(metadata, stringsAsFactors = FALSE)
      } else if (ext %in% c("tsv", "txt")) {
        metadata_df <- read.delim(metadata, stringsAsFactors = FALSE)
      } else if (ext %in% c("xlsx", "xls")) {
        if (!requireNamespace("readxl", quietly = TRUE)) {
          stop("Package 'readxl' is required to read Excel files. Install with: install.packages('readxl')")
        }
        metadata_df <- readxl::read_excel(metadata)
      } else {
        # Try reading as tab-delimited as fallback
        metadata_df <- read.delim(metadata, stringsAsFactors = FALSE)
      }
    }, error = function(e) {
      stop(sprintf("Error reading metadata file: %s", e$message))
    })

    if (is.null(metadata_df) || nrow(metadata_df) == 0) {
      stop("Metadata file is empty or could not be read.")
    }

  } else if (is.data.frame(metadata)) {
    # CASE 3: Metadata is a data frame
    metadata_df <- metadata
  } else {
    stop("metadata must be a data.frame, list, path to a file, or vector of column names")
  }

  # ---------- Merge or add metadata ----------
  if (is.null(by)) {
    # Merge by row order (assumes metadata rows match object rows)
    if (nrow(metadata_df) == nrow(microface_obj$object$metadata)) {
      # Check for duplicate column names
      duplicate_cols <- intersect(colnames(metadata_df), colnames(microface_obj$object$metadata))
      if (length(duplicate_cols) > 0) {
        warning(sprintf("Duplicate column names will be suffixed: %s",
                        paste(duplicate_cols, collapse = ", ")))
        # Add suffix to duplicate columns in metadata
        for (col in duplicate_cols) {
          colnames(metadata_df)[colnames(metadata_df) == col] <- paste0(col, "_new")
        }
      }

      microface_obj$object$metadata <- cbind(microface_obj$object$metadata, metadata_df)
      log_msg(sprintf("Added %d metadata columns by row order", ncol(metadata_df)))
    } else {
      stop(sprintf(
        "Row count mismatch: metadata has %d rows, object has %d rows. Use 'by' parameter to specify a merge column.",
        nrow(metadata_df), nrow(microface_obj$object$metadata)
      ))
    }

  } else {
    # Merge by specified column
    if (!by %in% colnames(microface_obj$object$metadata)) {
      stop(sprintf("Column '%s' not found in object metadata", by))
    }
    if (!by %in% colnames(metadata_df)) {
      stop(sprintf("Column '%s' not found in new metadata", by))
    }

    # Check for duplicate column names before merging
    duplicate_cols <- intersect(colnames(metadata_df), colnames(microface_obj$object$metadata))
    duplicate_cols <- setdiff(duplicate_cols, by)  # don't count the merge column
    if (length(duplicate_cols) > 0) {
      warning(sprintf("Duplicate column names will be suffixed: %s",
                      paste(duplicate_cols, collapse = ", ")))
      for (col in duplicate_cols) {
        colnames(metadata_df)[colnames(metadata_df) == col] <- paste0(col, "_new")
      }
    }

    # ---------- Order-preserving index join ----------
    #
    # base::merge() must NOT be used here. It reorders its output (sort = TRUE by
    # default, and sort = FALSE carries no documented order guarantee), while
    # object$data, object$assay, the embeddings and the cluster assignments are
    # left untouched. The result is a silent row-for-row misalignment between the
    # metadata and every other slot, and the row-count check does not catch it
    # because the number of rows is unchanged. Matching by position cannot
    # reorder, so the alignment is preserved by construction.
    original_rows <- nrow(microface_obj$object$metadata)

    # Coerce both keys to character so that factor/character/numeric mixtures
    # match the way merge() used to, without depending on column type.
    key_obj <- as.character(microface_obj$object$metadata[[by]])
    key_new <- as.character(metadata_df[[by]])

    if (anyDuplicated(key_new)) {
      dup_keys <- unique(key_new[duplicated(key_new)])
      stop(sprintf(
        paste0("Column '%s' holds %d duplicated value(s) in the new metadata (e.g. %s). ",
               "A one-to-many join would silently change the number of cells. ",
               "Supply exactly one row per '%s' value."),
        by, length(dup_keys),
        paste(dup_keys[seq_len(min(3L, length(dup_keys)))], collapse = ", "),
        by
      ))
    }

    idx <- match(key_obj, key_new)

    n_unmatched <- sum(is.na(idx))
    if (n_unmatched > 0) {
      warning(sprintf(
        "%d of %d cells have no matching '%s' value in the new metadata. The added columns are NA for those cells.",
        n_unmatched, length(idx), by
      ))
    }

    new_cols <- setdiff(colnames(metadata_df), by)
    for (col in new_cols) {
      microface_obj$object$metadata[[col]] <- metadata_df[[col]][idx]
    }

    # Invariant: an index join cannot change the number of rows. If this ever
    # fires, something upstream replaced the metadata slot.
    if (nrow(microface_obj$object$metadata) != original_rows) {
      stop(sprintf(
        "Internal error: metadata row count changed from %d to %d during the join.",
        original_rows, nrow(microface_obj$object$metadata)
      ))
    }

    log_msg(sprintf(
      "Joined metadata on column '%s' (order preserved). Added %d new column(s); %d cell(s) unmatched.",
      by, length(new_cols), n_unmatched
    ))
  }

  # ---------- Convert character columns to factors (optional but helpful) ----------
  for (col in colnames(microface_obj$object$metadata)) {
    if (is.character(microface_obj$object$metadata[[col]])) {
      # Convert to factor for better plotting behavior
      microface_obj$object$metadata[[col]] <- as.factor(microface_obj$object$metadata[[col]])
    }
  }

  # ---------- Show added columns ----------
  if (verbose) {
    log_msg("Metadata columns now available:")
    print(utils::head(colnames(microface_obj$object$metadata), 20))
  }

  # Every per-cell slot must still hold the same number of rows.
  .validate_alignment(microface_obj, context = "AddMetaData", strict = TRUE)

  return(microface_obj)
}
