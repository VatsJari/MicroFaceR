#' Get Available Plotting Columns
#'
#' @description List all available columns that can be used for coloring plots.
#' Useful for exploring what metadata and features are available.
#'
#' @param microface_obj A MicroFaceV2 object
#' @param categories Which categories to include. Options: "metadata", "features",
#'   "computed", or "all". Default: "all"
#' @param pattern Optional regex pattern to filter column names
#'
#' @return List of available columns by category
#' @export
#'
#' @examples
#' \dontrun{
#' # Get all available columns
#' available <- GetAvailableColumns(microglia)
#'
#' # Get only feature columns containing "Area"
#' area_features <- GetAvailableColumns(microglia,
#'                                     categories = "features",
#'                                     pattern = "Area")
#' }
GetAvailableColumns <- function(microface_obj,
                                categories = "all",
                                pattern = NULL) {

  if (!inherits(microface_obj, "MicroFaceV2")) {
    stop("Input must be a MicroFaceV2 object")
  }

  # Define categories
  all_categories <- list(
    metadata = if (!is.null(microface_obj$object$metadata))
      colnames(microface_obj$object$metadata) else character(0),
    features = if (!is.null(microface_obj$object$data))
      colnames(microface_obj$object$data) else character(0),
    computed = if (!is.null(microface_obj$object$computed_features))
      colnames(microface_obj$object$computed_features) else character(0)
  )

  # Filter by requested categories
  if (!"all" %in% categories) {
    invalid_cats <- setdiff(categories, names(all_categories))
    if (length(invalid_cats) > 0) {
      stop(sprintf("Invalid categories: %s. Valid options: %s",
                   paste(invalid_cats, collapse = ", "),
                   paste(c(names(all_categories), "all"), collapse = ", ")))
    }
    all_categories <- all_categories[categories]
  }

  # Apply pattern filter if specified
  if (!is.null(pattern)) {
    all_categories <- lapply(all_categories, function(cols) {
      grep(pattern, cols, value = TRUE, ignore.case = TRUE)
    })
  }

  # Print summary
  cat("Available Plotting Columns:\n")
  cat("==========================\n")
  for (cat_name in names(all_categories)) {
    cols <- all_categories[[cat_name]]
    cat(sprintf("\n%s (%d columns):\n",
                tools::toTitleCase(cat_name), length(cols)))
    if (length(cols) > 0) {
      # Print in columns for better readability
      if (length(cols) <= 20) {
        cat(paste(cols, collapse = ", "), "\n")
      } else {
        cat(paste(head(cols, 20), collapse = ", "), "\n")
        cat(sprintf("... and %d more (use pattern='^keyword' to filter)\n",
                    length(cols) - 20))
      }
    } else {
      cat("  None\n")
    }
  }

  # Return combined list
  combined <- unlist(all_categories, use.names = FALSE)
  invisible(list(
    by_category = all_categories,
    all_columns = combined
  ))
}
