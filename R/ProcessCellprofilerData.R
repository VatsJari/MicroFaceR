#' Process CellProfiler Data (Simplified Interface)
#'
#' @inheritParams ProcessCPDataMergeCol
#' @param id_columns Default merge columns.
#' @export
ProcessCellprofilerData <- function(soma_file,
                                    cell_file,
                                    metadata = NULL,
                                    id_columns = c("ImageNumber", "ObjectNumber", "FileName_OG_Iba"),
                                    remove_patterns = c("CenterMass", "Edge"),
                                    keep_coordinates = TRUE,
                                    coordinate_cols = c("Center_X_soma.1", "Center_Y_soma.1"),
                                    compute_features = TRUE,
                                    scale_bar = NULL,
                                    verbose = TRUE,
                                    image_path = NULL,
                                    image_column_patterns = c("PathName", "FileName")) {

  ProcessCPDataMergeCol(
    soma_file = soma_file,
    cell_file = cell_file,
    merge_cols_soma = id_columns,
    merge_cols_cell = id_columns,
    metadata = metadata,
    remove_patterns = remove_patterns,
    keep_coordinates = keep_coordinates,
    coordinate_cols = coordinate_cols,
    compute_features = compute_features,
    scale_bar = scale_bar,
    verbose = verbose,
    suffix_soma = "_soma",
    suffix_cell = "_cell",
    delim = "auto",
    image_path = image_path,
    image_column_patterns = image_column_patterns
  )
}
