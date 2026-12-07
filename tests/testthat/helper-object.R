# A minimal MicroFaceR object whose image filenames are deliberately NOT in
# alphabetical order. That ordering is what made base::merge() permute the
# metadata relative to every other per-cell slot.
make_test_object <- function(n_per_image = 2L) {
  files <- c("z_slice.tif", "a_slice.tif", "m_slice.tif")
  meta <- data.frame(
    FileName = rep(files, each = n_per_image),
    CellID   = sprintf("cell%02d", seq_len(length(files) * n_per_image)),
    stringsAsFactors = FALSE
  )
  n <- nrow(meta)
  mat <- matrix(
    seq_len(n * 3), nrow = n,
    dimnames = list(NULL, c("Area", "Perimeter", "Solidity"))
  )
  structure(
    list(object = list(metadata = meta,
                       data     = as.data.frame(mat),
                       assay    = mat)),
    class = "MicroFaceR"
  )
}
