test_that("AddMetaData preserves cell order when joining by a column", {
  obj <- make_test_object()
  original_ids <- obj$object$metadata$CellID

  new_meta <- data.frame(
    FileName = c("a_slice.tif", "m_slice.tif", "z_slice.tif"),
    Genotype = c("WT", "KO", "HET"),
    stringsAsFactors = FALSE
  )

  out <- AddMetaData(obj, new_meta, by = "FileName", verbose = FALSE)
  meta <- out$object$metadata

  # Row order is untouched, so metadata row i still describes the same cell as
  # assay row i.
  expect_identical(as.character(meta$CellID), original_ids)
  expect_equal(nrow(meta), length(original_ids))

  # And each value landed on the right cell.
  expect_identical(as.character(meta$Genotype),
                   c("HET", "HET", "WT", "WT", "KO", "KO"))
})

test_that("base::merge would have scrambled the same join", {
  # Guards against anyone reintroducing merge() here: if this ever stops
  # scrambling, the test object has lost the property that exposes the bug.
  obj <- make_test_object()
  new_meta <- data.frame(
    FileName = c("a_slice.tif", "m_slice.tif", "z_slice.tif"),
    Genotype = c("WT", "KO", "HET"),
    stringsAsFactors = FALSE
  )
  merged <- merge(obj$object$metadata, new_meta, by = "FileName", all.x = TRUE)

  expect_equal(nrow(merged), nrow(obj$object$metadata))      # count unchanged
  expect_false(identical(merged$CellID, obj$object$metadata$CellID))  # order not
})

test_that("AddMetaData rejects duplicate join keys", {
  obj <- make_test_object()
  dup <- data.frame(
    FileName = c("a_slice.tif", "a_slice.tif"),
    Genotype = c("WT", "KO"),
    stringsAsFactors = FALSE
  )
  expect_error(AddMetaData(obj, dup, by = "FileName", verbose = FALSE),
               "duplicated value")
})

test_that("AddMetaData warns and fills NA for unmatched keys", {
  obj <- make_test_object()
  partial <- data.frame(FileName = "a_slice.tif", Genotype = "WT",
                        stringsAsFactors = FALSE)
  expect_warning(out <- AddMetaData(obj, partial, by = "FileName", verbose = FALSE),
                 "no matching")
  expect_equal(sum(is.na(out$object$metadata$Genotype)), 4L)
})

test_that("AddMetaData keeps row order when joining by row position", {
  obj <- make_test_object()
  extra <- data.frame(Batch = letters[1:6], stringsAsFactors = FALSE)
  out <- AddMetaData(obj, extra, verbose = FALSE)
  expect_identical(as.character(out$object$metadata$Batch), letters[1:6])
  expect_identical(as.character(out$object$metadata$CellID),
                   obj$object$metadata$CellID)
})
