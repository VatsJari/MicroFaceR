test_that("ValidateMicroFaceObject passes an aligned object", {
  obj <- make_test_object()
  v <- ValidateMicroFaceObject(obj, verbose = FALSE)
  expect_true(v$aligned)
  expect_equal(v$n_cells, 6L)
})

test_that("ValidateMicroFaceObject flags a short slot", {
  obj <- make_test_object()
  obj$object$assay <- obj$object$assay[1:4, , drop = FALSE]
  v <- ValidateMicroFaceObject(obj, verbose = FALSE)
  expect_false(v$aligned)
  expect_true("object$assay" %in% v$slots$slot[!v$slots$ok])
})

test_that("AddMetaData refuses to return an object with misaligned slots", {
  obj <- make_test_object()
  obj$object$assay <- obj$object$assay[1:4, , drop = FALSE]
  new_meta <- data.frame(
    FileName = c("a_slice.tif", "m_slice.tif", "z_slice.tif"),
    Genotype = c("WT", "KO", "HET"),
    stringsAsFactors = FALSE
  )
  expect_error(AddMetaData(obj, new_meta, by = "FileName", verbose = FALSE),
               "out of alignment")
})
