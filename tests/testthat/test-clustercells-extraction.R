# .extract_clustering_data() is internal. These tests reach it through ::: when
# the package is installed, and directly when the R/ sources are loaded.
extract_fn <- function() {
  if ("MicroFaceR" %in% loadedNamespaces()) {
    get(".extract_clustering_data", envir = asNamespace("MicroFaceR"))
  } else {
    get(".extract_clustering_data")
  }
}

make_pca_object <- function() {
  obj <- make_test_object()
  # PC1 carries far more variance than PC3. Scaling would flatten that, which is
  # exactly the defect being guarded against.
  emb <- data.frame(
    PC1 = c(-10, -6, -1, 1, 6, 10),
    PC2 = c(-2, -1, 0, 0, 1, 2),
    PC3 = c(-0.2, 0.1, -0.1, 0.1, -0.1, 0.2)
  )
  obj$reductions <- list(pca = list(
    embeddings          = emb,
    variance_explained  = c(0.80, 0.15, 0.05),
    cumulative_variance = c(0.80, 0.95, 1.00),
    loadings            = NULL
  ))
  obj
}

test_that("PCA embeddings are returned unscaled", {
  obj <- make_pca_object()
  out <- extract_fn()(obj, use = "pca", n_pcs = NULL,
                      custom_data = NULL, verbose = FALSE)

  expect_type(out, "list")
  expect_true(all(c("data", "valid_rows") %in% names(out)))

  # If the PCs had been z-scored, every column would have variance 1 and the
  # variance ordering that makes PCs meaningful would be gone.
  v <- apply(out$data, 2, stats::var)
  expect_gt(v[["PC1"]], v[["PC3"]] * 10)
  expect_false(isTRUE(all.equal(unname(v), rep(1, 3))))
  expect_equal(unname(out$data[, "PC1"]), obj$reductions$pca$embeddings$PC1)
})

test_that("raw features are still scaled", {
  obj <- make_test_object()
  out <- extract_fn()(obj, use = "features", n_pcs = NULL,
                      custom_data = NULL, verbose = FALSE)
  v <- apply(out$data, 2, stats::var)
  expect_equal(unname(v), rep(1, ncol(out$data)), tolerance = 1e-8)
})

test_that("valid_rows is returned so the caller can subset the object", {
  obj <- make_pca_object()
  obj$reductions$pca$embeddings$PC2[3] <- NA

  out <- extract_fn()(obj, use = "pca", n_pcs = NULL,
                      custom_data = NULL, verbose = FALSE)

  expect_length(out$valid_rows, 6L)
  expect_false(out$valid_rows[3])
  expect_equal(nrow(out$data), 5L)
  # The caller needs the full-length mask, not just the shortened matrix, or the
  # cluster labels end up offset against the object.
  expect_equal(sum(out$valid_rows), nrow(out$data))
})
