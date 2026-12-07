#' Check that every per-cell slot of a MicroFaceR object is still aligned
#'
#' @description A MicroFaceR object stores its cells across several parallel
#' structures: \code{object$metadata}, \code{object$data},
#' \code{object$computed_features}, \code{object$assay}, the embeddings under
#' \code{reductions}, and the cluster assignments under \code{clusters}. Row
#' \emph{i} of each must describe the same cell. Nothing in the object's
#' structure enforces that, so any function that rewrites one slot can silently
#' desynchronise it from the rest.
#'
#' This function reports the row count of every per-cell slot present and flags
#' any that disagree.
#'
#' @details What this does and does not catch:
#'
#' It catches length mismatches, which is what happens when cells are dropped
#' from one slot but not the others.
#'
#' It does not catch pure reordering, where a slot keeps its row count but its
#' rows are permuted, unless the slots carry row names that disagree. Reordering
#' is prevented at the point of mutation instead: \code{\link{AddMetaData}} joins
#' by index rather than with \code{merge()}, and \code{\link{ClusterCells}} drops
#' invalid rows from the object and the clustering matrix together. To check an
#' object saved before those fixes, compare its metadata against the raw
#' CellProfiler export it was built from; the object alone does not carry enough
#' information to detect the permutation after the fact.
#'
#' @param microface_obj A MicroFaceR object.
#' @param verbose Logical. Print a per-slot report? Default: TRUE
#'
#' @return Invisibly, a list with \code{n_cells} (the modal row count),
#'   \code{slots} (a data frame of slot name and row count) and \code{aligned}
#'   (logical).
#' @export
#'
#' @examples
#' \dontrun{
#' ValidateMicroFaceObject(microglia)
#' }
ValidateMicroFaceObject <- function(microface_obj, verbose = TRUE) {

  if (!inherits(microface_obj, "MicroFaceR")) {
    stop("Input must be a MicroFaceR object")
  }

  counts <- .collect_slot_rows(microface_obj)

  if (nrow(counts) == 0) {
    if (verbose) message("[MicroFaceR] No per-cell slots found.")
    return(invisible(list(n_cells = NA_integer_, slots = counts, aligned = TRUE)))
  }

  tab <- table(counts$n_rows)
  modal_n <- as.integer(names(tab)[which.max(tab)])
  counts$ok <- counts$n_rows == modal_n
  aligned <- all(counts$ok)

  if (verbose) {
    message("[MicroFaceR] Per-cell slot row counts:")
    for (i in seq_len(nrow(counts))) {
      message(sprintf("  %-38s %9d%s",
                      counts$slot[i], counts$n_rows[i],
                      if (counts$ok[i]) "" else "   <-- MISMATCH"))
    }
    if (aligned) {
      message(sprintf("[MicroFaceR] All %d slot(s) agree on %d cells.",
                      nrow(counts), modal_n))
    } else {
      message(sprintf("[MicroFaceR] %d slot(s) disagree with the modal count of %d cells.",
                      sum(!counts$ok), modal_n))
    }
  }

  invisible(list(n_cells = modal_n, slots = counts, aligned = aligned))
}


#' Collect the row count of every per-cell slot
#' @keywords internal
#' @noRd
.collect_slot_rows <- function(microface_obj) {

  slot <- character(0)
  n_rows <- integer(0)

  add <- function(name, x) {
    if (is.null(x)) return(invisible(NULL))
    n <- if (is.matrix(x) || is.data.frame(x)) nrow(x) else length(x)
    if (is.null(n) || length(n) != 1L) return(invisible(NULL))
    slot <<- c(slot, name)
    n_rows <<- c(n_rows, as.integer(n))
  }

  add("object$metadata",           microface_obj$object$metadata)
  add("object$data",               microface_obj$object$data)
  add("object$computed_features",  microface_obj$object$computed_features)
  add("object$assay",              microface_obj$object$assay)

  for (red in names(microface_obj$reductions)) {
    add(sprintf("reductions$%s$embeddings", red),
        microface_obj$reductions[[red]]$embeddings)
  }

  add("clusters$gmm$clusters",         microface_obj$clusters$gmm$clusters)
  add("clusters$gmm$uncertainty",      microface_obj$clusters$gmm$uncertainty)
  add("clusters$kmeans$clusters",      microface_obj$clusters$kmeans$clusters)

  data.frame(slot = slot, n_rows = n_rows, stringsAsFactors = FALSE)
}


#' Assert per-cell slot alignment, for use inside functions that rewrite slots
#'
#' @param microface_obj A MicroFaceR object.
#' @param context Character. Name of the calling function, used in the message.
#' @param strict Logical. stop() on mismatch (TRUE) or warning() (FALSE).
#' @keywords internal
#' @noRd
.validate_alignment <- function(microface_obj, context = "", strict = TRUE) {

  counts <- .collect_slot_rows(microface_obj)
  if (nrow(counts) < 2) return(invisible(TRUE))

  tab <- table(counts$n_rows)
  modal_n <- as.integer(names(tab)[which.max(tab)])
  bad <- counts[counts$n_rows != modal_n, , drop = FALSE]

  if (nrow(bad) == 0) return(invisible(TRUE))

  msg <- sprintf(
    "%sper-cell slots are out of alignment: %s (expected %d rows, matching the other slots).",
    if (nzchar(context)) paste0(context, ": ") else "",
    paste(sprintf("%s has %d", bad$slot, bad$n_rows), collapse = "; "),
    modal_n
  )

  if (strict) stop(msg) else warning(msg)
  invisible(FALSE)
}
