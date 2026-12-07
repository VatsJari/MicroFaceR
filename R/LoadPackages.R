#' Report which MicroFaceR dependencies are available
#'
#' @description Checks that the packages MicroFaceR uses are installed and
#' reports anything missing, together with the \code{install.packages()} call
#' that would fix it.
#'
#' @details This function does not attach or install anything.
#'
#' Earlier versions called \code{library()} and \code{install.packages()} from
#' inside the package. Package code must do neither: \code{library()} changes
#' the caller's search path as a side effect, and \code{install.packages()}
#' writes into the user's library without being asked. Both are
#' \command{R CMD check} violations and neither is necessary, because every
#' package MicroFaceR needs is declared in DESCRIPTION and reached through
#' \code{::} from inside the namespace. Loading MicroFaceR is enough; nothing
#' else has to be attached for its functions to work.
#'
#' If you want these packages on your own search path for interactive work, call
#' \code{library()} yourself; if something is missing, run the
#' \code{install.packages()} line this function prints.
#'
#' @param include_optional Logical. Also check the optional packages used by
#'   specific plots and clustering diagnostics? Default: TRUE
#' @param verbose Logical. Print the report? Default: TRUE
#'
#' @return Invisibly, a data frame with one row per package: \code{package},
#'   \code{group} and \code{available}.
#' @export
#'
#' @examples
#' \dontrun{
#' QuickLoad()
#' CheckMicroFaceDependencies(include_optional = TRUE)
#' }
CheckMicroFaceDependencies <- function(include_optional = TRUE, verbose = TRUE) {

  groups <- list(
    essential = c("ggplot2", "mclust", "uwot", "Rtsne", "readr",
                  "matrixStats", "scales"),
    visualisation = c("ggrepel", "patchwork", "RColorBrewer", "viridisLite"),
    optional = c("ggsignif", "MASS", "cluster", "pheatmap", "readxl",
                 "png", "jpeg", "tiff", "dplyr", "tidyr", "rstatix",
                 "kernlab", "RANN", "irlba", "Matrix")
  )

  if (!include_optional) {
    groups$optional <- character(0)
  }

  report <- do.call(rbind, lapply(names(groups), function(g) {
    pkgs <- groups[[g]]
    if (length(pkgs) == 0) return(NULL)
    data.frame(
      package = pkgs,
      group = g,
      available = vapply(pkgs, requireNamespace, logical(1), quietly = TRUE),
      stringsAsFactors = FALSE
    )
  }))
  rownames(report) <- NULL

  if (verbose) {
    bar <- paste(rep("=", 60), collapse = "")
    message(bar)
    message("MicroFaceR - dependency check")
    message(bar)

    for (g in unique(report$group)) {
      sub <- report[report$group == g, , drop = FALSE]
      message(sprintf("\n[%s]  %d/%d available",
                      g, sum(sub$available), nrow(sub)))
      missing <- sub$package[!sub$available]
      if (length(missing) > 0) {
        message(sprintf("  missing: %s", paste(missing, collapse = ", ")))
      }
    }

    missing_essential <- report$package[!report$available &
                                          report$group %in% c("essential", "visualisation")]
    if (length(missing_essential) > 0) {
      message("\nMicroFaceR needs these to run its main workflow. Install them with:")
      message(sprintf('  install.packages(c("%s"))',
                      paste(missing_essential, collapse = '", "')))
    } else {
      message("\nEverything the main workflow needs is installed.")
    }

    missing_optional <- report$package[!report$available & report$group == "optional"]
    if (length(missing_optional) > 0) {
      message("\nOptional, needed only by specific features:")
      message(sprintf('  install.packages(c("%s"))',
                      paste(missing_optional, collapse = '", "')))
    }
    message("")
  }

  invisible(report)
}


#' Report which MicroFaceR dependencies are available
#'
#' @description Kept for backward compatibility. Calls
#' \code{\link{CheckMicroFaceDependencies}}, which checks and reports but does
#' not attach packages. See that function for why.
#'
#' @param include_optional Logical. Also check optional packages? Default: TRUE
#'
#' @return Invisibly, the data frame returned by
#'   \code{\link{CheckMicroFaceDependencies}}.
#' @export
QuickLoad <- function(include_optional = TRUE) {
  CheckMicroFaceDependencies(include_optional = include_optional, verbose = TRUE)
}


#' Report which MicroFaceR dependencies are available
#'
#' @description Kept for backward compatibility. Calls
#' \code{\link{CheckMicroFaceDependencies}}.
#'
#' @details \code{install_missing} is accepted but ignored. Package code must
#' not install into a user's library; the missing packages are listed instead,
#' with the \code{install.packages()} call to run.
#'
#' @param install_missing Ignored, with a message. Run the printed
#'   \code{install.packages()} call yourself.
#' @param include_optional Logical. Also check optional packages? Default: FALSE
#'
#' @return Invisibly, the data frame returned by
#'   \code{\link{CheckMicroFaceDependencies}}.
#' @export
LoadPackages <- function(install_missing = FALSE, include_optional = FALSE) {
  if (isTRUE(install_missing)) {
    message("[MicroFaceR] install_missing is ignored: MicroFaceR does not install ",
            "packages into your library. Run the install.packages() call printed below.")
  }
  CheckMicroFaceDependencies(include_optional = include_optional, verbose = TRUE)
}
