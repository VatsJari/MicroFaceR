#' Quick Load of Required Packages for MicroFaceR
#'
#' @description Fast loading of all packages required for MicroFaceR analysis.
#' This function loads only the essential packages needed for the main workflow.
#' For optional features (spectral clustering, advanced statistics), packages
#' will be loaded automatically when needed.
#'
#' @param include_optional Logical. Also load optional packages for advanced features?
#'   Default: FALSE (loads only essential packages for speed)
#'
#' @return Invisibly returns TRUE if all packages loaded successfully
#' @export
#'
#' @examples
#' \dontrun{
#' # Load essential packages only (recommended for most users)
#' QuickLoad()
#'
#' # Load all packages including optional ones
#' QuickLoad(include_optional = TRUE)
#' }
QuickLoad <- function(include_optional = TRUE) {

  essential_packages <- c(
    "ggplot2", "mclust", "uwot", "Rtsne", "readr"
  )

  viz_packages <- c(
    "ggrepel", "patchwork", "RColorBrewer", "viridisLite"
  )

  optional_packages <- c(
    "dplyr", "tidyr", "rstatix", "kernlab", "RANN",
    "irlba", "Matrix", "cluster"
  )

  # Safe loader: never tries to unload a namespace that's imported elsewhere
  load_pkg <- function(pkg, type = "essential") {
    # Already attached? Nothing to do.
    if (paste0("package:", pkg) %in% search()) {
      return(TRUE)
    }
    # Namespace available? Attach it. library() will NOT try to unload
    # an existing namespace because we checked it isn't attached.
    if (requireNamespace(pkg, quietly = TRUE)) {
      ok <- tryCatch({
        suppressPackageStartupMessages(
          library(pkg, character.only = TRUE, quietly = TRUE)
        )
        TRUE
      }, error = function(e) {
        # Fallback: if attach fails (e.g. version conflict), try unload+reload
        tryCatch({
          unloadNamespace(pkg)
          suppressPackageStartupMessages(
            library(pkg, character.only = TRUE, quietly = TRUE)
          )
          TRUE
        }, error = function(e2) {
          warning(sprintf("Could not load '%s': %s", pkg, conditionMessage(e2)))
          FALSE
        })
      })
      return(ok)
    } else {
      if (type == "essential") {
        warning(sprintf(
          "Essential package '%s' not installed. Install with: install.packages('%s')",
          pkg, pkg))
      } else {
        message(sprintf(
          "Optional package '%s' not available. Some features may be limited.", pkg))
      }
      return(FALSE)
    }
  }

  message("\n", paste(rep("=", 60), collapse = ""))
  message("MicroFaceR - Loading Packages")
  message(paste(rep("=", 60), collapse = ""))

  message("\n[Essential Packages]")
  essential_status <- sapply(essential_packages, load_pkg, type = "essential")

  # Ensure ggplot2 is attached before viz helpers that import it
  if (!("package:ggplot2" %in% search()) && requireNamespace("ggplot2", quietly = TRUE)) {
    suppressPackageStartupMessages(library(ggplot2, character.only = TRUE, quietly = TRUE))
    essential_status["ggplot2"] <- TRUE
  }

  message("\n[Visualization Helpers]")
  viz_status <- sapply(viz_packages, load_pkg, type = "optional")

  if (include_optional) {
    message("\n[Optional Packages (Advanced Features)]")
    optional_status <- sapply(optional_packages, load_pkg, type = "optional")
  }

  message("\n", paste(rep("=", 60), collapse = ""))
  message("Loading Complete!")
  message(paste(rep("=", 60), collapse = ""))
  message(sprintf("  Essential: %d/%d loaded", sum(essential_status), length(essential_packages)))
  message(sprintf("  Visualization: %d/%d loaded", sum(viz_status), length(viz_packages)))
  if (include_optional) {
    message(sprintf("  Optional: %d/%d loaded", sum(optional_status), length(optional_packages)))
  }

  if (any(!essential_status)) {
    missing <- essential_packages[!essential_status]
    message("\nTo install missing essential packages, run:")
    message(sprintf('  install.packages(c("%s"))', paste(missing, collapse = '", "')))
  }

  return(invisible(TRUE))
}
#' Load All Packages with Installation Option
#'
#' @description Load all required packages for MicroFaceR, with option to
#' automatically install missing packages. This is slower than QuickLoad()
#' but ensures all dependencies are available.
#'
#' @param install_missing Logical. Automatically install missing packages?
#'   Default: FALSE
#' @param include_optional Logical. Also load optional packages? Default: FALSE
#'
#' @return Invisibly returns TRUE if all required packages loaded successfully
#' @export
#'
#' @examples
#' \dontrun{
#' # Load essential packages, prompt to install missing ones
#' LoadPackages()
#'
#' # Auto-install missing packages
#' LoadPackages(install_missing = TRUE)
#' }
LoadPackages <- function(install_missing = FALSE, include_optional = FALSE) {

  # Define package categories
  essential_packages <- c(
    "ggplot2", "mclust", "uwot", "Rtsne", "readr"
  )

  viz_packages <- c(
    "ggrepel", "patchwork", "RColorBrewer", "viridisLite"
  )

  optional_packages <- c(
    "dplyr", "tidyr", "rstatix", "kernlab", "RANN", "irlba", "Matrix", "cluster"
  )

  all_packages <- essential_packages
  if (include_optional) {
    all_packages <- c(all_packages, viz_packages, optional_packages)
  } else {
    all_packages <- c(all_packages, viz_packages)
  }

  # Check which packages are missing
  installed <- installed.packages()
  missing_pkgs <- all_packages[!all_packages %in% rownames(installed)]

  if (length(missing_pkgs) > 0) {
    if (install_missing) {
      message("Installing missing packages...")
      install.packages(missing_pkgs)
    } else {
      warning(sprintf("Missing packages: %s\nRun LoadPackages(install_missing = TRUE) to install.",
                      paste(missing_pkgs, collapse = ", ")))
      return(invisible(FALSE))
    }
  }

  # Load all packages
  for (pkg in all_packages) {
    library(pkg, character.only = TRUE)
  }

  message("All MicroFaceR packages loaded successfully!")
  return(invisible(TRUE))
}
