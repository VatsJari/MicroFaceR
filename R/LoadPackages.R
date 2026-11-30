#' Quick Load of Required Packages for MicroFaceV2
#'
#' @description Fast loading of all packages required for MicroFaceV2 analysis.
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

  # Essential packages (always needed)
  essential_packages <- c(
    "ggplot2",      # All visualizations
    "mclust",       # GMM clustering
    "uwot",         # UMAP
    "Rtsne",        # t-SNE
    "readr"         # Data loading
  )

  # Visualization helpers (load if available)
  viz_packages <- c(
    "ggrepel",      # Label repel
    "patchwork",    # Multi-panel plots
    "RColorBrewer", # Color palettes
    "viridisLite"   # Viridis scales
  )

  # Optional packages for advanced features
  optional_packages <- c(
    "dplyr",        # Data manipulation (enrichment)
    "tidyr",        # Data reshaping (enrichment)
    "rstatix",      # Statistical tests (effect sizes)
    "kernlab",      # Spectral clustering
    "RANN",         # Fast nearest neighbors (spectral)
    "irlba",        # Fast eigen decomposition (spectral)
    "Matrix",       # Sparse matrices (spectral)
    "cluster"       # Clustering metrics (QC)
  )

  # Function to check and load packages
  load_pkg <- function(pkg, type = "essential") {
    if (requireNamespace(pkg, quietly = TRUE)) {
      library(pkg, character.only = TRUE)
      return(TRUE)
    } else {
      if (type == "essential") {
        warning(sprintf("Essential package '%s' not installed. Install with: install.packages('%s')",
                        pkg, pkg))
        return(FALSE)
      } else {
        message(sprintf("Optional package '%s' not available. Some features may be limited.", pkg))
        return(FALSE)
      }
    }
  }

  message("\n", paste(rep("=", 60), collapse = ""))
  message("MicroFaceV2 - Loading Packages")
  message(paste(rep("=", 60), collapse = ""))

  # Load essential packages
  message("\n[Essential Packages]")
  essential_status <- sapply(essential_packages, load_pkg, type = "essential")

  # Load visualization helpers (non-essential but recommended)
  message("\n[Visualization Helpers]")
  viz_status <- sapply(viz_packages, load_pkg, type = "optional")

  # Load optional packages if requested
  if (include_optional) {
    message("\n[Optional Packages (Advanced Features)]")
    optional_status <- sapply(optional_packages, load_pkg, type = "optional")
  }

  # Summary
  message("\n", paste(rep("=", 60), collapse = ""))
  message("Loading Complete!")
  message(paste(rep("=", 60), collapse = ""))
  message(sprintf("  Essential: %d/%d loaded", sum(essential_status), length(essential_packages)))
  message(sprintf("  Visualization: %d/%d loaded", sum(viz_status), length(viz_packages)))
  if (include_optional) {
    message(sprintf("  Optional: %d/%d loaded", sum(optional_status), length(optional_packages)))
  }

  # Provide installation instructions for missing essential packages
  if (any(!essential_status)) {
    missing <- essential_packages[!essential_status]
    message("\nTo install missing essential packages, run:")
    message(sprintf('  install.packages(c("%s"))', paste(missing, collapse = '", "')))
  }

  return(invisible(TRUE))
}

#' Load All Packages with Installation Option
#'
#' @description Load all required packages for MicroFaceV2, with option to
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

  message("All MicroFaceV2 packages loaded successfully!")
  return(invisible(TRUE))
}
