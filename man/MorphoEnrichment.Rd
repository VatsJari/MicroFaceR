\name{MorphoEnrichment}
\alias{MorphoEnrichment}
\title{Morphological Feature Enrichment Analysis}
\description{
Performs enrichment analysis to identify which morphological features are
characteristic of specific groups (e.g., clusters, conditions). Calculates
mean enrichment per group, statistical significance (Kruskal-Wallis or ANOVA),
and effect sizes (Cohen's d). Results are visualised as a heatmap.
}
\usage{
MorphoEnrichment(
  microface_obj,
  group_by = "gmm_cluster",
  features = NULL,
  exclude_features = c("ImageNumber", "ObjectNumber", "Metadata_", "Center_X", "Center_Y"),
  scale_features = TRUE,
  test_method = "kruskal.test",
  p_adjust_method = "fdr",
  effect_size = TRUE,
  heatmap_scale = "row",
  heatmap_colors = c("blue", "white", "red"),
  heatmap_title = NULL,
  show_heatmap = TRUE,
  top_n_heatmap = NULL,
  top_per_group = TRUE,
  verbose = TRUE
)
}
\arguments{
\item{microface_obj}{A MicroFaceV2 object.}

\item{group_by}{Column name in metadata to group by (e.g., "gmm_cluster", "Condition").}

\item{features}{Character vector of specific features to analyze. If \code{NULL}, uses all numeric features from the assay.}

\item{exclude_features}{Character vector of patterns to exclude from feature selection. Default excludes image identifiers and spatial coordinates.}

\item{scale_features}{Logical. If \code{TRUE}, features are scaled to mean = 0 and sd = 1 before analysis.}

\item{test_method}{Statistical test to use: "kruskal.test" (default), "anova", or "wilcox.test".}

\item{p_adjust_method}{Method for multiple testing correction: "fdr", "bonferroni", "holm", or "none".}

\item{effect_size}{Logical. If \code{TRUE}, computes Cohen's d effect sizes (one group vs. all others).}

\item{heatmap_scale}{How to scale the heatmap: "row", "column", or "none".}

\item{heatmap_colors}{Character vector of three colours for the heatmap gradient (low, mid, high).}

\item{heatmap_title}{Custom title for the heatmap. If \code{NULL}, automatically generated.}

\item{show_heatmap}{Logical. If \code{TRUE}, displays the heatmap.}

\item{top_n_heatmap}{Integer. Number of top features to show in the heatmap.
  If \code{NULL}, shows all significant features (up to 100) or top 50 by variance.
  If a positive integer, the heatmap displays only the top \code{n} features.}

\item{top_per_group}{Logical. Controls how the top features are selected:
  \itemize{
    \item{\code{TRUE} (default): Selects the top \code{top_n_heatmap} features per group by absolute enrichment. This ensures each group contributes its most characteristic features.}
    \item{\code{FALSE}: Selects the top \code{top_n_heatmap} features globally by adjusted p-value.}
  }
  Only used when \code{top_n_heatmap} is provided.}

\item{verbose}{Logical. Print progress messages?}
}
\value{
A list of class \code{"MicroFaceEnrichment"} containing:
\itemize{
  \item{\code{enrichment_matrix}: A matrix of mean feature values per group.}
  \item{\code{effect_sizes}: Data frame of Cohen's d for each feature-group combination.}
  \item{\code{statistics}: Data frame with statistical test results (p-values and adjusted p-values).}
  \item{\code{significant_features}: Character vector of features with adjusted p-value < 0.05.}
  \item{\code{heatmap_plot}: A ggplot2 heatmap object.}
  \item{\code{heatmap_data}: The data used to generate the heatmap (for re-plotting).}
  \item{\code{parameters}: List of parameters used.}
}
}
\details{
The enrichment workflow:
\enumerate{
  \item Extracts numeric morphological features from the MicroFaceV2 object.
  \item Optionally scales features to z-scores.
  \item Calculates the mean of each feature per group (enrichment matrix).
  \item Performs statistical tests (Kruskal-Wallis, ANOVA, or Wilcoxon) to find features with significant differences across groups.
  \item Adjusts p-values for multiple testing.
  \item Computes effect sizes (Cohen's d) for each feature vs. all other groups.
  \item Creates a heatmap of the enrichment matrix, optionally showing only the top features.
}

The \code{top_n_heatmap} and \code{top_per_group} parameters control the heatmap display:
\itemize{
  \item If \code{top_per_group = TRUE} (default): the heatmap shows the top N features per group (by absolute enrichment), ensuring each group is represented by its most characteristic features.
  \item If \code{top_per_group = FALSE}: the heatmap shows the top N features globally (by adjusted p-value), focusing on the most statistically significant differences.
}
}
\examples{
\dontrun{
# Basic enrichment for GMM clusters
enrichment <- MorphoEnrichment(microglia, group_by = "gmm_cluster")

# Show top 5 features per group (default)
enrichment <- MorphoEnrichment(microglia, group_by = "gmm_cluster", top_n_heatmap = 5)

# Show top 5 features globally by significance
enrichment <- MorphoEnrichment(microglia, group_by = "gmm_cluster",
                               top_n_heatmap = 5, top_per_group = FALSE)

# Enrichment for experimental condition
enrichment <- MorphoEnrichment(microglia, group_by = "Condition")
}
}
\seealso{
\code{\link{PlotEnrichment}} for re-plotting the heatmap,
\code{\link{GetTopEnrichedFeatures}} for extracting top features,
\code{\link{ClusterCells}} for generating cluster assignments.
}
\author{
MicroFaceV2 Package Developers
}
\keyword{enrichment}
\keyword{statistical}
\keyword{visualization}
