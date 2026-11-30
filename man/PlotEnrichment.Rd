\name{PlotEnrichment}
\alias{PlotEnrichment}
\title{Plot Enrichment Heatmap}
\description{
Displays a heatmap of morphological feature enrichment from \code{\link{MorphoEnrichment}}.
Optionally, you can re-generate the heatmap on the fly showing only the top N features
without re-running the entire enrichment analysis.
}
\usage{
PlotEnrichment(enrichment_results, top_n_heatmap = NULL, top_per_group = TRUE, ...)
}
\arguments{
\item{enrichment_results}{A result object from \code{\link{MorphoEnrichment}}.}

\item{top_n_heatmap}{Optional integer. Number of top features to display.
  If provided, the heatmap is re-generated using the stored enrichment matrix
  and statistics. If \code{NULL}, the heatmap stored in \code{enrichment_results}
  is shown.}

\item{top_per_group}{Logical. Controls how the top features are selected when
  \code{top_n_heatmap} is provided:
  \itemize{
    \item{\code{TRUE} (default): Selects the top \code{top_n_heatmap} features per group by absolute enrichment.}
    \item{\code{FALSE}: Selects the top \code{top_n_heatmap} features globally by adjusted p-value.}
  }}

\item{...}{Additional arguments (currently unused).}
}
\value{
Invisibly returns the \code{ggplot2} heatmap object.
}
\details{
This function provides two ways to visualise enrichment:

\enumerate{
  \item \strong{Stored heatmap:} If \code{top_n_heatmap = NULL}, it prints the heatmap that was
        generated during \code{MorphoEnrichment} (respecting the \code{top_n_heatmap} and
        \code{top_per_group} used then).

  \item \strong{On-the-fly re-plotting:} If \code{top_n_heatmap} is a positive integer, the function
        uses the stored enrichment matrix and statistics to re-generate a heatmap showing
        only the selected top features. This is useful for exploring different numbers of
        features without recomputing the statistics.

        The \code{top_per_group} parameter controls the selection strategy:
        \itemize{
          \item \code{TRUE}: top N per group (by absolute enrichment)
          \item \code{FALSE}: top N globally (by adjusted p-value)
        }
}

If the stored heatmap is not available (e.g., \code{show_heatmap = FALSE} in \code{MorphoEnrichment}),
you can still use \code{top_n_heatmap} to generate a new heatmap, as long as the enrichment matrix
and statistics are present.
}
\examples{
\dontrun{
# Run enrichment
enrichment <- MorphoEnrichment(microglia, group_by = "gmm_cluster")

# Show the default heatmap (as stored)
PlotEnrichment(enrichment)

# Show top 5 features per group (default)
PlotEnrichment(enrichment, top_n_heatmap = 5)

# Show top 5 features globally by significance
PlotEnrichment(enrichment, top_n_heatmap = 5, top_per_group = FALSE)

# Show top 3 per group
PlotEnrichment(enrichment, top_n_heatmap = 3)

# If the stored heatmap is missing, you can still re-generate
enrichment_no_plot <- MorphoEnrichment(microglia, group_by = "gmm_cluster", show_heatmap = FALSE)
PlotEnrichment(enrichment_no_plot, top_n_heatmap = 8)
}
}
\seealso{
\code{\link{MorphoEnrichment}} for generating enrichment results,
\code{\link{GetTopEnrichedFeatures}} for extracting top features.
}
\author{
MicroFaceV2 Package Developers
}
\keyword{plotting}
\keyword{visualization}
\keyword{enrichment}
