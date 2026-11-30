\name{GetTopEnrichedFeatures}
\alias{GetTopEnrichedFeatures}
\title{Get Top Enriched Features}
\description{
Extract the most enriched morphological features for each group
from enrichment results. Useful for identifying which features define each cluster
or condition.
}
\usage{
GetTopEnrichedFeatures(enrichment_results, n = 10, by = "both")
}
\arguments{
\item{enrichment_results}{A result object from \code{\link{MorphoEnrichment}}.}

\item{n}{Integer. Number of top features to return per group. Default: 10.}

\item{by}{Character. Direction of enrichment to consider:
  \itemize{
    \item{\code{"both"}: Returns features with the highest absolute enrichment (both up and down).}
    \item{\code{"positive"}: Returns only features with positive enrichment (up-regulated).}
    \item{\code{"negative"}: Returns only features with negative enrichment (down-regulated).}
  }
  Default: \code{"both"}.}
}
\value{
A data frame with columns:
  \itemize{
    \item{\code{Group}: Group/cluster name.}
    \item{\code{Feature}: Morphological feature name.}
    \item{\code{Enrichment}: Enrichment score (z-score).}
    \item{\code{Direction}: "Up" or "Down".}
  }
  Returns \code{NULL} if no features match the criteria.
}
\examples{
\dontrun{
enrichment <- MorphoEnrichment(microglia, group_by = "gmm_cluster")

# Top 5 features per cluster (both directions)
top5 <- GetTopEnrichedFeatures(enrichment, n = 5)

# Only positively enriched features
top_up <- GetTopEnrichedFeatures(enrichment, n = 5, by = "positive")

# Only negatively enriched features
top_down <- GetTopEnrichedFeatures(enrichment, n = 5, by = "negative")
}
}
\seealso{
\code{\link{MorphoEnrichment}} for generating enrichment results,
\code{\link{PlotEnrichment}} for visualisation.
}
\author{
MicroFaceV2 Package Developers
}
\keyword{enrichment}
\keyword{feature selection}
