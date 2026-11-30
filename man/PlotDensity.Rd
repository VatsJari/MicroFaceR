\name{PlotDensity}
\alias{PlotDensity}
\title{Plot 2-D Density of Cells in a Reduction or Spatial Space}
\description{
Draws a 2-D kernel density estimate of the cells as filled polygon (contour)
bins, coloured by density. Supports dimensionality reductions ("pca", "umap",
"tsne"), the original spatial coordinates ("spatial"), or any two numeric
columns ("custom"). Can be faceted by any metadata column, with optional
per-facet density normalisation.
}
\usage{
PlotDensity(microface_obj,
            space = c("pca", "umap", "tsne", "spatial", "custom"),
            x_col = NULL, y_col = NULL,
            facet_by = NULL, color_by = NULL,
            bins = 10, n_grid = 200,
            normalise_per_facet = TRUE,
            palette = "magma", contour_alpha = 0.45,
            pt_size = 0, pt_alpha = 0.25,
            x_label = NULL, y_label = NULL,
            plot_title = NULL, show_legend = TRUE, ...)
}
\arguments{
\item{microface_obj}{A MicroFaceR object.}
\item{space}{Which space to plot: "pca", "umap", "tsne", "spatial", "custom".}
\item{x_col, y_col}{Column names when space = "custom".}
\item{facet_by}{Optional metadata column to facet by.}
\item{color_by}{Optional metadata column to colour raw points by.}
\item{bins}{Number of contour levels. Default 10.}
\item{n_grid}{Grid resolution for the density estimate. Default 200.}
\item{normalise_per_facet}{If TRUE, each facet is normalised to its own peak.}
\item{palette}{A viridis option name or a two-colour vector.}
\item{contour_alpha}{Alpha of the inner white contour lines.}
\item{pt_size}{Point size (0 hides points).}
\item{pt_alpha}{Alpha of the points when shown.}
\item{x_label, y_label}{Optional axis labels.}
\item{plot_title}{Optional title.}
\item{show_legend}{Show the density colourbar?}
\item{...}{Passed to ggplot2::stat_density_2d_filled().}
}
\value{
A ggplot2 object.
}
\seealso{
\code{\link{PlotReductions}}, \code{\link{PlotSpatial}},
\code{\link{PlotViolins}}
}
\author{MicroFaceR Package Developers}
\keyword{visualization}
\keyword{density}
