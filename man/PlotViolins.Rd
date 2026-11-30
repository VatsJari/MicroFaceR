\name{PlotViolins}
\alias{PlotViolins}
\title{Plot Violin + Box Plots of Any Feature by Metadata Group}
\description{
Creates violin plots with overlaid boxplots, where the x-axis is any
categorical column from the object's metadata and the y-axis is any numeric
column from the object (metadata, feature data, or computed features).
}
\usage{
PlotViolins(microface_obj, x, y, color_by = NULL, facet_by = NULL,
            split_by = NULL, pt_size = 0.4, alpha = 0.4, trim = TRUE,
            add_points = TRUE, add_stats = TRUE, palette = NULL,
            y_label = NULL, x_label = NULL, plot_title = NULL,
            show_legend = TRUE, scale_y = "none", ...)
}
\arguments{
\item{microface_obj}{A MicroFaceR object.}
\item{x}{Column name in metadata used for the x-axis.}
\item{y}{Column name of the numeric feature to plot. Can be in metadata,
  feature data, or computed features.}
\item{color_by}{Optional metadata column for violin colours. Defaults to x.}
\item{facet_by}{Optional metadata column to facet the plot.}
\item{split_by}{Optional metadata column to dodge violins (e.g. Sex when
  x = Genotype).}
\item{pt_size}{Jittered point size. Set 0 to hide points.}
\item{alpha}{Violin transparency.}
\item{trim}{If TRUE, violins are trimmed to the data range.}
\item{add_points}{If TRUE, adds jittered single-cell points.}
\item{add_stats}{If TRUE, adds mean +/- SD crossbars per group.}
\item{palette}{A colour vector, RColorBrewer name, or viridis option name.}
\item{y_label, x_label}{Optional axis labels.}
\item{plot_title}{Optional title.}
\item{show_legend}{Whether to show the colour legend.}
\item{scale_y}{Y-axis scale: "none", "log10", or "sqrt".}
\item{...}{Passed to \code{ggplot2::geom_violin()}.}
}
\value{
A \code{ggplot2} object.
}
\examples{
\dontrun{
PlotViolins(microglia, x = "gmm_cluster", y = "Area_cell")
PlotViolins(microglia, x = "Genotype", y = "RI", split_by = "Sex")
PlotViolins(microglia, x = "gmm_cluster", y = "Skeleton_Length",
            facet_by = "Hemisphere")
PlotViolins(microglia, x = "Genotype", y = "Area_cell", scale_y = "log10")
}
}
\seealso{
\code{\link{PlotReductions}}, \code{\link{PlotSpatial}},
\code{\link{PlotProportions}}, \code{\link{GetAvailableColumns}}
}
\author{MicroFaceR Package Developers}
\keyword{visualization}
\keyword{violin}
