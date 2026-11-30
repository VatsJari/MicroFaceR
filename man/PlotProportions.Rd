\name{PlotProportions}
\alias{PlotProportions}
\title{Plot Stacked Bar Plot of Proportions}
\description{
Create a stacked bar plot showing the proportion of one categorical
variable (fill) across categories of another variable (x). Useful for
visualizing cluster composition across experimental conditions, time points,
batches, or any other metadata grouping.
}
\usage{
PlotProportions(
  microface_obj,
  x,
  fill,
  facet_by = NULL,
  palette = NULL,
  x_label = NULL,
  fill_label = NULL,
  plot_title = NULL,
  show_percentages = FALSE,
  position = "fill",
  ...
)
}
\arguments{
\item{microface_obj}{A MicroFaceV2 object.}

\item{x}{Column name in metadata to use for the x-axis (grouping variable).}

\item{fill}{Column name in metadata to use for the fill (proportions within each x group).}

\item{facet_by}{Optional column name to facet the plot (wrap). Default: NULL.}

\item{palette}{Color palette for fill categories. Can be:
  \itemize{
    \item{Character vector of colors}
    \item{Name of an RColorBrewer palette (e.g., "Set1")}
    \item{Name of a viridis palette (e.g., "viridis")}
  }
  Default: NULL (uses default ggplot2 discrete palette).}

\item{x_label}{Label for x-axis. Default: NULL (uses column name).}

\item{fill_label}{Label for fill legend. Default: NULL (uses column name).}

\item{plot_title}{Custom plot title. Default: NULL (auto-generated).}

\item{show_percentages}{Logical. Add percentage labels on bars? Default: FALSE.}

\item{position}{Position adjustment for bars. Options: "stack", "dodge", "fill".
  Default: "fill" (proportions stacked to 1). If "dodge", shows counts instead.}

\item{...}{Additional arguments passed to \code{ggplot2::geom_bar()} (e.g., \code{alpha}, \code{size}).}
}
\value{
A \code{ggplot2} object.
}
\details{
This function computes the proportion of each fill category within each x group
and displays them as a stacked bar plot (or other position adjustments). It is
particularly useful for:
\itemize{
  \item{Visualizing cluster composition across experimental conditions.}
  \item{Showing how cell types are distributed across time points.}
  \item{Comparing batch effects or treatment groups.}
}

The \code{position} argument controls the bar layout:
\itemize{
  \item{\code{"fill"}: Bars are normalized to 1 (default). Good for proportions.}
  \item{\code{"stack"}: Counts are stacked (absolute numbers).}
  \item{\code{"dodge"}: Counts are placed side by side.}
}

To add percentage labels, set \code{show_percentages = TRUE}.
}
\examples{
\dontrun{
# Cluster composition across conditions
PlotProportions(microglia, x = "Condition", fill = "gmm_cluster")

# Facet by time point
PlotProportions(microglia, x = "Condition", fill = "gmm_cluster", facet_by = "Timepoint")

# Custom colors
PlotProportions(microglia, x = "Condition", fill = "gmm_cluster", palette = "Set2")

# Show absolute counts (not proportions)
PlotProportions(microglia, x = "Condition", fill = "gmm_cluster", position = "stack")

# Add percentage labels
PlotProportions(microglia, x = "Condition", fill = "gmm_cluster", show_percentages = TRUE)
}
}
\seealso{
\code{\link{PlotReductions}}, \code{\link{PlotSpatial}} for other visualizations.
}
\author{
MicroFaceV2 Package Developers
}
\keyword{visualization}
\keyword{proportions}
\keyword{barplot}
