PlotImageSpatial <- function(microface_obj,
                             image_path = NULL,
                             image_number = 1,
                             x_coord = "Center_X_soma.1",
                             y_coord = "Center_Y_soma.1",
                             color_by = NULL,
                             size_by = NULL,
                             shape_by = NULL,
                             image_alpha = 0.8,
                             crop = FALSE,
                             pt_size = 1.5,
                             alpha = 0.7,
                             palette = NULL,
                             show_legend = TRUE,
                             image_width = NULL,
                             image_height = NULL,
                             margin = 0.05,
                             verbose = TRUE,
                             ...) {

  # ---- Determine image path ----
  if (is.null(image_path)) {
    if (!is.null(microface_obj$images)) {
      if (!is.null(microface_obj$images$full_path)) {
        image_path <- microface_obj$images$full_path
      } else if (!is.null(microface_obj$images$unique_paths)) {
        if (is.numeric(image_number) && image_number <= length(microface_obj$images$unique_paths)) {
          image_path <- microface_obj$images$unique_paths[image_number]
        } else {
          image_path <- microface_obj$images$default_path
          warning("Multiple images found, using default (first). Use 'image_number' to choose.")
        }
      } else {
        stop("No image path found in object and none provided. Please supply 'image_path'.")
      }
    } else {
      stop("No image path found in object and none provided. Please supply 'image_path'.")
    }
  }

  if (!file.exists(image_path)) {
    warning(sprintf("Image file '%s' does not exist. Plotting without background.", image_path))
    image_path <- NULL
  }

  # ---- Get spatial data ----
  plot_data <- GetReductions(
    microface_obj,
    reduction = "pca",
    components = "2d",
    include_metadata = TRUE,
    include_features = FALSE
  )

  if (!x_coord %in% colnames(plot_data)) {
    stop(sprintf("Column '%s' not found", x_coord))
  }
  if (!y_coord %in% colnames(plot_data)) {
    stop(sprintf("Column '%s' not found", y_coord))
  }

  # ---- Get image dimensions ----
  img <- NULL
  img_width <- NULL
  img_height <- NULL

  # 1. User-provided dimensions
  if (!is.null(image_width) && !is.null(image_height)) {
    img_width <- image_width
    img_height <- image_height
    if (verbose) message("Using user-provided image dimensions: ", img_width, " × ", img_height)
  }
  # 2. Stored in object (from import)
  else if (!is.null(microface_obj$images$width) && !is.null(microface_obj$images$height)) {
    img_width <- microface_obj$images$width
    img_height <- microface_obj$images$height
    if (verbose) message("Using stored image dimensions: ", img_width, " × ", img_height)
  }
  # 3. Read image file to get dimensions
  else if (!is.null(image_path) && file.exists(image_path)) {
    ext <- tolower(tools::file_ext(image_path))
    if (ext == "png") {
      if (!requireNamespace("png", quietly = TRUE)) {
        stop("Package 'png' is required. Install with: install.packages('png')")
      }
      img <- png::readPNG(image_path)
      img_height <- nrow(img)
      img_width <- ncol(img)
      if (length(dim(img)) == 3) {
        img_height <- dim(img)[1]
        img_width <- dim(img)[2]
      }
    } else if (ext %in% c("jpg", "jpeg")) {
      if (!requireNamespace("jpeg", quietly = TRUE)) {
        stop("Package 'jpeg' is required. Install with: install.packages('jpeg')")
      }
      img <- jpeg::readJPEG(image_path)
      img_height <- nrow(img)
      img_width <- ncol(img)
      if (length(dim(img)) == 3) {
        img_height <- dim(img)[1]
        img_width <- dim(img)[2]
      }
    } else if (ext %in% c("tif", "tiff")) {
      if (!requireNamespace("tiff", quietly = TRUE)) {
        stop("Package 'tiff' is required for TIFF files. Install with: install.packages('tiff')")
      }
      img <- suppressWarnings(tiff::readTIFF(image_path))
      img_height <- nrow(img)
      img_width <- ncol(img)
      if (length(dim(img)) == 3) {
        img_height <- dim(img)[1]
        img_width <- dim(img)[2]
      }
      if (max(img, na.rm = TRUE) > 1) {
        img <- img / 255
      }
    } else {
      warning(sprintf("Unsupported image format: %s. Plotting without image.", ext))
    }
    if (verbose) message("Read image: ", img_width, " × ", img_height, " pixels")
  }

  # If still no dimensions, fallback to point ranges
  if (is.null(img_width) || is.null(img_height)) {
    x_range <- range(plot_data[[x_coord]], na.rm = TRUE)
    y_range <- range(plot_data[[y_coord]], na.rm = TRUE)
    x_pad <- diff(x_range) * margin
    y_pad <- diff(y_range) * margin
    img_width <- diff(x_range) + 2 * x_pad
    img_height <- diff(y_range) + 2 * y_pad
    warning("Could not determine image dimensions. Using point ranges as fallback.")
  }

  # ---- Set plot limits ----
  xlim <- c(0, img_width)
  ylim <- c(-img_height, 0)   # because we negate Y

  # ---- Build plot ----
  p <- ggplot2::ggplot()

  # ---- Add image ----
  if (!is.null(img)) {
    raster_grob <- grid::rasterGrob(
      image = img,
      interpolate = TRUE,
      gp = grid::gpar(alpha = image_alpha)
    )
    p <- p + ggplot2::annotation_custom(
      grob = raster_grob,
      xmin = xlim[1], xmax = xlim[2],
      ymin = ylim[1], ymax = ylim[2]
    )
  }

  # ---- Add points (Y negated) ----
  p <- p + ggplot2::geom_point(
    data = plot_data,
    mapping = ggplot2::aes(
      x = .data[[x_coord]],
      y = -.data[[y_coord]],
      color = if (!is.null(color_by)) .data[[color_by]] else NULL,
      size = if (!is.null(size_by)) .data[[size_by]] else NULL,
      shape = if (!is.null(shape_by)) .data[[shape_by]] else NULL
    ),
    size = pt_size,
    alpha = alpha,
    show.legend = show_legend
  )

  # ---- Fixed aspect ratio ----
  ratio <- diff(ylim) / diff(xlim)
  if (crop) {
    # Zoom to points with margin
    x_range <- range(plot_data[[x_coord]], na.rm = TRUE)
    y_range <- range(plot_data[[y_coord]], na.rm = TRUE)
    x_pad <- diff(x_range) * margin
    y_pad <- diff(y_range) * margin
    p <- p + ggplot2::coord_fixed(
      ratio = ratio,
      xlim = c(x_range[1] - x_pad, x_range[2] + x_pad),
      ylim = c(-y_range[2] - y_pad, -y_range[1] + y_pad)
    )
  } else {
    p <- p + ggplot2::coord_fixed(
      ratio = ratio,
      xlim = xlim,
      ylim = ylim
    )
  }

  # ---- Scales, labels, theme ----
  if (!is.null(color_by)) {
    color_data <- plot_data[[color_by]]
    if (is.numeric(color_data)) {
      if (!is.null(palette)) {
        if (palette %in% c("viridis", "magma", "plasma", "inferno", "cividis")) {
          p <- p + ggplot2::scale_color_viridis_c(option = palette)
        } else if (length(palette) == 1 && requireNamespace("RColorBrewer", quietly = TRUE) &&
                   palette %in% rownames(RColorBrewer::brewer.pal.info)) {
          p <- p + ggplot2::scale_color_distiller(palette = palette)
        } else if (is.character(palette)) {
          p <- p + ggplot2::scale_color_gradientn(colors = palette)
        }
      } else {
        p <- p + ggplot2::scale_color_viridis_c()
      }
    } else {
      if (!is.null(palette)) {
        p <- p + ggplot2::scale_color_manual(values = palette)
      }
    }
  }

  if (!is.null(size_by)) {
    p <- p + ggplot2::scale_size(range = c(1, 6))
  }
  if (!is.null(shape_by)) {
    p <- p + ggplot2::scale_shape_discrete()
  }

  plot_title <- sprintf("Spatial Plot - Colored by %s",
                        ifelse(is.null(color_by), "None", color_by))
  p <- p +
    ggplot2::labs(title = plot_title, x = x_coord, y = paste0("-", y_coord)) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      plot.title = ggplot2::element_text(hjust = 0.5, size = 14, face = "bold"),
      axis.title = ggplot2::element_text(size = 12),
      axis.text = ggplot2::element_text(size = 10),
      legend.title = ggplot2::element_text(size = 10),
      legend.text = ggplot2::element_text(size = 9),
      panel.grid = ggplot2::element_blank(),
      panel.border = ggplot2::element_rect(fill = NA, color = "black", linewidth = 0.5),
      legend.position = if (show_legend) "right" else "none"
    )

  return(p)
}
