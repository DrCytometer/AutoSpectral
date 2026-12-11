# spectral_trace.r

#' @title Plot Fluorophore Spectra Traces
#'
#' @description
#' This function plots the fluorophore spectra as normalized traces, optionally
#' splitting by excitation lasers, and saves the plots as JPEG files.
#'
#' @importFrom ggplot2 ggplot aes geom_path geom_point labs theme_minimal
#' @importFrom ggplot2 element_text facet_wrap ggsave theme scale_color_viridis_d
#' @importFrom ragg agg_jpeg agg_tiff agg_png
#'
#' @param spectral.matrix Matrix or dataframe containing spectral data. This
#' should be in format fluorophores x detectors. Row names will be used as the
#' fluorophore names. Column names will be used as the detectors (channels).
#' @param asp The AutoSpectral parameter list defined using
#' `get.autospectral.param`.
#' @param title Title for the plot. Default is `Fluorophore Spectra`
#' @param plot.dir Directory to save the plot files. Default is `NULL`, in
#' which case the current working directory will be used.
#' @param split.lasers Logical indicating whether to create a second plot split
#' by excitation lasers. Default is `TRUE`.
#' @param figure.spectra.line.size Numeric. Defines the width of the trace lines
#' on the plot. Default is `1`.
#' @param figure.spectra.point.size Numeric. Defines the size of the points
#' on the plot (one per detector). Default is `1`.
#' @param color.palette Optional character string defining the viridis color
#' palette to be used for the fluorophore traces. Default is `NULL`, in which
#' case default R Brewer colors will be assigned automatically. Options are the
#' viridis color options: `magma`, `inferno`, `plasma`, `viridis`, `cividis`,
#' `rocket`, `mako` and `turbo`.
#' @param show.legend Logical. If `TRUE`, figure legend will be included.
#' @param plot.width Optional numeric to manually set the plot width. Default
#' is `NULL`.
#' @param plot.height Optional numeric to manually set the plot width. Default
#' is `NULL`.
#' @param file.type Character string specifying the output file format. One of
#' `"jpg"` (default), `"jpeg"`, `"tiff"`, `"png"`, or `"pdf"`.
#' @param save Logical, if `TRUE`, saves a file to the `plot.dir`.
#' Otherwise, the plot will simply be created in the Viewer.
#'
#' @param color.by.laser Logical, default `TRUE`. Colour the detector axis
#'   labels by excitation laser (from `cytometer_database.csv`). Falls back to
#'   black labels if the detectors do not all map to the instrument's detectors.
#' @return Saves the plot(s) as image files in the specified directory.
#' @export

spectral.trace <- function(
    spectral.matrix,
    asp,
    title = "Fluorophore Spectra",
    plot.dir = NULL,
    split.lasers = TRUE,
    figure.spectra.line.size = 1,
    figure.spectra.point.size = 1,
    color.palette = NULL,
    show.legend = TRUE,
    plot.width = NULL,
    plot.height = NULL,
    file.type = "jpg",
    save = TRUE,
    color.by.laser = TRUE
  ) {

  # resolve output device and file extension from file.type
  file.type <- tolower( file.type )
  if ( file.type == "jpeg" ) file.type <- "jpg"
  file.type <- match.arg( file.type, c( "jpg", "tiff", "png", "pdf" ) )

  plot.device <- switch( file.type,
    jpg  = ragg::agg_jpeg,
    tiff = ragg::agg_tiff,
    png  = ragg::agg_png,
    pdf  = grDevices::pdf
  )

  # get excitation laser based on peak emission detector
  peak.detectors <- colnames( spectral.matrix )[ max.col( spectral.matrix ) ]

  # convert to data.frame for plotting
  fluor.spectra.plotting <- data.frame( spectral.matrix, check.names = FALSE )
  fluor.spectra.plotting$Fluorophore <- rownames( fluor.spectra.plotting )

  if ( is.null( plot.dir ) )
    plot.dir <- getwd()

  data.path <- system.file(
    "extdata", "cytometer_database.csv",
    package = "AutoSpectral"
  )

  # can only do splitting if we know the laser
  if ( data.path == "" ) {
    warning( "cytometer_database.csv.csv not found in extdata." )
    split.lasers <- FALSE
  }

  cytometer.database <- utils::read.csv( data.path )
  cytometer.database[ cytometer.database == "" ] <- NA

  if ( asp$cytometer == "Aurora" ) {
    if ( asp$cytometer.version == "NL" ) {
      detectors <- stats::setNames(
        cytometer.database$NorthernLights, cytometer.database$NorthernLights_laser )
    } else {
      detectors <- stats::setNames(
        cytometer.database$Aurora, cytometer.database$Aurora_laser )
    }
  } else if ( asp$cytometer == "ID7000" ) {
    detectors <- stats::setNames(
      .align.id7000.channels( cytometer.database$ID7000, colnames( spectral.matrix ) ),
      cytometer.database$ID7000_laser )
  } else if ( asp$cytometer %in% c( "FACSDiscover A8", "FACSDiscover S8", "FACSDiscover" ) ) {
    detectors <- stats::setNames(
      cytometer.database$Discover, cytometer.database$Discover_laser )
  } else if ( asp$cytometer == "Opteon" ) {
    detectors <- stats::setNames(
      cytometer.database$Opteon, cytometer.database$Opteon_laser )
  } else if ( asp$cytometer == "Mosaic" ) {
    detectors <- stats::setNames(
      cytometer.database$Mosaic, cytometer.database$Mosaic_laser )
  } else if ( asp$cytometer == "Xenith" ) {
    detectors <- stats::setNames(
      cytometer.database$Xenith, cytometer.database$Xenith_laser )
  } else if ( asp$cytometer == "Bigfoot" ) {
    detectors <- stats::setNames(
      cytometer.database$Bigfoot, cytometer.database$Bigfoot_laser )
  } else if ( asp$cytometer == "Symphony" ) {
    detectors <- stats::setNames(
      cytometer.database$A5SE, cytometer.database$A5SE_laser )
  } else if ( asp$cytometer == "CytoStellar" ) {
    detectors <- stats::setNames(
      cytometer.database$CytoStellar, cytometer.database$CytoStellar_laser )
  } else {
    warning( "Unsupported cytometer" )
    split.lasers <- FALSE
  }

  detectors <- detectors[ !is.na( detectors ) ]

  # organize fluorophores by excitation laser
  laser.order <- unique( names( detectors ) )

  # CytoStellar's database column stores base detector names (no -A/-H
  # suffix), since users may acquire either or both; strip the suffix from
  # the actual channel names before matching so laser assignment works
  # regardless of which suffix was acquired.
  peak.detectors.base <- if ( asp$cytometer == "CytoStellar" ) {
    sub( "-[AH]$", "", peak.detectors )
  } else {
    peak.detectors
  }

  laser.idx <- match( peak.detectors.base, detectors )

  fluor.spectra.plotting$Laser <- names( detectors )[ laser.idx ]
  fluor.spectra.plotting$Laser[ is.na( fluor.spectra.plotting$Laser ) ] <- "Violet"
  fluor.spectra.plotting$Laser <- factor(
    fluor.spectra.plotting$Laser,
    levels = laser.order
  )

  # set dimensions automatically
  if ( is.null( plot.width ) )
    plot.width <- max( ( ( ncol( fluor.spectra.plotting ) - 1 ) / 64 * 12 ), 3 )

  if ( is.null( plot.height ) )
    plot.height <- 5 + round( nrow( fluor.spectra.plotting ) / 8, 0 )

  # pivot to long format
  pivot.cols <- setdiff(
    colnames( fluor.spectra.plotting ),
    c( "Fluorophore", "Laser" )
  )

  # Pivot longer manually
  fluor.spectra.long <- data.frame(
    Fluorophore = rep( fluor.spectra.plotting$Fluorophore, times = length( pivot.cols ) ),
    Laser       = rep( fluor.spectra.plotting$Laser, times = length( pivot.cols ) ),
    Detector    = rep( pivot.cols, each = nrow( fluor.spectra.plotting ) ),
    Intensity   = as.vector( as.matrix( fluor.spectra.plotting[ , pivot.cols ] ) ),
    stringsAsFactors = FALSE
  )

  # set detectors as factor for plotting
  fluor.spectra.long$Detector <-  factor(
    fluor.spectra.long$Detector,
    levels = unique( fluor.spectra.long$Detector ),
    ordered = TRUE
  )

  # laser-coloured detector labels (shared by both plots)
  detector.levels <- levels( fluor.spectra.long$Detector )
  detector.x <- factor( detector.levels, levels = detector.levels, ordered = TRUE )
  laser.labels <- .laser.axis.labels(
    x = detector.x, labels = detector.levels, asp = asp,
    color.by.laser = color.by.laser, angle = 45, hjust = 1, vjust = 1
  )
  label.clip <- if ( laser.labels$mapped ) "off" else "on"

  # create main plot
  spectra.plot <- ggplot(
    fluor.spectra.long,
    aes(
      x = Detector,
      y = Intensity,
      group = Fluorophore,
      color = Fluorophore
      )
    ) +
    geom_path( linewidth = figure.spectra.line.size ) +
    geom_point( size = figure.spectra.point.size ) +
    labs( title = title,
         x = "Detector",
         y = "Normalized Intensity" ) +
    theme_minimal() +
    theme( axis.text.x = element_text( angle = 45, hjust = 1 )  ) +
    theme( legend.position = "bottom" ) +
    coord_cartesian( clip = label.clip ) +
    laser.labels$components

  # set the color palette on the plot
  if ( !is.null( color.palette ) )
    spectra.plot <- spectra.plot +
      scale_color_viridis_d( option = color.palette )

  if ( !show.legend )
    spectra.plot <- spectra.plot + theme( legend.position = "none" )

  if ( save ) {
    ggsave(
      file.path( plot.dir, sprintf( "%s.%s", title, file.type ) ),
      spectra.plot,
      device = plot.device,
      width = plot.width,
      height = plot.height,
      limitsize = FALSE
    )
  } else {
    return( spectra.plot )
  }

  # split into facets per laser excitation, if desired
  if ( split.lasers ) {
    # get number of lasers used
    laser.n <- length( unique( fluor.spectra.plotting$Laser ) )

    # labels only in the bottom facet (where the x axis is drawn)
    present.lasers <- levels( droplevels( fluor.spectra.long$Laser ) )
    bottom.facet <- data.frame( Laser = factor(
      utils::tail( present.lasers, 1 ), levels = levels( fluor.spectra.long$Laser ) ) )
    laser.labels.split <- .laser.axis.labels(
      x = detector.x, labels = detector.levels, asp = asp,
      color.by.laser = color.by.laser, angle = 45, hjust = 1, vjust = 1,
      facet = bottom.facet, verbose = FALSE
    )

    plot.height <- ( plot.height - 1 ) * laser.n

    spectra.plot.split <- ggplot(
      fluor.spectra.long,
      aes( x = Detector, y = Intensity, group = Fluorophore, color = Fluorophore )
      ) +
      geom_path( linewidth = figure.spectra.line.size ) +
      geom_point( size = figure.spectra.point.size ) +
      facet_wrap( ~ Laser, nrow = laser.n ) +
      labs(
        title = title,
        x = "Detector",
        y = "Normalized Intensity"
      ) +
      theme_minimal() +
      theme( axis.text.x = element_text( angle = 45, hjust = 1 ) ) +
      theme( legend.position = "bottom" ) +
      coord_cartesian( clip = label.clip ) +
      laser.labels.split$components

    if ( !is.null( color.palette ) )
      spectra.plot.split <- spectra.plot.split +
      scale_color_viridis_d( option = color.palette )

    if ( !show.legend )
      spectra.plot.split <- spectra.plot.split + theme( legend.position = "none" )

    # save or return the plot
    if ( save ) {
      ggsave(
        file.path( plot.dir, sprintf( "%s by laser.%s", title, file.type ) ),
        spectra.plot.split,
        device = plot.device,
        width = plot.width,
        height = plot.height,
        limitsize = FALSE
      )
    } else {
      return( spectra.plot.split )
    }
  }
}
