# spectral_mismatch_plot.R

#' @title Spectral Mismatch Plot
#'
#' @description
#' Produces a two-panel diagnostic figure comparing one or more test spectra
#' with a reference spectrum. The upper panel overlays the normalised spectral
#' traces across all detectors. The lower panel, directly below it on the same
#' detector axis, shows the per-detector spectral difference (reference minus
#' test) as a bar chart, making it easy to identify channels where the spectra
#' diverge. With several test spectra the bars are grouped by detector and
#' coloured like the traces.
#'
#' By default the combined figure is saved as a JPEG to `plot.dir` and returned
#' invisibly as a `ggplot` / cowplot object so it can be embedded in downstream
#' reports or further modified. Optional arguments normalise the spectra,
#' hide the detectors of some lasers, print the cosine similarity, thin the
#' detector labels, add a laser colour key and skip saving, so the figure can
#' be used directly as a manuscript panel.
#'
#' @param ref.spectrum A named numeric vector (or single-row matrix) of
#' normalised spectral intensities for the reference spectrum. Names must
#' correspond to detector channel names.
#' @param test.spectrum A named numeric vector of normalised spectral
#' intensities for the test spectrum, or a matrix with one test spectrum per
#' row. Must have the same (column) names as `ref.spectrum`.
#' @param ref.label Character string used as the legend label for the reference
#' spectrum. If `NULL` (default), the `rownames()` of `ref.spectrum` is used
#' (`"Reference"` for a vector).
#' @param test.label Character vector of legend labels, one per test spectrum.
#' If `NULL` (default), the `rownames()` of `test.spectrum` are used (`"Test"`
#' for a vector).
#' @param title Character string used as both the plot title and the JPEG
#' filename stem. Default is `"Spectral comparison"`.
#' @param bar.color Fill color for the spectral-difference bar chart with one
#' test spectrum. Default is `"lightblue"`. With several, the bars take the
#' colors of the traces.
#' @param fluorophore.colors Character vector giving the line colors for the
#' reference and then each test spectrum. Overrides `color.palette` when
#' non-`NULL`. Default is `c("black", "red")`, continued with further colors
#' when there is more than one test spectrum.
#' @param plot.dir Directory to save the JPEG file. If `NULL` (default), the
#' current working directory is used. Created automatically if absent.
#' @param line.width Numeric. Line width for the spectral traces. Default `1`.
#' @param point.size Numeric. Point size for the spectral traces. Default `1`.
#' @param color.palette Optional viridis palette name (e.g., `"viridis"`,
#' `"plasma"`) used when `fluorophore.colors` is `NULL`. Ignored when
#' `fluorophore.colors` is set. Default is `NULL`.
#' @param show.legend Logical. Whether to display the color legend on the
#' upper panel. Default is `TRUE`.
#' @param plot.width Numeric. Width of the saved figure in inches. If `NULL`
#' (default), an automatic width is derived from the number of detectors
#' (approximately 12 inches per 64 channels, minimum 3 inches).
#' @param plot.height Numeric. Height of the saved figure in inches. If `NULL`
#' (default), an automatic height is derived from the number of spectra rows.
#' @param color.by.laser Logical, default `TRUE`. Colour the detector axis
#'   labels by excitation laser (from `cytometer_database.csv`). Falls back to
#'   black labels if the detectors do not all map to the instrument's detectors.
#' @param asp Optional AutoSpectral parameter list, used to identify the
#'   cytometer for the laser of each detector (`color.by.laser`,
#'   `exclude.lasers`, `show.laser.key`). If `NULL` (default), the cytometer is
#'   identified from the detector names.
#' @param normalization How both spectra are scaled before plotting and before
#'   the difference is taken, always over all detectors (before
#'   `exclude.lasers`): `"none"` (default; as supplied), `"max"` (peak = 1) or
#'   `"L2"` (unit Euclidean norm).
#' @param exclude.lasers Optional character vector of lasers (as named in
#'   `cytometer_database.csv`, e.g. `"DeepUV"`) whose detectors are left out of
#'   the display. Normalisation, and by default the cosine similarity, still
#'   use all detectors. Default `NULL`.
#' @param show.cosine Logical, default `FALSE`. Print the cosine similarity of
#'   the reference and each test spectrum in the upper panel.
#' @param cosine.on.plotted Logical, default `FALSE`. Calculate the cosine
#'   similarity on the displayed detectors only (otherwise on all detectors).
#' @param cosine.digits Integer, default `3`. Decimal places of the printed
#'   cosine similarity.
#' @param show.angle Logical, default `FALSE`. Print the spectral angle
#'   (degrees, `acos()` of the cosine similarity, as in
#'   `assess.mismatch.angle()`) in the upper panel. Uses the same detectors as
#'   the cosine similarity (`cosine.on.plotted`).
#' @param angle.digits Integer, default `1`. Decimal places of the printed
#'   spectral angle.
#' @param label.every Show every n-th detector label. Default `1` (every
#'   label); `NULL` chooses n so that at most about 70 labels are shown.
#' @param label.angle Numeric, default `45`. Angle of the detector labels
#'   (`90` for vertical labels).
#' @param trace.labels Logical, default `FALSE`: the detectors are labelled
#'   once, under the difference panel. `TRUE` repeats the labels under the upper
#'   panel, which moves the difference panel further down.
#' @param panel.heights Optional numeric vector of length 2, the relative heights
#'   of the upper and the difference panel (including their axis labels).
#'   Default `NULL`: `c( 1.5, 1 )`, or `c( 2, 1 )` with `trace.labels = TRUE`.
#' @param y.label Optional title of the upper panel's y axis. Default `NULL`:
#'   `"Intensity (L2-normalized)"` with `normalization = "L2"`, otherwise
#'   `"Normalized Intensity"`.
#' @param diff.label Optional title of the difference panel's y axis. Default
#'   `NULL`: `"Spectral Difference (ref - test)"`.
#' @param diff.limits Optional numeric vector of length 2 giving fixed y-axis
#'   limits for the difference panel, e.g. `c( -0.2, 0.2 )`, so that several
#'   figures share one scale. Default `NULL`: limits fitted to the data.
#' @param legend.position Position of the trace legend. Default `"bottom"`,
#'   below the difference panel (below the upper panel with
#'   `trace.labels = TRUE`).
#' @param legend.title Title of the trace legend. Default `"Fluorophore"`;
#'   `NULL` for none.
#' @param bar.line.width Numeric, default `0.5`. Outline width of the
#'   difference bars (thinner outlines suit instruments with many detectors).
#' @param show.laser.key Logical, default `FALSE`. Add a one-row key of the
#'   laser colours under the figure.
#' @param base.size Numeric, default `11`. Base font size (points).
#' @param axis.text.size Numeric. Detector label size in points. Default
#'   `NULL`: `0.8 * base.size`.
#' @param save Logical, default `TRUE`. Save the figure as
#'   `<plot.dir>/<title>.jpg`. `FALSE` only returns it.
#'
#' @return The combined cowplot object is returned invisibly, with the cosine
#' similarity as `attr(x, "cosine.similarity")`, the spectral angle in degrees
#' as `attr(x, "spectral.angle")` (both named by test label when there are
#' several test spectra) and the lasers of the
#' displayed detectors as `attr(x, "lasers")` (`NULL` if the lasers could not
#' be assigned). With `save = TRUE` (default) the figure is also saved to disk
#' as `<plot.dir>/<title>.jpg`.
#'
#' @importFrom ggplot2 ggplot aes geom_path geom_point geom_bar geom_col labs
#' @importFrom ggplot2 theme_minimal theme element_text scale_color_manual
#' @importFrom ggplot2 scale_color_viridis_d
#' @importFrom cowplot plot_grid
#' @importFrom ragg agg_jpeg
#'
#' @export

spectral.mismatch.plot <- function(
    ref.spectrum,
    test.spectrum,
    ref.label          = NULL,
    test.label         = NULL,
    title              = "Spectral comparison",
    bar.color          = "lightblue",
    fluorophore.colors = c( "black", "red" ),
    plot.dir           = NULL,
    line.width         = 1,
    point.size         = 1,
    color.palette      = NULL,
    show.legend        = TRUE,
    plot.width         = NULL,
    plot.height        = NULL,
    color.by.laser     = TRUE,
    asp                = NULL,
    normalization      = c( "none", "max", "L2" ),
    exclude.lasers     = NULL,
    show.cosine        = FALSE,
    cosine.on.plotted  = FALSE,
    cosine.digits      = 3,
    show.angle         = FALSE,
    angle.digits       = 1,
    label.every        = 1,
    label.angle        = 45,
    trace.labels       = FALSE,
    panel.heights      = NULL,
    y.label            = NULL,
    diff.label         = NULL,
    diff.limits        = NULL,
    legend.position    = "bottom",
    legend.title       = "Fluorophore",
    bar.line.width     = 0.5,
    show.laser.key     = FALSE,
    base.size          = 11,
    axis.text.size     = NULL,
    save               = TRUE
  ) {

  normalization <- match.arg( normalization )
  if ( !is.null( diff.limits ) && !( is.numeric( diff.limits ) && length( diff.limits ) == 2 ) )
    stop( "`diff.limits` must be NULL or a numeric vector of length 2.", call. = FALSE )
  if ( !is.null( panel.heights ) && !( is.numeric( panel.heights ) && length( panel.heights ) == 2 ) )
    stop( "`panel.heights` must be NULL or a numeric vector of length 2.", call. = FALSE )

  # --- input validation ---
  if ( !is.numeric( as.matrix( ref.spectrum ) ) || !is.numeric( as.matrix( test.spectrum ) ) ) {
    stop( "`ref.spectrum` and `test.spectrum` must be numeric.", call. = FALSE )
  }

  ref.spectrum  <- .mismatch.as.rows( ref.spectrum, "Reference" )[ 1, , drop = FALSE ]
  test.spectrum <- .mismatch.as.rows( test.spectrum, "Test" )
  n.test <- nrow( test.spectrum )

  if ( !identical( colnames( ref.spectrum ), colnames( test.spectrum ) ) ) {
    stop(
      "`ref.spectrum` and `test.spectrum` must have identical column names.",
      call. = FALSE
    )
  }

  if ( !is.null( test.label ) && length( test.label ) != n.test )
    stop( "`test.label` must have one label per test spectrum.", call. = FALSE )
  profile.names <- make.unique( as.character( c(
    if ( !is.null( ref.label ) ) ref.label else rownames( ref.spectrum ),
    if ( !is.null( test.label ) ) test.label else rownames( test.spectrum )
  ) ) )
  test.names <- profile.names[ -1 ]

  # --- normalisation, over all detectors ---
  profiles <- rbind( ref.spectrum, test.spectrum )
  rownames( profiles ) <- profile.names
  profiles <- profiles / switch(
    normalization,
    none = 1,
    max  = apply( profiles, 1, max ),
    L2   = sqrt( rowSums( profiles^2 ) )
  )
  detectors <- colnames( profiles )

  # --- lasers: display exclusion and key ---
  lasers <- NULL
  if ( !is.null( exclude.lasers ) || show.laser.key || isTRUE( color.by.laser ) )
    lasers <- .detector.lasers( detectors, asp = asp, verbose = FALSE )
  show <- rep( TRUE, length( detectors ) )
  if ( !is.null( exclude.lasers ) ) {
    if ( is.null( lasers ) ) {
      warning( "Lasers could not be assigned to the detectors; `exclude.lasers` ignored.",
               call. = FALSE )
    } else {
      show <- !( lasers %in% exclude.lasers )
    }
  }

  # --- cosine similarity ---
  cos.idx <- if ( cosine.on.plotted ) show else rep( TRUE, length( detectors ) )
  cos.sim <- cosine.similarity( profiles[ , cos.idx, drop = FALSE ] )[ 1, -1 ]
  names( cos.sim ) <- if ( n.test > 1 ) test.names else NULL
  # clamp for floating-point drift just outside [-1, 1] before acos()
  spec.angle <- acos( pmin( pmax( cos.sim, -1 ), 1 ) ) * 180 / pi

  pivot.cols <- detectors[ show ]
  shown.lasers <- if ( is.null( lasers ) ) NULL else unique( unname( lasers[ show ] ) )

  # --- detector labels ---
  if ( is.null( label.every ) ) label.every <- max( 1L, ceiling( length( pivot.cols ) / 70 ) )
  label.breaks <- pivot.cols[ seq( 1, length( pivot.cols ), by = label.every ) ]
  if ( is.null( axis.text.size ) ) axis.text.size <- 0.8 * base.size
  label.vjust <- if ( label.angle == 90 ) 0.5 else 1

  # --- output directory ---
  if ( save ) {
    if ( is.null( plot.dir ) ) plot.dir <- getwd()
    if ( !dir.exists( plot.dir ) ) dir.create( plot.dir, recursive = TRUE )
  }

  # --- automatic figure dimensions ---
  if ( is.null( plot.width ) )
    plot.width <- max( ( ( length( pivot.cols ) ) / 64 * 12 ), 3 )

  if ( is.null( plot.height ) )
    plot.height <- 5

  # --- long format (base R, no tidyr dependency) ---
  shown <- profiles[ , pivot.cols, drop = FALSE ]
  to.long <- function( m ) data.frame(
    Fluorophore = factor( rep( rownames( m ), times = ncol( m ) ), levels = rownames( m ) ),
    Detector    = factor( rep( pivot.cols, each = nrow( m ) ), levels = pivot.cols, ordered = TRUE ),
    Intensity   = as.vector( m )
  )
  spectra.long <- to.long( shown )

  # --- profile colours ---
  profile.colors <- if ( !is.null( fluorophore.colors ) ) {
    # a named vector is matched by label; otherwise reference first
    if ( !is.null( names( fluorophore.colors ) ) && all( profile.names %in% names( fluorophore.colors ) ) )
      fluorophore.colors <- fluorophore.colors[ profile.names ]
    extra <- setdiff( .mismatch.extra.colors, fluorophore.colors )
    rep_len( c( fluorophore.colors, extra ), length( profile.names ) )
  } else if ( !is.null( color.palette ) ) {
    viridisLite::viridis( length( profile.names ), option = color.palette )
  }
  if ( !is.null( profile.colors ) )
    profile.colors <- stats::setNames( unname( profile.colors ), profile.names )

  # --- laser-coloured detector labels ---
  laser.labels <- .laser.axis.labels(
    x = factor( label.breaks, levels = pivot.cols, ordered = TRUE ), labels = label.breaks,
    asp = asp, color.by.laser = color.by.laser, angle = label.angle, hjust = 1,
    vjust = label.vjust, size = axis.text.size
  )
  label.clip <- if ( laser.labels$mapped ) "off" else "on"

  if ( is.null( y.label ) )
    y.label <- if ( normalization == "L2" ) "Intensity (L2-normalized)" else "Normalized Intensity"
  if ( is.null( diff.label ) ) {
    diff.label <- if ( trace.labels ) "Spectral Difference (ref - test)" else "Difference\n(ref - test)"
  }

  x.text <- ggplot2::element_text( angle = label.angle, hjust = 1, vjust = label.vjust,
                                   size = axis.text.size )

  # --- upper panel: spectral traces ---
  spectra.plot <- ggplot2::ggplot(
    spectra.long,
    ggplot2::aes(
      x     = Detector,
      y     = Intensity,
      group = Fluorophore,
      color = Fluorophore
    )
  ) +
    ggplot2::geom_path( linewidth = line.width ) +
    ggplot2::geom_point( size = point.size ) +
    ggplot2::scale_x_discrete( breaks = label.breaks ) +
    ggplot2::labs(
      title = title,
      x     = if ( trace.labels ) "Detector" else NULL,
      y     = y.label,
      color = legend.title
    ) +
    ggplot2::theme_minimal( base_size = base.size ) +
    ggplot2::theme(
      axis.text.x    = x.text,
      legend.position = legend.position
    ) +
    ggplot2::coord_cartesian( clip = label.clip )

  spectra.plot <- if ( trace.labels ) {
    spectra.plot + laser.labels$components
  } else {
    spectra.plot + ggplot2::theme(
      axis.text.x = ggplot2::element_blank(),
      plot.margin = ggplot2::margin( 5.5, 5.5, 0, 5.5 )
    )
  }

  # cosine similarity and angle: one line each for a single test spectrum, one
  # line per spectrum for several
  stat.text <- cbind(
    if ( show.cosine ) sprintf( "cosine similarity = %s",
                                formatC( cos.sim, digits = cosine.digits, format = "f" ) ),
    if ( show.angle ) sprintf( "spectral angle = %s deg",
                               formatC( spec.angle, digits = angle.digits, format = "f" ) )
  )
  if ( !is.null( stat.text ) ) {
    stat.lines <- if ( n.test == 1 ) stat.text[ 1, ] else
      paste0( test.names, ": ", apply( stat.text, 1, paste, collapse = ", " ) )
    spectra.plot <- spectra.plot + ggplot2::annotate(
      "text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.6 * seq_along( stat.lines ),
      size = base.size * 0.32, label = stat.lines
    )
  }

  # apply color palette
  if ( !is.null( profile.colors ) )
    spectra.plot <- spectra.plot + ggplot2::scale_color_manual( values = profile.colors )

  if ( !show.legend ) {
    spectra.plot <- spectra.plot +
      ggplot2::theme( legend.position = "none" )
  }

  # --- lower panel: spectral difference ---
  # difference is always ref - test (after normalisation)
  delta <- matrix( shown[ rep( 1, n.test ), ], nrow = n.test, dimnames = list( test.names, pivot.cols ) ) -
    shown[ -1, , drop = FALSE ]
  delta.long <- to.long( delta )

  delta.plot <- ggplot2::ggplot(
    delta.long,
    ggplot2::aes( x = Detector, y = Intensity )
  )
  delta.plot <- if ( n.test == 1 ) {
    delta.plot + ggplot2::geom_bar(
      stat  = "identity",
      fill  = bar.color,
      color = "black",
      alpha = 0.7,
      linewidth = bar.line.width
    )
  } else {
    # grouped bars, no outline (it would hide the fill of thin bars)
    delta.plot + ggplot2::geom_col(
      ggplot2::aes( fill = Fluorophore ),
      position = ggplot2::position_dodge( width = 0.9 ), width = 0.9, show.legend = FALSE
    ) + if ( is.null( profile.colors ) ) NULL else ggplot2::scale_fill_manual( values = profile.colors )
  }
  delta.plot <- delta.plot +
    ggplot2::scale_x_discrete( breaks = label.breaks ) +
    ggplot2::labs( x = "Detector", y = diff.label ) +
    ggplot2::theme_minimal( base_size = base.size ) +
    ggplot2::theme(
      axis.text.x = x.text
    ) +
    ggplot2::coord_cartesian( ylim = diff.limits, clip = label.clip ) +
    laser.labels$components
  if ( !trace.labels )
    delta.plot <- delta.plot + ggplot2::theme( plot.margin = ggplot2::margin( 2, 5.5, 5.5, 5.5 ) )

  # --- combine panels ---
  # a bottom legend goes under the difference panel, so that nothing separates
  # it from the traces
  trace.legend <- NULL
  if ( !trace.labels && show.legend && identical( legend.position, "bottom" ) ) {
    trace.legend <- cowplot::get_plot_component(
      spectra.plot + ggplot2::theme(
        legend.margin = ggplot2::margin( 0, 0, 0, 0 ),
        legend.key.spacing.x = ggplot2::unit( base.size, "pt" ) ),
      "guide-box-bottom", return_all = TRUE )
    spectra.plot <- spectra.plot + ggplot2::theme( legend.position = "none" )
  }
  if ( is.null( panel.heights ) ) panel.heights <- if ( trace.labels ) c( 2, 1 ) else c( 1.5, 1 )

  combined.plot <- cowplot::plot_grid(
    spectra.plot,
    delta.plot,
    ncol        = 1,
    align       = "v",
    axis        = "lr",
    rel_heights = panel.heights
  )
  if ( !is.null( trace.legend ) )
    combined.plot <- cowplot::plot_grid( combined.plot, trace.legend, ncol = 1,
                                         rel_heights = c( 1, 0.07 ) )

  if ( show.laser.key ) {
    if ( is.null( shown.lasers ) ) {
      warning( "Lasers could not be assigned to the detectors; no laser key drawn.",
               call. = FALSE )
    } else {
      combined.plot <- cowplot::plot_grid(
        combined.plot, .laser.key.legend( shown.lasers, base.size = base.size ),
        ncol = 1, rel_heights = c( 1, 0.07 )
      )
    }
  }

  # --- save ---
  if ( save )
    ggplot2::ggsave(
      file.path( plot.dir, sprintf( "%s.jpg", title ) ),
      combined.plot,
      device    = ragg::agg_jpeg,
      width     = plot.width,
      height    = plot.height,
      limitsize = FALSE
    )

  attr( combined.plot, "cosine.similarity" ) <- cos.sim
  attr( combined.plot, "spectral.angle" ) <- spec.angle
  attr( combined.plot, "lasers" ) <- shown.lasers

  invisible( combined.plot )
}

# Trace colours after the default black and red, for more than one test spectrum.
.mismatch.extra.colors <- c( "#377EB8", "#FF7F00", "#4DAF4A", "#984EA3", "#A65628", "#F781BF" )

# Matrix of spectra (rows) with detector column names. A named vector becomes
# one row named `default.name`; rows without names are named after it.
.mismatch.as.rows <- function( x, default.name ) {
  if ( is.null( dim( x ) ) )
    return( matrix( as.numeric( x ), nrow = 1, dimnames = list( default.name, names( x ) ) ) )
  m <- as.matrix( x )
  if ( is.null( rownames( m ) ) )
    rownames( m ) <- if ( nrow( m ) == 1 ) default.name else paste( default.name, seq_len( nrow( m ) ) )
  m
}

#' One-row legend of laser colours
#'
#' @param lasers Laser names, in display order.
#' @param laser.colors Named colour vector (default `.laser.colors`).
#' @param base.size Base font size.
#' @return A legend grob for `cowplot::plot_grid()`.
#' @noRd
.laser.key.legend <- function( lasers, laser.colors = .laser.colors, base.size = 11 ) {
  lasers <- unique( lasers )
  key.cols <- laser.colors[ lasers ]
  key.cols[ is.na( key.cols ) ] <- "grey50"
  key.df <- data.frame( Laser = factor( lasers, levels = lasers ), x = 1, y = 1 )
  key.plot <- ggplot2::ggplot( key.df, ggplot2::aes( x, y, colour = Laser ) ) +
    ggplot2::geom_point( size = 2.5 ) +
    ggplot2::scale_colour_manual( values = stats::setNames( unname( key.cols ), lasers ),
                                  name = "Laser" ) +
    ggplot2::guides( colour = ggplot2::guide_legend( nrow = 1 ) ) +
    ggplot2::theme_void( base_size = base.size ) +
    ggplot2::theme(
      legend.position = "bottom",
      legend.direction = "horizontal",
      legend.margin = ggplot2::margin( 0, 0, 0, 0 )
    )
  cowplot::get_legend( key.plot )
}
