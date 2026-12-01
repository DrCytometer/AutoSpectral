# plot_unmixed_mxn.R

# =============================================================================
# Internal helpers (not exported)
# =============================================================================

# -----------------------------------------------------------------------------
# .read.unmixed.input
#   Accepts either a path to an FCS file or an already-loaded matrix/data.frame.
#   Optionally subsets columns to `channels`.  Returns a plain matrix.
# -----------------------------------------------------------------------------
.read.unmixed.input <- function( unmixed.data, channels = NULL ) {

  if ( is.character( unmixed.data ) ) {
    if ( length( unmixed.data ) != 1L )
      stop( "`unmixed.data` must be a single file path or a matrix/data.frame.",
            call. = FALSE )
    if ( !file.exists( unmixed.data ) )
      stop( paste0( "FCS file not found: '", unmixed.data, "'" ), call. = FALSE )

    if ( !is.null( channels ) ) {
      probe.cols <- colnames( readFCS( unmixed.data, start.row = 1, end.row = 1 ) )
      missing.ch <- setdiff( channels, probe.cols )
      if ( length( missing.ch ) > 0 )
        stop(
          paste0(
            "The following requested channels are absent from the data: ",
            paste( missing.ch, collapse = ", " )
          ),
          call. = FALSE
        )
      return( readFCS( unmixed.data, columns = channels ) )
    }

    mat <- readFCS( unmixed.data )
  } else if ( is.matrix( unmixed.data ) || is.data.frame( unmixed.data ) ) {
    mat <- as.matrix( unmixed.data )
  } else {
    stop(
      "`unmixed.data` must be a file path, matrix, or data.frame.",
      call. = FALSE
    )
  }

  if ( !is.null( channels ) ) {
    missing.ch <- setdiff( channels, colnames( mat ) )
    if ( length( missing.ch ) > 0 )
      stop(
        paste0(
          "The following requested channels are absent from the data: ",
          paste( missing.ch, collapse = ", " )
        ),
        call. = FALSE
      )
    mat <- mat[ , channels, drop = FALSE ]
  } else {
    mat <- .drop.unnamed.channels( mat )
  }

  mat
}


# -----------------------------------------------------------------------------
# .drop.unnamed.channels
#   Subsets a matrix to columns with a non-blank name, warning about any that
#   are dropped. Used whenever the caller has not explicitly requested a
#   channel subset, so blank/NA column names (e.g. scatter parameters or
#   unlabeled detectors carried through from an FCS file) never reach the
#   plotting code, where they previously caused an opaque
#   "subscript out of bounds" error.
# -----------------------------------------------------------------------------
.drop.unnamed.channels <- function( mat ) {

  nm       <- colnames( mat )
  is.named <- !is.na( nm ) & nzchar( trimws( nm ) )

  if ( !all( is.named ) ) {
    n.dropped <- sum( !is.named )
    warning(
      paste0(
        n.dropped, " column", if ( n.dropped > 1 ) "s" else "",
        " with no channel name ", if ( n.dropped > 1 ) "were" else "was",
        " found in the data and will be excluded from the plot."
      ),
      call. = FALSE
    )
  }

  if ( !any( is.named ) )
    stop( "No named channels are available to plot.", call. = FALSE )

  mat[ , is.named, drop = FALSE ]
}


# -----------------------------------------------------------------------------
# .make.biexp.transforms
#   Builds a pair of logicle transform functions for x and y axes,
#   replicating the excess-width-basis workaround from create.biplot().
# -----------------------------------------------------------------------------
.make.biexp.transforms <- function(
    asp,
    x.min, x.max,
    y.min, y.max,
    x.width.basis,
    y.width.basis
  ) {

  # x transform
  if ( x.width.basis < -1000 ) {
    x.pos.log <- pmax( log10( x.max ) - 1 - log10( abs( x.width.basis + 1000 ) ), 2 )
  } else {
    x.pos.log <- log10( x.max ) - 1
  }

  # y transform
  if ( y.width.basis < -1000 ) {
    y.pos.log <- pmax( log10( y.max ) - 1 - log10( abs( y.width.basis + 1000 ) ), 2 )
  } else {
    y.pos.log <- log10( y.max ) - 1
  }

  tx <- biexp.transform(
    channelRange = asp$default.transformation.param$length,
    maxValue     = x.max,
    pos          = x.pos.log,
    neg          = asp$default.transformation.param$neg,
    widthBasis   = x.width.basis,
    inverse      = FALSE
  )

  ty <- biexp.transform(
    channelRange = asp$default.transformation.param$length,
    maxValue     = y.max,
    pos          = y.pos.log,
    neg          = asp$default.transformation.param$neg,
    widthBasis   = y.width.basis,
    inverse      = FALSE
  )

  list( x = tx, y = ty )
}


# -----------------------------------------------------------------------------
# .axis.setup
#   Returns named list: breaks, minor.breaks, limits (all data space), labels.
# -----------------------------------------------------------------------------
.axis.setup <- function( asp, dim.min, dim.max ) {
  axis <- .biexp.axis.breaks( asp$ribbon.breaks, c( dim.min, dim.max ) )
  list(
    breaks = axis$breaks,
    minor.breaks = axis$minor.breaks,
    limits = c( dim.min, dim.max ),
    labels = axis$labels
  )
}


# -----------------------------------------------------------------------------
# .make.panel
#   Produces a single ggplot panel (no save).  x.dim is the target fluorophore;
#   y.dim is the channel on the y-axis.  Dispatches to geom_hex or
#   geom_scattermore + stat_density_2d according to `use.hex`.
# -----------------------------------------------------------------------------
.make.panel <- function(
    plot.data,          # already-downsampled matrix / data.frame
    x.dim,
    y.dim,
    asp,
    tx,                 # pre-built biexp transform for x
    ty,                 # pre-built biexp transform for y
    x.axis,             # output of .axis.setup() for x
    y.axis,             # output of .axis.setup() for y
    use.hex    = TRUE,
    hex.bins   = 64,
    color.palette = "viridis",
    strip.axes = FALSE  # if TRUE, suppress axis text/title (for interior panels)
  ) {

  viridis.options <- c(
    "magma", "inferno", "plasma", "viridis",
    "cividis", "rocket", "mako", "turbo"
  )

  df <- data.frame(
    x.trans = tx( plot.data[ , x.dim ] ),
    y.trans = ty( plot.data[ , y.dim ] )
  )

  panel <- ggplot2::ggplot( df, ggplot2::aes( x = x.trans, y = y.trans ) )

  if ( use.hex ) {
    panel <- panel +
      ggplot2::geom_hex( bins = hex.bins, na.rm = TRUE )

    if ( color.palette %in% viridis.options ) {
      panel <- panel +
        ggplot2::scale_fill_viridis_c( option = color.palette )
    } else {
      panel <- panel +
        ggplot2::scale_fill_gradientn( colors = asp$density.palette.base.color )
    }
  } else {
    panel <- panel +
      scattermore::geom_scattermore(
        pointsize = asp$figure.gate.point.size,
        color     = "black",
        alpha     = 1,
        na.rm     = TRUE
      ) +
      ggplot2::stat_density_2d(
        ggplot2::aes( fill = ggplot2::after_stat( level ) ),
        geom  = "polygon",
        na.rm = TRUE
      )

    if ( color.palette %in% viridis.options ) {
      panel <- panel +
        ggplot2::scale_fill_viridis_c( option = color.palette )
    } else {
      panel <- panel +
        ggplot2::scale_fill_gradientn( colors = asp$density.palette.base.color )
    }
  }

  panel <- panel +
    ggplot2::scale_x_continuous(
      name         = x.dim,
      breaks       = tx( x.axis$breaks ),
      minor_breaks = tx( x.axis$minor.breaks ),
      limits       = tx( x.axis$limits ),
      labels       = x.axis$labels,
      guide        = ggplot2::guide_axis( minor.ticks = TRUE )
    ) +
    ggplot2::scale_y_continuous(
      name         = y.dim,
      breaks       = ty( y.axis$breaks ),
      minor_breaks = ty( y.axis$minor.breaks ),
      limits       = ty( y.axis$limits ),
      labels       = y.axis$labels,
      guide        = ggplot2::guide_axis( minor.ticks = TRUE )
    ) +
    ggplot2::theme_bw() +
    ggplot2::theme(
      plot.margin  = ggplot2::margin(
        asp$figure.margin, asp$figure.margin,
        asp$figure.margin, asp$figure.margin
      ),
      legend.position   = "none",
      axis.ticks        = ggplot2::element_line(
        linewidth = asp$figure.panel.line.size
      ),
      axis.minor.ticks.length = ggplot2::rel( 0.55 ),
      axis.text         = ggplot2::element_text(
        size = asp$figure.axis.text.size
      ),
      axis.title        = ggplot2::element_text(
        size = asp$figure.axis.title.size
      ),
      panel.border      = ggplot2::element_rect(
        fill = NA, linewidth = asp$figure.panel.line.size
      ),
      panel.grid.major  = ggplot2::element_blank(),
      panel.grid.minor  = ggplot2::element_blank()
    )

  if ( strip.axes ) {
    panel <- panel +
      ggplot2::theme(
        axis.text  = ggplot2::element_blank(),
        axis.title = ggplot2::element_blank(),
        axis.ticks = ggplot2::element_blank()
      )
  }

  panel
}


# -----------------------------------------------------------------------------
# .make.diagonal.hist
#   1-D density histogram for a single channel, used on the n×n diagonal.
# -----------------------------------------------------------------------------
.make.diagonal.hist <- function(
    plot.data,
    dim,
    asp,
    tx,
    x.axis,
    color.palette = "viridis",
    fill.color    = "steelblue"
  ) {

  df <- data.frame( x.trans = tx( plot.data[ , dim ] ) )

  ggplot2::ggplot( df, ggplot2::aes( x = x.trans ) ) +
    ggplot2::geom_histogram(
      fill     = fill.color,
      color    = "white",
      bins     = 60,
      na.rm    = TRUE
    ) +
    ggplot2::scale_x_continuous(
      name         = dim,
      breaks       = tx( x.axis$breaks ),
      minor_breaks = tx( x.axis$minor.breaks ),
      limits       = tx( x.axis$limits ),
      labels       = x.axis$labels,
      guide        = ggplot2::guide_axis( minor.ticks = TRUE )
    ) +
    ggplot2::labs( y = NULL ) +
    ggplot2::theme_bw() +
    ggplot2::theme(
      plot.margin       = ggplot2::margin(
        asp$figure.margin, asp$figure.margin,
        asp$figure.margin, asp$figure.margin
      ),
      legend.position   = "none",
      axis.ticks.y      = ggplot2::element_blank(),
      axis.text.y       = ggplot2::element_blank(),
      axis.ticks.x      = ggplot2::element_line(
        linewidth = asp$figure.panel.line.size
      ),
      axis.minor.ticks.length = ggplot2::rel( 0.55 ),
      axis.text.x       = ggplot2::element_text(
        size = asp$figure.axis.text.size
      ),
      axis.title        = ggplot2::element_text(
        size = asp$figure.axis.title.size
      ),
      panel.border      = ggplot2::element_rect(
        fill = NA, linewidth = asp$figure.panel.line.size
      ),
      panel.grid.major  = ggplot2::element_blank(),
      panel.grid.minor  = ggplot2::element_blank()
    )
}


# =============================================================================
# Exported function: unmixed.mxn.plot
# =============================================================================

#' @title m \eqn{\times} n Unmixed Biplot Grid
#'
#' @description
#' Produces a grid of scatter biplots comparing a set of m target fluorophores
#' (x-axis) against every other channel in the dataset (y-axis), and saves the
#' result as a multi-panel PDF.  Each target fluorophore defines one row of
#' panels; the columns correspond to all other selected channels.
#'
#' Data are downsampled once to `max.points` events before any panel is drawn,
#' so all panels share the same cell population.  Axis minima are auto-scaled
#' per channel using the 1st percentile of the data, floored at the
#' user-supplied `x.min` / `y.min`.
#'
#' Panels can use either `geom_hex` (default, fastest) or the standard
#' `geom_scattermore` + `stat_density_2d` combination from [create.biplot()].
#'
#' @param unmixed.data Either a character string giving the path to an unmixed
#' FCS file, or a numeric matrix / data.frame whose columns are fluorophore
#' channels and whose rows are cells.
#' @param fluorophore Character vector of length \eqn{m}. Names of the target
#' fluorophores to place on the x-axis (one row of panels per entry). Every
#' element must be present in `colnames(unmixed.data)` (or the FCS columns).
#' @param asp The AutoSpectral parameter list, created by
#' [get.autospectral.param()].
#' @param channels Optional character vector. Subset of channels to use as
#' y-axis columns. When `NULL` (default) all columns except those in
#' `fluorophore` are used. Must be present in the data if supplied.
#' @param gate.boundary Optional gate boundary, as returned by
#' `define.gate.landmarks()`, `define.gate.density()`, or `do.gate()` — a
#' list containing at least numeric `x` and `y` components describing the
#' polygon vertices. When supplied and `scatter.param` columns are present in
#' the data, events are gated with `apply.gate()` before downsampling to
#' `max.points`. When `scatter.param` columns are absent, gating is skipped
#' with a warning. Default `NULL` (no gating).
#' @param scatter.param Character vector of length 2 giving the names of the
#' two scatter columns to gate on when `gate.boundary` is supplied. Default
#' `asp$default.scatter.parameter`. Ignored if `gate.boundary` is `NULL`.
#' @param max.points Integer. Total number of events to retain after a single
#' random downsample applied before drawing any panel. Default `5e4`.
#' @param title Character string used as the PDF filename stem and as the
#' overall plot title. Default `"mxn_biplot"`.
#' @param biplot.size Numeric. Edge length in inches of each individual panel.
#' Default `3`.
#' @param n.col Integer. Number of panel columns per page. When `NULL`
#' (default) this is set to the number of y-axis channels, giving one row of
#' panels per target fluorophore on a single page.
#' @param x.min Numeric. Floor for the auto-scaled x-axis minimum (data
#' units). The actual minimum used is `min(auto, x.min)`. Default `-1000`.
#' @param y.min Numeric. Floor for the auto-scaled y-axis minimum (data
#' units). Default `-1000`.
#' @param x.width.basis Numeric. Width basis for the biexponential x-axis
#' transform (passed to `biexp.transform()`). Default `-1000`.
#' @param y.width.basis Numeric. Width basis for the biexponential y-axis
#' transform. Default `-1000`.
#' @param use.hex Logical. When `TRUE` (default), panels are rendered with
#' [ggplot2::geom_hex()] for speed. When `FALSE`, reverts to
#' [scattermore::geom_scattermore()] + [ggplot2::stat_density_2d()].
#' @param hex.bins Integer. Number of bins for `geom_hex` in each dimension.
#' Ignored when `use.hex = FALSE`. Default `64`.
#' @param color.palette Character string. Viridis palette name (`"viridis"`,
#' `"magma"`, `"inferno"`, `"plasma"`, `"cividis"`, `"rocket"`, `"mako"`,
#' `"turbo"`) or `"rainbow"` to use the package default gradient. Default
#' `"viridis"`.
#' @param file.type Character string specifying the output file format. One
#' of `"jpg"` (default), `"tiff"`, `"png"`, or `"pdf"`. Raster formats are
#' strongly recommended: a vector `"pdf"` records every hexagon/point as a
#' separate drawn object and becomes very slow and large as panel count
#' grows.
#' @param dpi Numeric. Resolution in dots per inch for raster `file.type`
#' values. Ignored for `"pdf"`. Default `150`.
#' @param max.canvas.px Numeric. Safety cap on the predicted raster edge in
#' pixels. If `n.col`, `biplot.size`, and `dpi` would exceed this, `dpi` is
#' automatically reduced (with a warning). Ignored for `"pdf"`. Default
#' `20000`.
#' @param output.dir Character string. Directory for the output file. Created
#' automatically if absent. Default `"."`.
#'
#' @return The combined [cowplot::plot_grid()] object is returned invisibly.
#' The figure is always written to `output.dir`.
#'
#' @importFrom ggplot2 ggplot aes geom_hex geom_histogram scale_x_continuous
#' @importFrom ggplot2 scale_y_continuous scale_fill_viridis_c scale_fill_gradientn
#' @importFrom ggplot2 stat_density_2d after_stat theme_bw theme element_line
#' @importFrom ggplot2 element_text element_rect element_blank margin labs ggsave
#' @importFrom scattermore geom_scattermore
#' @importFrom cowplot plot_grid
#' @importFrom ragg agg_jpeg agg_tiff agg_png
#'
#' @seealso [unmixed.nxn.plot()], [create.biplot()]
#'
#' @export

unmixed.mxn.plot <- function(
    unmixed.data,
    fluorophore,
    asp,
    channels      = NULL,
    gate.boundary = NULL,
    scatter.param = asp$default.scatter.parameter,
    max.points    = 5e4,
    title         = "mxn_biplot",
    biplot.size   = 3,
    n.col         = NULL,
    x.min         = -1000,
    y.min         = -1000,
    x.width.basis = -1000,
    y.width.basis = -1000,
    use.hex       = TRUE,
    hex.bins      = 64,
    color.palette = "viridis",
    file.type     = "jpg",
    dpi           = 150,
    max.canvas.px = 20000,
    output.dir    = "."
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

  # --- read and validate data ---
  mat <- .read.unmixed.input( unmixed.data, channels = NULL )

  # --- optional scatter gating (before column subsetting/downsampling) ---
  if ( !is.null( gate.boundary ) ) {
    has.scatter <- !is.null( scatter.param ) && all( scatter.param %in% colnames( mat ) )
    if ( has.scatter ) {
      mat <- apply.gate(
        flow.data     = mat,
        gate.boundary = gate.boundary,
        scatter.param = scatter.param,
        asp           = asp
      )
    } else {
      warning(
        paste0(
          "`gate.boundary` was supplied but scatter.param column(s) (",
          paste( scatter.param, collapse = ", " ),
          ") were not found in the data; skipping gating."
        ),
        call. = FALSE
      )
    }
  }

  missing.fluor <- setdiff( fluorophore, colnames( mat ) )
  if ( length( missing.fluor ) > 0 )
    stop(
      paste0(
        "The following `fluorophore` entries are absent from the data: ",
        paste( missing.fluor, collapse = ", " )
      ),
      call. = FALSE
    )

  # build y-axis channel set (everything not in `fluorophore`, then intersect
  # with user-supplied `channels` if provided)
  if ( is.null( channels ) ) {
    y.channels <- setdiff( colnames( mat ), fluorophore )
  } else {
    missing.ch <- setdiff( channels, colnames( mat ) )
    if ( length( missing.ch ) > 0 )
      stop(
        paste0(
          "The following `channels` are absent from the data: ",
          paste( missing.ch, collapse = ", " )
        ),
        call. = FALSE
      )
    y.channels <- setdiff( channels, fluorophore )
  }

  if ( length( y.channels ) == 0 )
    stop( "No y-axis channels remain after removing target `fluorophore`.",
          call. = FALSE )

  all.channels.needed <- unique( c( fluorophore, y.channels ) )
  mat <- mat[ , all.channels.needed, drop = FALSE ]

  # --- shared downsample ---
  if ( nrow( mat ) > max.points ) {
    set.seed( asp$bird.seed )
    mat <- mat[ sample( nrow( mat ), max.points ), , drop = FALSE ]
  }
  message( "\033[34mPlotting ", nrow( mat ), " events across ",
           length( fluorophore ), " \u00d7 ", length( y.channels ),
           " panels\033[0m" )

  # --- auto-scale axis minima (floor at user-supplied value) ---
  x.mins <- vapply( fluorophore, function( ch ) {
    min( stats::quantile( mat[ , ch ], 0.01 ) * 2, x.min )
  }, numeric( 1 ) )

  y.mins <- vapply( y.channels, function( ch ) {
    min( stats::quantile( mat[ , ch ], 0.01 ) * 2, y.min )
  }, numeric( 1 ) )
  names( y.mins ) <- y.channels

  data.max <- asp$expr.data.max

  # --- layout ---
  n.x <- length( fluorophore )
  n.y <- length( y.channels )
  if ( is.null( n.col ) ) n.col <- n.y
  n.col <- min( n.col, n.y )

  # --- precompute per-fluorophore x transforms/axes and per-channel y
  # transforms/axes once each, instead of rebuilding them on every one of
  # the n.x * n.y panel iterations ---
  x.transforms <- lapply( fluorophore, function( fl ) {
    .make.biexp.transforms(
      asp,
      x.min = x.mins[ fl ], x.max = data.max,
      y.min = 0,             y.max = data.max,   # y unused here
      x.width.basis = x.width.basis,
      y.width.basis = y.width.basis
    )$x
  } )
  names( x.transforms ) <- fluorophore

  x.axes <- lapply( fluorophore, function( fl )
    .axis.setup( asp, x.mins[ fl ], data.max )
  )
  names( x.axes ) <- fluorophore

  y.transforms <- lapply( y.channels, function( ch ) {
    .make.biexp.transforms(
      asp,
      x.min = 0,             x.max = data.max,   # x unused here
      y.min = y.mins[ ch ], y.max = data.max,
      x.width.basis = x.width.basis,
      y.width.basis = y.width.basis
    )$y
  } )
  names( y.transforms ) <- y.channels

  y.axes <- lapply( y.channels, function( ch )
    .axis.setup( asp, y.mins[ ch ], data.max )
  )
  names( y.axes ) <- y.channels

  # --- build all panels ---
  panel.list <- vector( "list", n.x * n.y )
  idx <- 1L

  for ( fl in fluorophore ) {
    for ( ch in y.channels ) {

      panel.list[[ idx ]] <- .make.panel(
        plot.data     = mat,
        x.dim         = fl,
        y.dim         = ch,
        asp           = asp,
        tx            = x.transforms[[ fl ]],
        ty            = y.transforms[[ ch ]],
        x.axis        = x.axes[[ fl ]],
        y.axis        = y.axes[[ ch ]],
        use.hex       = use.hex,
        hex.bins      = hex.bins,
        color.palette = color.palette
      )
      idx <- idx + 1L
    }
  }

  # --- arrange and save ---
  combined <- cowplot::plot_grid(
    plotlist = panel.list,
    ncol     = n.col
  )

  if ( !dir.exists( output.dir ) ) dir.create( output.dir, recursive = TRUE )

  page.width  <- n.col * biplot.size
  page.height <- ceiling( ( n.x * n.y ) / n.col ) * biplot.size

  if ( file.type != "pdf" ) {
    predicted.px <- max( page.width, page.height ) * dpi
    if ( predicted.px > max.canvas.px ) {
      dpi.adjusted <- max( 36, floor( max.canvas.px / max( page.width, page.height ) ) )
      warning(
        paste0(
          "Requested page (", round( page.width ), " x ", round( page.height ),
          " in at ", dpi, " dpi) would produce a raster edge of ",
          round( predicted.px ), "px, exceeding max.canvas.px = ", max.canvas.px,
          ". Reducing dpi to ", dpi.adjusted,
          ". Consider a smaller `n.col`, `biplot.size`, or subsetting fluorophores/channels."
        ),
        call. = FALSE
      )
      dpi <- dpi.adjusted
    }
  }

  out.file <- file.path( output.dir, paste0( title, ".", file.type ) )

  ggsave.args <- list(
    filename  = out.file,
    plot      = combined,
    device    = plot.device,
    width     = page.width,
    height    = page.height,
    dpi       = dpi,
    limitsize = FALSE
  )
  if ( file.type %in% c( "jpg", "png" ) ) ggsave.args$method <- "fast"

  do.call( ggplot2::ggsave, ggsave.args )

  message( "\033[32mSaved: ", out.file, "\033[0m" )

  invisible( combined )
}
