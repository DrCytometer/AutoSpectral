# plot_instrument_comparison.R
#
# Panels for the instrument comparison (see instrument_comparison_data.R).
# Biplots of one unmixed sample are create.biplot(); biplots that overlay the
# same cells unmixed with several control sets are create.brightness.biplot(),
# which uses the same biexponential axes.

instrument.control.labels <- c(
  Cells = "Cells", BD = "BD CompBeads", BDPlus = "BD CompBeads Plus",
  SpectraCompDim = "SpectraComp dim", SpectraCompBright = "SpectraComp bright" )

#' Control colours: manuscript.colors()$particle, with a lighter SpectraComp
#' for the dim beads and a darker BD for BD CompBeads Plus.
instrument.colors <- function() {
  p <- manuscript.colors()$particle
  c( Cells = p[[ "Cells" ]], BD = p[[ "BD" ]], BDPlus = "#8C1C3A",
     SpectraCompDim = "#FDBF6F", SpectraCompBright = p[[ "SpectraComp" ]] )
}

#' AutoSpectral parameters with small text, for multi-panel figures
instrument.asp <- function( cytometer, text.size = 6.5, title.size = 8, point.size = 1.2 ) {
  asp <- get.autospectral.param( instrument.settings[[ cytometer ]]$asp.name )
  asp$figure.axis.text.size <- text.size; asp$figure.axis.title.size <- title.size
  asp$figure.gate.point.size <- point.size; asp$figure.margin <- 2
  asp
}

# Lower axis limit: create.biplot()'s default of -5000, extended when events
# (e.g. over-subtracted by a poor control) lie below it, so none are dropped.
instrument.axis.min <- function( ... ) min( -5000, 1.3 * min( vapply( list( ... ), stats::quantile, numeric( 1 ), 0.001 ) ) )

#' create.biplot() grid: `dye` against every other dye, pooled PBMC, one
#' column pair per dye (first and second control set side by side)
plot.instrument.biplots <- function( d, matrices, dye, controls, asp, width.basis = -1000, pairs.per.row = 3 ) {
  u <- lapply( matrices[ controls ], function( m ) unmix.ols( d$pool, m ) )
  y.min <- do.call( instrument.axis.min, unname( lapply( u, function( z ) z[ , dye ] ) ) )
  plots <- list()
  for ( x in setdiff( instrument.dyes, dye ) ) {
    x.min <- do.call( instrument.axis.min, unname( lapply( u, function( z ) z[ , x ] ) ) )
    for ( ct in controls )
      plots[[ length( plots ) + 1 ]] <- create.biplot(
        u[[ ct ]], x.dim = x, y.dim = dye, asp = asp, x.min = x.min, y.min = y.min,
        x.width.basis = width.basis, y.width.basis = width.basis, save = FALSE ) +
        ggplot2::labs( title = instrument.control.labels[[ ct ]] ) +
        ggplot2::theme( aspect.ratio = 1, plot.title = ggplot2::element_text( size = 7, margin = ggplot2::margin( b = 1 ) ) )
  }
  cowplot::plot_grid( plotlist = plots, ncol = pairs.per.row * length( controls ) )
}

#' Channel with the largest |SSI| for `dye` over a list of SSI matrices
worst.channel <- function( ssi, dye ) {
  worst <- Reduce( pmax, lapply( ssi, function( s ) abs( s[ dye, ] ) ) )
  names( which.max( worst ) )
}

#' Overlay of one single-stained PBMC control unmixed with several matrices
#'
#' @param matrices Named list of mixing matrices, drawn first to last.
#' @param colors,labels Named by names( matrices ). The SSI in `y` is added to
#'   the label.
plot.instrument.overlay <- function( d, matrices, dye, y, asp, colors, labels, title = NULL,
                                     width.basis = -1000, point.alpha = 0.6 ) {
  args <- instrument.overlay.args( d, matrices, dye, y, asp, colors, labels, width.basis, point.alpha )
  do.call( create.brightness.biplot, c( args, list( title = title, drop.linear.breaks = TRUE, legend.text.size = 6.5 ) ) ) +
    ggplot2::theme( aspect.ratio = 1 )
}

#' Arguments for create.brightness.biplot(), so that Manuscript_figures.R can
#' draw the same overlay at print size without the raw events
instrument.overlay.args <- function( d, matrices, dye, y, asp, colors, labels, width.basis = -1000, point.alpha = 0.6 ) {
  u <- lapply( matrices, function( m ) unmix.ols( d$gated$Cells[[ dye ]], m ) )
  ssi <- vapply( matrices, function( m ) instrument.ssi( d, m )[ dye, y ], numeric( 1 ) )
  list( populations = lapply( u, function( z ) z[ , c( dye, y ) ] ), x.dim = dye, y.dim = y, asp = asp, population.colors = colors,
        legend.labels = stats::setNames( sprintf( "%s (SSI %.1f)", labels[ names( matrices ) ], ssi ), names( matrices ) ),
        x.min = do.call( instrument.axis.min, unname( lapply( u, function( z ) z[ , dye ] ) ) ),
        y.min = do.call( instrument.axis.min, unname( lapply( u, function( z ) z[ , y ] ) ) ),
        x.width.basis = width.basis, y.width.basis = width.basis, point.alpha = point.alpha )
}

#' spectral.mismatch.plot() of one dye: every bead type against cells
#'
#' Spectra are scaled to peak = 1. Bars are cells minus beads.
plot.instrument.spectra <- function( matrices, dye, colors, asp, title = NULL, show.legend = TRUE, base.size = 8 ) {
  beads <- setdiff( names( matrices ), "Cells" )
  spectral.mismatch.plot(
    ref.spectrum = matrices$Cells[ dye, ],
    test.spectrum = do.call( rbind, lapply( matrices[ beads ], function( m ) m[ dye, ] ) ),
    ref.label = instrument.control.labels[[ "Cells" ]], test.label = unname( instrument.control.labels[ beads ] ),
    fluorophore.colors = unname( c( "black", colors[ beads ] ) ),
    title = title, y.label = paste( dye, "signal" ), diff.label = "Cells - beads", legend.title = NULL,
    asp = asp, normalization = "max", show.angle = TRUE, label.every = NULL, label.angle = 90,
    panel.heights = c( 1, 1 ), show.legend = show.legend, line.width = 0.5, point.size = 0.4, base.size = base.size, axis.text.size = 5.5, save = FALSE )
}

#' Peak-detector histograms of one dye on the biexponential scale of the biplots
plot.instrument.histogram <- function( d, dye, controls, asp, colors, title = NULL, width.basis = -1000, base.size = 8 ) {
  hi <- asp$expr.data.max; lo <- -5000
  trans <- biexp.transform( channelRange = asp$default.transformation.param$length, maxValue = hi,
                            pos = log10( hi ) - 1, neg = 0, widthBasis = width.basis )
  edges <- seq( trans( lo ), trans( hi ), length.out = 129 )
  df <- do.call( rbind, lapply( controls, function( ct ) {
    v <- d$gated[[ ct ]][[ dye ]][ , d$settings$peak[[ dye ]] ]
    h <- .hist.counts( trans( v ), edges ); h <- as.vector( .gauss.matrix( 128, 1, 3 ) %*% h )
    data.frame( Control = ct, x = ( edges[ -1 ] + edges[ -129 ] ) / 2, y = 100 * h / max( h ) ) } ) )
  df$Control <- factor( df$Control, levels = controls )
  b <- c( 0, 10^( 4:7 ) ); b <- b[ b < hi ]
  ggplot2::ggplot( df, ggplot2::aes( x, y, fill = Control, colour = Control ) ) +
    ggplot2::geom_area( position = "identity", alpha = 0.35, linewidth = 0.4 ) +
    ggplot2::scale_fill_manual( values = colors, labels = instrument.control.labels, name = NULL ) +
    ggplot2::scale_colour_manual( values = colors, labels = instrument.control.labels, name = NULL ) +
    ggplot2::scale_x_continuous( breaks = trans( b ), labels = parse( text = ifelse( b == 0, "0", paste0( "10^", log10( pmax( b, 1 ) ) ) ) ) ) +
    ggplot2::labs( x = paste0( dye, " (", sub( "-A$", "", d$settings$peak[[ dye ]] ), ")" ), y = "Events (% of mode)", title = title ) +
    ggplot2::theme_bw( base_size = base.size ) +
    ggplot2::theme( panel.grid = ggplot2::element_blank(), legend.position = "none",
                    plot.title = ggplot2::element_text( size = base.size + 1, face = "bold" ) )
}

#' Angle against bead brightness, one facet per cytometer, with within-dye fits
plot.brightness.regression <- function( table, fits, colors, base.size = 8, nrow = 1 ) {
  lev <- unique( table$Cytometer )
  table$Cytometer <- factor( table$Cytometer, levels = lev ); fits$Cytometer <- factor( fits$Cytometer, levels = lev )
  table$Gate <- factor( table$Gate, levels = c( "Low", "Middle", "High" ) )
  line <- do.call( rbind, lapply( seq_len( nrow( fits ) ), function( i ) {
    t <- table[ table$Cytometer == fits$Cytometer[ i ], ]
    x <- range( t$Relative.brightness ); gm <- function( v ) exp( mean( log( v ) ) )
    data.frame( Cytometer = fits$Cytometer[ i ], x = x,
                y = gm( t$Angle ) * ( x / gm( t$Relative.brightness ) )^log2( fits$Fold.per.doubling[ i ] ) ) } ) )
  fits$Label <- sprintf( "\u00d7%.2f per doubling\n(%.2f\u2013%.2f)", fits$Fold.per.doubling, fits$Lower, fits$Upper )
  ggplot2::ggplot( table, ggplot2::aes( Relative.brightness, Angle ) ) +
    ggplot2::geom_line( ggplot2::aes( group = interaction( Fluorophore, Bead ) ), colour = "grey75", linewidth = 0.25 ) +
    ggplot2::geom_point( ggplot2::aes( colour = Bead, shape = Gate ), size = 1.3 ) +
    ggplot2::geom_line( data = line, ggplot2::aes( x, y ), linewidth = 0.7 ) +
    ggplot2::geom_text( data = fits, ggplot2::aes( x = Inf, y = Inf, label = Label ), hjust = 1.05, vjust = 1.2,
                        size = 7 / ggplot2::.pt, lineheight = 0.95 ) +
    ggplot2::facet_wrap( ~ Cytometer, nrow = nrow ) +
    ggplot2::scale_x_log10( breaks = c( 0.01, 0.1, 1, 10 ), labels = c( "0.01", "0.1", "1", "10" ) ) +
    ggplot2::scale_y_log10( breaks = c( 0.3, 1, 3, 10 ), labels = c( "0.3", "1", "3", "10" ),
                            expand = ggplot2::expansion( mult = c( 0.05, 0.25 ) ) ) +
    ggplot2::scale_colour_manual( values = colors, labels = instrument.control.labels, name = NULL ) +
    ggplot2::scale_shape_manual( values = c( Low = 25, Middle = 16, High = 17 ), name = "Gate" ) +
    ggplot2::labs( x = "Bead brightness relative to cells", y = "Spectral angle, beads vs cells (\u00b0)" ) +
    ggplot2::theme_bw( base_size = base.size ) +
    ggplot2::theme( aspect.ratio = 1, panel.grid = ggplot2::element_blank(), legend.position = "bottom",
                    strip.background = ggplot2::element_rect( fill = "grey92", colour = NA ),
                    strip.text = ggplot2::element_text( face = "bold" ) )
}

#' SSI heatmaps, cytometer (rows) x control set (columns)
plot.instrument.ssi <- function( results, limit = 5, base.size = 7 ) {
  df <- do.call( rbind, lapply( names( results ), function( cy ) do.call( rbind, lapply( names( results[[ cy ]]$ssi ), function( ct ) {
    s <- results[[ cy ]]$ssi[[ ct ]]
    data.frame( Cytometer = cy, Control = ct, Stained = rownames( s )[ row( s ) ], Channel = colnames( s )[ col( s ) ],
                SSI = pmax( pmin( as.vector( s ), limit ), -limit ) ) } ) ) ) )
  df$Cytometer <- factor( df$Cytometer, levels = names( results ) )
  df$Control <- factor( df$Control, levels = names( instrument.control.labels ), labels = instrument.control.labels )
  df$Stained <- factor( df$Stained, levels = rev( instrument.dyes ) ); df$Channel <- factor( df$Channel, levels = instrument.dyes )
  ggplot2::ggplot( df, ggplot2::aes( Channel, Stained, fill = SSI ) ) + ggplot2::geom_tile() +
    ggplot2::facet_grid( Cytometer ~ Control ) +
    ggplot2::scale_fill_distiller( palette = "RdBu", limits = c( -limit, limit ), na.value = "grey75" ) +
    ggplot2::labs( x = "Channel", y = "Single-stained cells" ) +
    ggplot2::theme_minimal( base_size = base.size ) +
    ggplot2::theme( aspect.ratio = 1, axis.text.x = ggplot2::element_text( angle = 90, hjust = 1, vjust = 0.5 ), panel.grid = ggplot2::element_blank() )
}
