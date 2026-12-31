# =============================================================================
# Manuscript_figures.R
#
# Draws the five main figures and the supplementary figures of the bead-vs-cell
# manuscript at print size (180 mm wide, 600 dpi, text at least 7 pt) from the
# objects saved by the analysis scripts. Run these first, in any order:
#   Experiment_1_spectra.R, then Figure_1.R  Figure_2.R  Figure_3.R  Figure_4.R
#   Figure_instrument_comparison.R  CaptureBody.R  Gate_statistics.R
#   Supplementary_experiments.R  Background_figure.R (after Figure_3.R)
#
# Main figure   content                                       analysis script
#   1  the mismatch and its effect on unmixing: BV650 on
#      human cells; PerCP-Cy5.5 on four cytometers       Figure_instrument_comparison.R,
#                                                         Figure_1.R
#   2  bead type, two experiments on four cytometers      Figure_instrument_comparison.R,
#                                                         Figure_2.R
#   3  brightness of the bead control                     Figure_instrument_comparison.R
#   4  fluorochrome properties                            Figure_4.R
#   5  consequences and remedies                          Figure_4.R, CaptureBody.R,
#                                                         Supplementary_experiments.R
# Supplementary figures: gates; titration; per-cytometer estimates;
# replication; instrument comparison (further panels); checks; spectral
# variation; background and negative of cells (Figure_3.R) and of beads
# (Figure_3.R, Background_figure.R); unmixing of BV510; CaptureBody.
#
# OUTPUT  <output.dir>/Figure_<n>.png, Figure_S<n>.png; Figure_mismatch_plots.pdf
# =============================================================================

# ---- user settings ----------------------------------------------------------

proj.dir   <- Sys.getenv( "BEAD_CELL_DIR", "/Volumes/T7 Shield/Beads vs Cells" )
work.dir   <- Sys.getenv( "BEAD_CELL_OUT", file.path( proj.dir, "Manuscript" ) )
output.dir <- file.path( work.dir, "Figures" )
results.dir <- Sys.getenv( "BEAD_CELL_RESULTS", file.path( proj.dir, "20260130 beads cells", "results_lymphocyte_20261229" ) )

page.width <- 180 / 25.4   # in; 180 mm, the largest width the journal accepts
dpi        <- 600
base.size  <- 8
small.size <- 7
if ( !exists( "which.figures" ) ) which.figures <- NULL      # NULL = all, or e.g. c( "1", "S_gates", "mismatch" ); see sup.file

# Dyes with the same laser and a similar emission peak (Figure 5c): the choices
# available when a panel needs a far-red emitter from the blue laser
swap.dyes <- c( "PerCP-Cy5.5", "BB700", "RB705" )

# Examples of directly stained cells unmixed with each control (Figure 5f)
# the two dyes with the largest SSI of any control; all pairs in Figure S11c
capture.dyes <- c( "BV711", "PE" )

# Dyes plotted against BV650 in Figure 1b (all pairs: SSI heatmaps, supplement)
pair.dyes <- c( "BUV661", "BV605", "BV711" )

# ---- packages and functions -------------------------------------------------

library( ggplot2 ); library( cowplot ); library( AutoSpectral )
func.dir <- Sys.getenv( "BEAD_CELL_FUNCTIONS",
                        system.file( "scripts", "bead_cell", "figure_functions", package = "AutoSpectral" ) )
invisible( lapply( list.files( func.dir, pattern = "^[^.].*\\.R$", full.names = TRUE ), source ) )
dir.create( file.path( output.dir, "tables" ), recursive = TRUE, showWarnings = FALSE )

pal <- manuscript.colors()
bead.labels <- c( BD = "BD", UltraComp = "UltraComp", UltraCompSpectral = "UltraComp Spectral",
                  BioLegend = "BioLegend", SpectraComp = "SpectraComp" )
particle.labels <- c( Cells = "Cells", bead.labels )
cyto.order <- c( "Aurora", "A8", "ID7000", "Xenith" )

# File of each supplementary figure: the number in the manuscript
sup.file <- c( S_gates = "Figure_S1", S_titration = "Figure_S2", S_cytometers = "Figure_S3", S_replication = "Figure_S4",
               S_instruments = "Figure_S5", S_checks = "Figure_S6", S_variation = "Figure_S7", S_background_cells = "Figure_S8",
               S_background_beads = "Figure_S9", S_unmixing = "Figure_S10", S_capturebody = "Figure_S11" )

draw <- function( id ) is.null( which.figures ) || id %in% which.figures
objects <- function( n ) readRDS( file.path( work.dir, paste0( "Figure_", n ), "cache",
                                             paste0( "Figure_", n, "_objects.rds" ) ) )
save.figure <- function( plot, name, height, width = page.width )
  ggsave( file.path( output.dir, paste0( name, ".png" ) ), plot, device = ragg::agg_png,
          width = width, height = height, units = "in", dpi = dpi, bg = "white" )
grid.of <- function( ..., labels = NULL ) plot_grid( ..., labels = labels, label_size = 10,
                                                     label_fontface = "bold" )

theme.ms <- function() theme_bw( base_size = base.size ) + theme(
  axis.text = element_text( size = small.size, colour = "black" ),
  legend.text = element_text( size = small.size ), legend.title = element_text( size = small.size ),
  strip.text = element_text( size = base.size, face = "bold" ),
  strip.background = element_rect( fill = "grey92", colour = NA ),
  panel.grid.minor = element_blank(), plot.title = element_text( size = base.size ),
  legend.key.size = unit( 0.32, "cm" ), legend.margin = margin( 0, 0, 0, 0 ),
  plot.margin = margin( 4, 4, 4, 4 ) )

fmt.p <- function( p ) ifelse( is.na( p ), "", ifelse( p < 0.001, "P < 0.001",
  ifelse( p > 0.995, "P > 0.99", paste0( "P = ", formatC( signif( p, 2 ), digits = 2, format = "fg", flag = "#" ) ) ) ) )
P.ital <- function( x ) x

# Forest plot of ratios (2^Estimate): one row per Label, optional panels by
# Facet and shapes by Group; the estimate, CI and P are printed at the right
forest <- function( d, x.label, colors = NULL, group.colors = NULL, group.shapes = NULL,
                    text.margin = 122, x.breaks = c( 1/8, 1/4, 1/2, 1, 2, 4, 8, 16 ), dodge = 0.36 ) {
  d$Label <- factor( d$Label, levels = rev( unique( d$Label ) ) )
  d$R <- 2^d$Estimate; d$L <- 2^d$Lower; d$U <- 2^d$Upper
  d$y <- as.integer( d$Label )
  has.g <- "Group" %in% names( d )
  if ( has.g ) {
    lev <- unique( d$Group ); d$Group <- factor( d$Group, levels = lev )
    d$y <- d$y + ( ( length( lev ) + 1 ) / 2 - as.integer( d$Group ) ) * dodge
  }
  d$txt <- sprintf( "%.2f (%.2f\u2013%.2f), %s", d$R, d$L, d$U, fmt.p( d$P ) )
  d$Col <- if ( has.g && !is.null( group.colors ) ) as.character( d$Group ) else
    if ( !is.null( colors ) ) as.character( d$Key ) else "all"
  cols <- if ( has.g && !is.null( group.colors ) ) group.colors else if ( !is.null( colors ) ) colors else c( all = "black" )
  lim <- c( min( d$L, 1 ), max( d$U, 1 ) ) * c( 1 / 1.1, 1.1 )
  br <- x.breaks[ x.breaks >= lim[ 1 ] & x.breaks <= lim[ 2 ] ]
  p <- ggplot( d, aes( R, y ) ) +
    geom_vline( xintercept = 1, linetype = "dashed", colour = "grey40", linewidth = 0.3 ) +
    geom_errorbar( aes( xmin = L, xmax = U, colour = Col ), width = 0.18, linewidth = 0.4, orientation = "y" ) +
    ( if ( has.g ) geom_point( aes( colour = Col, fill = Col, shape = Group ), size = 1.7 ) else
      geom_point( aes( colour = Col, fill = Col ), shape = 21, size = 1.7 ) ) +
    geom_text( aes( x = Inf, label = txt ), hjust = -0.04, size = small.size / .pt ) +
    scale_colour_manual( values = cols, guide = "none" ) + scale_fill_manual( values = cols, guide = "none" ) +
    scale_x_continuous( trans = "log2", breaks = br, labels = function( x ) format( x, drop0trailing = TRUE, trim = TRUE ) ) +
    scale_y_continuous( breaks = seq_along( levels( d$Label ) ), labels = levels( d$Label ),
                        limits = c( 0.4, nlevels( d$Label ) + 0.6 ), expand = expansion( 0 ) ) +
    coord_cartesian( xlim = lim, clip = "off" ) + labs( x = x.label, y = NULL ) + theme.ms() +
    theme( panel.grid.major.y = element_blank(), plot.margin = margin( 4, text.margin, 4, 4 ) )
  if ( has.g ) {
    if ( is.null( group.shapes ) ) group.shapes <- c( 21, 24, 22 )[ seq_along( levels( d$Group ) ) ]
    p <- p + scale_shape_manual( values = unname( group.shapes ), name = NULL ) +
      guides( shape = guide_legend( override.aes = list( colour = cols[ levels( d$Group ) ],
                                                         fill = cols[ levels( d$Group ) ] ) ) ) +
      theme( legend.position = "top" )
  }
  if ( "Facet" %in% names( d ) ) {
    d$Facet <- factor( d$Facet, levels = unique( d$Facet ) )
    p$data <- d
    p <- p + facet_grid( Facet ~ ., switch = "y" ) +
      theme( strip.placement = "outside", strip.text.y.left = element_text( angle = 0, hjust = 1 ) )
  }
  p
}

# create.brightness.biplot() at print size, square panel
print.biplot <- function( args, title = NULL, legend.inside = TRUE, x.lab = NULL, y.lab = NULL ) {
  args$title <- title
  if ( !is.null( args$legend.labels ) ) args$legend.labels[] <- sub( "-0.0)", "0.0)", args$legend.labels, fixed = TRUE )
  args$drop.linear.breaks <- TRUE
  args$legend.text.size <- small.size
  args$legend.inside <- legend.inside
  args$point.size <- 1.6
  if ( !is.null( x.lab ) ) args$x.lab <- x.lab
  if ( !is.null( y.lab ) ) args$y.lab <- y.lab
  do.call( create.brightness.biplot, args ) + theme(
    aspect.ratio = 1, axis.text = element_text( size = small.size, colour = "black" ),
    axis.title = element_text( size = base.size ), plot.title = element_text( size = base.size, face = "plain" ),
    legend.key.size = unit( 0.28, "cm" ), legend.key.spacing.y = unit( 0, "pt" ),
    plot.margin = margin( 3, 4, 3, 4 ),
    panel.border = element_rect( fill = NA, linewidth = 0.5 ), axis.ticks = element_line( linewidth = 0.3 ) )
}

# Mismatch plot at print size: cosine and angle go into the title, the traces
# are named once per figure (trace.key())
mismatch <- function( ref, test, title, asp, exclude = NULL, label.every = 4, colors, normalization = "L2",
                      panel.heights = c( 1, 1 ), diff.label = "Difference", y.label = "Intensity" ) {
  s <- spectral.mismatch.plot( ref, test, save = FALSE, show.legend = FALSE, asp = asp )
  spectral.mismatch.plot(
    ref.spectrum = ref, test.spectrum = test, ref.label = "ref", test.label = "test",
    title = sprintf( "%scosine %.3f, angle %.1f\u00b0", title, attr( s, "cosine.similarity" ), attr( s, "spectral.angle" ) ),
    fluorophore.colors = colors, line.width = 0.4, point.size = 0.3, asp = asp, normalization = normalization,
    exclude.lasers = exclude, label.every = label.every, label.angle = 90, panel.heights = panel.heights,
    diff.label = diff.label, y.label = y.label, show.legend = FALSE, bar.line.width = 0.1,
    base.size = base.size, axis.text.size = small.size, save = FALSE )
}

# One-line key: lines for the traces, colored words for the lasers
trace.key <- function( traces, lasers = character( 0 ) ) {
  laser.names <- c( UV = "UV", Violet = "Violet", Blue = "Blue", YellowGreen = "Yellow-green", Red = "Red", IR = "Infrared" )
  d <- data.frame( x = 0, lab = names( traces ), col = unname( traces ) )
  w <- function( x ) 0.085 * nchar( x ) + 0.45
  d$x <- c( 0, cumsum( w( d$lab ) + 0.25 )[ -nrow( d ) ] )
  end <- d$x[ nrow( d ) ] + w( d$lab[ nrow( d ) ] ) + 0.3
  p <- ggplot( d ) + geom_segment( aes( x = x, xend = x + 0.25, y = 0, yend = 0 ), colour = d$col, linewidth = 0.8 ) +
    geom_text( aes( x = x + 0.32, y = 0, label = lab ), hjust = 0, size = small.size / .pt )
  if ( length( lasers ) ) {
    l <- data.frame( lab = laser.names[ lasers ], col = default.laser.colors[ lasers ] )
    l$x <- end + 0.95 + c( 0, cumsum( 0.075 * nchar( l$lab ) + 0.22 )[ -nrow( l ) ] )
    p <- p + annotate( "text", x = end, y = 0, label = "Detectors by laser:", hjust = 0, size = small.size / .pt ) +
      geom_text( data = l, aes( x = x + 0.15, y = 0, label = lab ), colour = l$col, hjust = 0, size = small.size / .pt, fontface = "bold" )
    end <- max( l$x ) + 1
  }
  p + coord_cartesian( xlim = c( -0.1, max( end, 5.5 ) ), clip = "off" ) + theme_void()
}

# Print-size version of plot.difference.heatmap(): fluorochromes as row groups
# at the left, the annotation as one column at the right of the same plot (so
# that stacked heatmaps align), a vertical color bar, detector labels optional
heat <- function( rows, row.labels, group = NULL, annot, annot.text = NULL, annot.title, annot.limits = c( -1, 1 ),
                  scale.factor = 100, fill.label, show.detectors = TRUE, label.every = 2 ) {
  m <- as.matrix( rows ) * scale.factor
  n.d <- ncol( m ); n.r <- nrow( m )
  if ( is.null( group ) ) group <- rep( "", n.r )
  group <- factor( group, levels = unique( group ) )
  d <- data.frame( x = rep( seq_len( n.d ), each = n.r ), y = n.r + 1 - rep( seq_len( n.r ), n.d ),
                   v = as.vector( m ), g = rep( group, n.d ) )
  annot <- unname( annot ); if ( is.null( annot.text ) ) annot.text <- formatC( annot, digits = 2, format = "f" )
  ramp <- grDevices::colorRamp( c( "#5E3C99", "white", "#E66101" ) )
  at <- pmin( pmax( ( annot - annot.limits[ 1 ] ) / diff( annot.limits ), 0 ), 1 )
  col <- ifelse( is.na( at ), "grey90", grDevices::rgb( ramp( ifelse( is.na( at ), 0.5, at ) ), maxColorValue = 255 ) )
  a <- data.frame( y = n.r + 1 - seq_len( n.r ), lab = unname( annot.text ), col = col, g = group,
                   dark = !is.na( at ) & at < 0.15 )
  shown <- if ( show.detectors ) seq( 1, n.d, by = label.every ) else integer( 0 )
  laser <- c( UV = "UV", V = "Violet", B = "Blue", YG = "YellowGreen", R = "Red" )[ sub( "[0-9].*", "", colnames( m )[ shown ] ) ]
  lim <- max( abs( m ) )
  p <- ggplot( d ) + geom_tile( aes( x, y, fill = v ) ) +
    geom_rect( data = a, aes( ymin = y - 0.5, ymax = y + 0.5 ), xmin = n.d + 1.5, xmax = n.d + 7.5, fill = a$col, colour = "white", linewidth = 0.2 ) +
    geom_text( data = a, aes( y = y, label = lab ), x = n.d + 4.5, colour = ifelse( a$dark, "white", "black" ), size = small.size / .pt ) +
    scale_fill_gradient2( low = "#2166AC", mid = "white", high = "#B2182B", limits = c( -lim, lim ), name = fill.label ) +
    scale_x_continuous( breaks = shown, labels = sub( "-A$", "", colnames( m )[ shown ] ), limits = c( 0.4, n.d + 7.6 ), expand = c( 0, 0 ) ) +
    scale_y_continuous( breaks = a$y, labels = row.labels, expand = c( 0, 0 ) ) +
    labs( x = NULL, y = NULL, title = annot.title ) + theme.ms() +
    theme( panel.grid = element_blank(), panel.border = element_blank(), axis.ticks = element_line( linewidth = 0.2 ),
           axis.ticks.length = unit( 1.5, "pt" ), panel.spacing.y = unit( 2.5, "pt" ),
           axis.text.x = element_text( angle = 90, vjust = 0.5, hjust = 1, colour = unname( default.laser.colors[ laser ] ) ),
           plot.title = element_text( size = small.size, hjust = 1, margin = margin( 0, 0, 2, 0 ) ),
           strip.background = element_blank(), strip.placement = "outside",
           strip.text.y.left = element_text( angle = 0, hjust = 1, size = small.size, face = "bold" ),
           legend.title = element_text( size = small.size ), legend.key.width = unit( 0.22, "cm" ), legend.key.height = unit( 0.36, "cm" ) )
  if ( nlevels( group ) > 1 ) p <- p + facet_grid( g ~ ., scales = "free_y", space = "free_y", switch = "y" )
  p
}

# =============================================================================
# Figure 1
# =============================================================================

instruments <- function() readRDS( file.path( work.dir, "Instruments", "cache", "Instruments_objects.rds" ) )
inst.names <- c( Aurora = "Aurora", S8 = "S8", ID7000 = "ID7000", A5SE = "A5 SE" )
inst.labels <- c( Cells = "Cells", BD = "BD", BDPlus = "BD Plus", SpectraCompDim = "SpectraComp dim", SpectraCompBright = "SpectraComp bright" )

# Spectra of one dye on cells and all beads, at print size
instrument.spectra <- function( h, cy, dye, label.every = 1, diff.label = "Difference", panel.heights = c( 1, 1.6 ) ) {
  m <- h$matrices[[ cy ]]; beads <- setdiff( names( m ), "Cells" )
  cols <- c( "black", unname( h$colors[ beads ] ) )
  ang <- vapply( beads, function( b ) h$angles$Angle[ h$angles$Cytometer == cy & h$angles$Bead == b & h$angles$Fluorophore == dye ], numeric( 1 ) )
  p <- spectral.mismatch.plot( m$Cells[ dye, ], do.call( rbind, lapply( m[ beads ], function( x ) x[ dye, ] ) ),
    ref.label = "Cells", test.label = unname( inst.labels[ beads ] ), fluorophore.colors = cols, title = NULL,
    y.label = "Intensity", diff.label = diff.label, asp = h$asp[[ cy ]], normalization = "max", label.every = label.every, label.angle = 90,
    panel.heights = panel.heights, show.legend = FALSE, line.width = 0.4, point.size = 0.3, bar.line.width = 0.1,
    base.size = base.size, axis.text.size = small.size, save = FALSE )
  key <- trace.key( stats::setNames( cols, c( paste0( dye, ", ", inst.names[[ cy ]], ": cells" ), sprintf( "%s beads (%.1f\u00b0)", inst.labels[ beads ], ang ) ) ) )
  plot_grid( key, p, ncol = 1, rel_heights = c( 0.12, 1 ) )
}

if ( draw( "1" ) ) {
  h <- instruments()
  p.a <- instrument.spectra( h, "Aurora", "BV650" )
  # b: pooled PBMC, BV650 against the dyes with the clearest errors
  u <- h$pool$Aurora
  p.b <- plot_grid( plotlist = unlist( lapply( pair.dyes, function( x ) lapply( c( "Cells", "BD" ), function( k )
    create.biplot( u[[ k ]], x.dim = x, y.dim = "BV650", asp = h$asp$Aurora,
                   x.min = instrument.axis.min( u$Cells[ , x ], u$BD[ , x ] ), y.min = instrument.axis.min( u$Cells[ , "BV650" ], u$BD[ , "BV650" ] ),
                   x.width.basis = h$width.basis[[ "Aurora" ]], y.width.basis = h$width.basis[[ "Aurora" ]], save = FALSE ) +
      labs( title = c( Cells = "Cell controls", BD = "BD bead controls" )[[ k ]] ) +
      theme( aspect.ratio = 1, plot.title = element_text( size = small.size, face = "plain", margin = margin( b = 1 ) ),
             axis.text = element_text( size = small.size, colour = "black" ), axis.title = element_text( size = base.size ),
             plot.margin = margin( 3, 1, 1, 1 ) ) ) ), recursive = FALSE ), nrow = 1 )
  o <- objects( 1 )
  every <- c( Aurora = 4, A8 = 5, ID7000 = 9, Xenith = 3 )
  heights <- list( Aurora = c( 1, 1.05 ), A8 = c( 1, 1.6 ), ID7000 = c( 1, 1.5 ), Xenith = c( 1, 1.15 ) )
  pa <- lapply( cyto.order, function( cy ) {
    d <- o$cyto.data[[ cy ]]
    mismatch( d$spectra$cells, d$spectra$beads, paste0( cy, ": " ), d$asp, d$exclude, every[[ cy ]], colors = o$trace.colors,
              panel.heights = heights[[ cy ]], diff.label = "Diff." )
  } )
  key <- trace.key( stats::setNames( o$trace.colors, c( "Cells", "BD beads" ) ),
                    c( "UV", "Violet", "Blue", "YellowGreen", "Red", "IR" ) )
  p.c <- plot_grid( key, plot_grid( plotlist = pa, ncol = 2 ), ncol = 1, rel_heights = c( 0.055, 1 ) )
  sm <- o$shift.matrix
  colnames( sm )[ colnames( sm ) == "YellowGreen" ] <- "Yellow-\ngreen"
  p.d <- plot.laser.radar( sm, instrument.colors = o$instrument.colors,
                           laser.colors = c( default.laser.colors, "Yellow-\ngreen" = default.laser.colors[[ "YellowGreen" ]] ),
                           r.label = "Centered log2 ratio", base.size = base.size,
                           line.width = 0.6, point.size = 1.1 ) +
    theme( axis.text.y = element_text( size = small.size ), legend.text = element_text( size = small.size ),
           axis.title.y = element_text( size = small.size ),
           legend.key.size = unit( 0.3, "cm" ), plot.margin = margin( 2, 0, 2, 8 ) ) +
    guides( colour = guide_legend( nrow = 2 ) )
  p.e <- print.biplot( o$biplot.args$cells, "Unmixed with the cell spectrum" )
  p.f <- print.biplot( o$biplot.args$beads, "Unmixed with the bead spectrum" )
  bottom <- grid.of( p.d, p.e, p.f, nrow = 1, labels = c( "d", "e", "f" ), rel_widths = c( 0.95, 1, 1 ) )
  save.figure( grid.of( p.a, p.b, p.c, bottom, ncol = 1, labels = c( "a", "b", "c", "" ), rel_heights = c( 2.1, 1.3, 4, 2.2 ) ), "Figure_1", 9.6 )
}

# =============================================================================
# Figure 2, and per-cytometer estimates (supplementary)
# =============================================================================

if ( draw( "2" ) || draw( "S_cytometers" ) ) {
  o <- objects( 2 )
  p.a <- plot.bead.angles( o$angles, o$bead.order, cyto.order, pal$bead, bead.labels, point.size = 0.8,
                           y.label = "Spectral angle, beads vs cells (\u00b0)", base.size = base.size ) + theme.ms() +
    theme( axis.text.x = element_text( angle = 45, hjust = 1 ), panel.grid.major.x = element_blank() )
  b <- o$pooled
  p.b <- forest( data.frame( Label = bead.labels[ b$Bead1 ], Key = b$Bead1, b[ , c( "Estimate", "Lower", "Upper" ) ], P = b$P.holm ),
                 "Ratio of spectral angles vs BD beads, pooled (95% CI)", colors = pal$bead )
  if ( draw( "2" ) ) {
    # a, b: human cells, ten dyes; c, d: mouse cells, 48 dyes
    h <- instruments()
    ha <- h$angles[ h$angles$Bead != "Cells", ]; ha$Cytometer <- unname( inst.names[ ha$Cytometer ] )
    hp <- plot.bead.angles( ha, h$bead.order, unname( inst.names ), h$colors[ h$bead.order ], inst.labels, point.size = 0.8,
                            y.label = "Spectral angle (\u00b0)", base.size = base.size ) + theme.ms() +
      theme( axis.text.x = element_text( angle = 45, hjust = 1 ), panel.grid.major.x = element_blank() )
    ov <- plot_grid( plotlist = unlist( lapply( h$beads, function( x ) lapply( names( x ), function( cy ) {
      args <- x[[ cy ]]; args$legend.labels <- sub( "BD CompBeads", "BD beads", args$legend.labels )
      print.biplot( args, inst.names[[ cy ]] ) } ) ), recursive = FALSE ), nrow = 2 )
    save.figure( grid.of( hp, ov, p.a + labs( y = "Spectral angle (\u00b0)" ), p.b, ncol = 1, labels = c( "a", "b", "c", "d" ), rel_heights = c( 1.95, 3.9, 2.2, 1.3 ) ), "Figure_2", 9.35 )
  }
  b <- o$per.cyto
  fig2.cyto <- forest( data.frame( Facet = b$Cytometer, Label = bead.labels[ b$Bead1 ], Key = b$Bead1,
                                   b[ , c( "Estimate", "Lower", "Upper" ) ], P = b$P.holm ),
                       "Ratio of spectral angles vs BD beads (95% CI)", colors = pal$bead )
}

# =============================================================================
# Figure 3: brightness of the bead control (human cells)
# =============================================================================

if ( draw( "3" ) ) {
  h <- instruments()
  cy3 <- names( h$dim.bright )
  hist <- lapply( cy3, function( cy )
    plot.instrument.histogram( h$histogram[[ cy ]], "PerCP-Cy5.5", names( h$histogram[[ cy ]]$gated ), h$asp[[ cy ]], h$colors, inst.names[[ cy ]], h$width.basis[[ cy ]] ) +
      theme( plot.title = element_text( size = base.size, face = "plain" ), axis.text = element_text( size = small.size, colour = "black" ),
             axis.title = element_text( size = base.size ), plot.margin = margin( 3, 6, 3, 4 ) ) )
  key <- trace.key( stats::setNames( h$colors[ c( "Cells", "SpectraCompDim", "SpectraCompBright" ) ], c( "Cells", "SpectraComp dim beads", "SpectraComp bright beads" ) ) )
  short <- function( args ) { args$legend.labels[] <- sub( "SpectraComp dim", "Dim", sub( "SpectraComp bright", "Bright", args$legend.labels ) ); args }
  ov <- lapply( cy3, function( cy ) print.biplot( short( h$dim.bright[[ cy ]] ), inst.names[[ cy ]] ) )
  p.c <- print.biplot( h$gate.example, "ID7000, SpectraComp dim" )
  tiers <- h$tiers; fits <- h$fits
  tiers$Cytometer <- inst.names[ tiers$Cytometer ]; fits$Cytometer <- inst.names[ fits$Cytometer ]
  p.d <- plot.brightness.regression( tiers, fits, h$colors, base.size, nrow = 2 ) + theme.ms() +
    scale_colour_manual( values = h$colors, labels = inst.labels, name = NULL ) +
    theme( aspect.ratio = 0.62, panel.grid = element_blank(), legend.position = "bottom", legend.box = "horizontal" )
  save.figure( grid.of( key, plot_grid( plotlist = hist, nrow = 1 ), plot_grid( plotlist = ov, nrow = 1 ),
                        plot_grid( p.c, p.d, nrow = 1, rel_widths = c( 1, 1.9 ), labels = c( "c", "d" ), label_size = 10 ),
                        ncol = 1, labels = c( "a", "", "b", "" ), rel_heights = c( 0.2, 1.5, 2.35, 3.2 ) ), "Figure_3", 7.25 )
}

# =============================================================================
# Background and choice of negative for cells and for beads, unmixing of BV510,
# gates and checks
# (supplementary)
# =============================================================================

if ( any( vapply( c( "S_background_cells", "S_background_beads", "S_gates", "S_checks" ), draw, logical( 1 ) ) ) ) {
  o3 <- objects( 3 )
  fluors3 <- unique( o3$stats.c$fluor )
  grp.a <- sub( "  .*", "", rownames( o3$rows.a ) )
}

# Difference of a spectrum extracted with another negative from the one
# extracted with the matching negative (fractions of the peak)
arm.difference <- function( arms, other, own ) arms[[ other ]]$spectrum[ o3$spec.ch ] - arms[[ own ]]$spectrum[ o3$spec.ch ]
arm.angle <- function( arms, other, own )
  spectral.angle.deg( arms[[ own ]]$spectrum[ o3$spec.ch ], arms[[ other ]]$spectrum[ o3$spec.ch ] )

if ( draw( "S_background_cells" ) ) {
  arms <- readRDS( file.path( work.dir, "Figure_3", "cache", "fig3_spectra_rlm.rds" ) )
  af <- unlist( utils::read.csv( file.path( work.dir, "Figure_3", "tables", "Fig3_AF_reference.csv" ),
                                 row.names = 1, check.names = FALSE )[ "AF.median", o3$spec.ch ] )
  cond <- function( x ) sub( "^.*  ", "", sub( " bg$", " gate", x ) )
  id <- rownames( o3$delta.c )
  p.a <- heat( o3$rows.a, row.labels = paste( cond( rownames( o3$rows.a ) ), "cells" ), group = grp.a, annot = o3$cos.a,
               annot.title = "cos(\u0394, AF)", fill.label = "Difference\nfrom CD4\n(% of peak)", show.detectors = FALSE )
  j <- rownames( o3$rows.b ) != "CD4 gate"
  p.b <- heat( o3$rows.b[ j, ], row.labels = paste( "Unstained,", rownames( o3$rows.b )[ j ] ), annot = o3$cos.b[ j ], annot.title = "cos(gate, AF)",
               annot.limits = c( -1, 1 ), scale.factor = 1e-3, fill.label = "Difference\n(\u00d710\u00b3)", show.detectors = FALSE ) +
    scale_fill_gradient2( low = "#2166AC", mid = "white", high = "#B2182B", breaks = c( -7, 0, 7 ),
                          limits = c( -1, 1 ) * max( abs( o3$rows.b ) ) / 1e3, name = "Difference\n(\u00d710\u00b3)" ) +
    theme( legend.key.height = unit( 0.2, "cm" ) )
  p.c <- heat( o3$delta.c, row.labels = sub( "\\+, ", " cells, ", cond( id ) ), group = o3$stats.c$fluor, annot = o3$stats.c$cos.af,
               annot.title = "cos(\u0394, AF)", fill.label = "Wrong minus\nown gate\n(% of peak)", show.detectors = FALSE )
  # d: internal negative and scatter-matched negative, each minus the same gate
  g <- expand.grid( negative = c( internal = "internal|", `scatter-matched` = "knn|" ), marker = c( "CD4", "Gr-1" ), dye = fluors3, stringsAsFactors = FALSE )
  own <- paste( "cells", g$dye, g$marker, "gate", g$marker, sep = "|" )
  other <- paste( "cells", g$dye, g$marker, g$negative, sep = "|" )
  rows.d <- do.call( rbind, Map( function( x, y ) arm.difference( arms, x, y ), other, own ) )
  p.d <- heat( rows.d, row.labels = paste0( g$marker, " cells, ", ifelse( g$negative == "knn|", "scatter-matched", "internal" ) ), group = g$dye,
               annot = apply( rows.d, 1, .cos, af ), annot.title = "cos(\u0394, AF)", fill.label = "Minus\nown gate\n(% of peak)" )
  p.e <- plot.af.collinearity( o3$stats.c, o3$null.d, k = o3$n.af.pcs, var.explained = o3$var.explained, base.size = base.size,
                               title = NULL ) + labs( subtitle = NULL, y = "Fraction of error\nin AF subspace" ) + theme.ms() +
    theme( axis.text.x = element_text( angle = 45, hjust = 1 ), legend.position = "top" )
  p.e <- p.e + scale_x_discrete( labels = function( x ) sub( " bg$", " gate", x ) )
  p.e$layers <- Filter( function( l ) !inherits( l$geom, "GeomText" ), p.e$layers )
  heats <- plot_grid( p.a, p.b, p.c, p.d, ncol = 1, align = "v", axis = "lr", labels = letters[ 1:4 ], label_size = 10, rel_heights = c( 1.55, 0.72, 2.6, 2.3 ) )
  save.figure( grid.of( heats, p.e, ncol = 1, labels = c( "", "e" ), rel_heights = c( 7.17, 2.1 ) ), sup.file[[ "S_background_cells" ]], 9.3 )
}

# BV510 single stains and matched unstained samples unmixed with the spectrum
# from the matching ("correct") or the other ("incorrect") background
overlay <- function( b, set, y, title, names.of ) {
  u <- b$unmixed[[ set ]]
  v <- u$ssi$SSI[ u$ssi$Channel == y ]; names( v ) <- u$ssi$Background[ u$ssi$Channel == y ]
  pop <- list( Unstained = u$unstained$correct, incorrect = u$stained$incorrect, correct = u$stained$correct )
  yy <- unlist( lapply( pop, function( m ) m[ , y ] ) )
  print.biplot( list( populations = pop, x.dim = "BV510", y.dim = y, asp = b$asp,
    population.colors = c( Unstained = "grey55", incorrect = "#E66101", correct = "#2166AC" ),
    legend.labels = c( Unstained = "Unstained", incorrect = sprintf( "%s (SSI %.1f)", names.of[[ "incorrect" ]], v[[ "incorrect" ]] ),
                       correct = sprintf( "%s (SSI %.1f)", names.of[[ "correct" ]], v[[ "correct" ]] ) ),
    spread = list( ss = u$spread[[ y ]], flat.pos = unname( stats::quantile( u$unstained$correct[ , y ], 0.995 ) ),
                   flat.neg = unname( stats::quantile( u$unstained$correct[ , y ], 0.005 ) ) ), spread.color = "black",
    x.min = min( -1000, 2 * stats::quantile( pop$Unstained[ , "BV510" ], 0.01 ) ), y.min = min( -1000, 3 * stats::quantile( yy, 0.005 ) ) ),
    title )
}

if ( draw( "S_background_beads" ) ) {
  b <- readRDS( file.path( work.dir, "Background", "cache", "Background_objects.rds" ) )
  arms <- readRDS( file.path( work.dir, "Figure_3", "cache", "fig3_spectra_rlm.rds" ) )
  # a: backgrounds of the two UltraComp beads; b: difference for each product
  p.a <- mismatch( b$capture.median[ "UltraComp", ], b$negative.median[ "UltraComp", ], "", b$asp, label.every = 2,
                   colors = c( pal$bead[[ "UltraComp" ]], pal$negative ), normalization = "none",
                   diff.label = "Difference", y.label = "Intensity", panel.heights = c( 1.1, 1 ) )
  p.a <- plot_grid( trace.key( c( "UltraComp capture beads, unstained" = pal$bead[[ "UltraComp" ]], "UltraComp negative beads" = pal$negative ) ), p.a,
                    ncol = 1, rel_heights = c( 0.1, 1 ) )
  cs <- vapply( rownames( b$capture.median ), function( p ) .cos( b$capture.median[ p, ], b$negative.median[ p, ] ), numeric( 1 ) )
  p.b <- heat( b$background.difference, row.labels = paste( bead.labels[ rownames( b$background.difference ) ], "beads" ), annot = cs,
               annot.title = "cos(capture, negative)", fill.label = "Capture minus\nnegative (%)", show.detectors = FALSE ) +
    theme( legend.key.height = unit( 0.2, "cm" ) )
  # c: internal minus separate negative; BD beads with four antibodies
  # (Experiment 2), UltraComp and BioLegend beads (replication experiment)
  g <- expand.grid( marker = c( "CD4", "CD19", "CD11b", "Gr-1" ), dye = fluors3, stringsAsFactors = FALSE )
  key <- function( arm ) paste( "beads", g$dye, g$marker, arm, sep = "|" )
  g$label <- paste0( "BD beads, ", g$marker )
  g$angle <- mapply( function( x, y ) arm.angle( arms, x, y ), key( "internal|" ), key( "capture|" ) )
  rows.c <- do.call( rbind, Map( function( x, y ) arm.difference( arms, x, y ), key( "internal|" ), key( "capture|" ) ) )
  n <- b$negative.info$Comparison == "internal minus separate" & b$negative.info$Sample %in% c( "UltraComp", "BioLegend" )
  g <- rbind( g[ , c( "dye", "label", "angle" ) ],
              data.frame( dye = b$negative.info$Dye[ n ], label = paste( b$negative.info$Sample[ n ], "beads" ), angle = b$negative.info$Angle[ n ] ) )
  rows.c <- rbind( rows.c, b$negative.rows[ n, o3$spec.ch ] )
  o <- order( match( g$dye, fluors3 ) ); g <- g[ o, ]; rows.c <- rows.c[ o, ]
  p.c <- heat( rows.c, row.labels = g$label, group = g$dye, annot = g$angle, annot.text = sprintf( "%.1f\u00b0", g$angle ), annot.title = "angle",
               annot.limits = c( -1, 1 ) * max( g$angle ), fill.label = "Internal\nminus\nseparate\n(% of peak)" )
  heats <- plot_grid( p.b, p.c, ncol = 1, align = "v", axis = "lr", labels = c( "b", "c" ), label_size = 10, rel_heights = c( 0.8, 3.1 ) )
  save.figure( grid.of( p.a, heats, ncol = 1, labels = c( "a", "" ), rel_heights = c( 2.5, 3.9 ) ), sup.file[[ "S_background_beads" ]], 6.4 )
}

if ( draw( "S_unmixing" ) ) {
  b <- readRDS( file.path( work.dir, "Background", "cache", "Background_objects.rds" ) )
  own <- c( correct = "CD4 gate", incorrect = "Gr-1 gate" ); bead <- c( correct = "Capture", incorrect = "Internal" )
  sets <- c( Cells = "CD4 cells", BD = "BD beads", UltraComp = "UltraComp beads", BioLegend = "BioLegend beads" )
  p <- unlist( lapply( names( sets ), function( k ) lapply( c( "AF", "SBUV445", "BUV496" ), function( y )
    overlay( b, k, y, sets[[ k ]], if ( k == "Cells" ) own else bead ) ) ), recursive = FALSE )
  save.figure( plot_grid( plotlist = p, ncol = 3, labels = c( "a", "", "", "b", "", "", "c", "", "", "d", "", "" ), label_size = 10 ),
               sup.file[[ "S_unmixing" ]], 9 )
}

if ( draw( "S_gates" ) ) {
  sc <- o3$asp$default.scatter.parameter
  gp <- lapply( names( o3$gates ), function( mk ) {
    u <- as.data.frame( o3$unstained.scatter ); names( u ) <- c( "x", "y" )
    t <- as.data.frame( o3$gate.points[[ mk ]] ); names( t ) <- c( "x", "y" )
    g <- data.frame( x = o3$gates[[ mk ]]$x, y = o3$gates[[ mk ]]$y )
    ggplot( u / 1e6, aes( x, y ) ) + scattermore::geom_scattermore( colour = "grey70", pointsize = 1.2 ) +
      scattermore::geom_scattermore( data = t / 1e6, colour = "#21908C", pointsize = 1.6 ) +
      geom_polygon( data = g / 1e6, fill = NA, colour = "black", linewidth = 0.4 ) +
      coord_cartesian( xlim = c( 0, max( u$x, t$x ) / 1e6 ), ylim = c( 0, stats::quantile( t$y, 0.999 ) * 1.4 / 1e6 ) ) +
      labs( x = "FSC-A (\u00d710\u2076)", y = "SSC-A (\u00d710\u2076)", title = mk ) + theme.ms() + theme( aspect.ratio = 1 )
  } )
  # density gates of the cells shown in the unmixing examples
  density.panel <- function( u, g, title ) {
    u <- as.data.frame( u / 1e6 ); names( u ) <- c( "x", "y" )
    ggplot( u, aes( x, y ) ) + scattermore::geom_scattermore( colour = "grey70", pointsize = 1.2 ) +
      geom_polygon( data = data.frame( x = g$x, y = g$y ) / 1e6, fill = NA, colour = "black", linewidth = 0.4 ) +
      coord_cartesian( xlim = c( 0, stats::quantile( u$x, 0.99 ) ), ylim = c( 0, stats::quantile( u$y, 0.97 ) ) ) +
      labs( x = "FSC-A (\u00d710\u2076)", y = "SSC-A (\u00d710\u2076)", title = title ) + theme.ms() + theme( aspect.ratio = 1 )
  }
  lg <- readRDS( file.path( work.dir, "Gates", "cache", "Lymphocyte_gates.rds" ) )
  cb <- readRDS( file.path( work.dir, "CaptureBody", "cache", "CaptureBody_objects.rds" ) )
  dp <- c( lapply( cyto.order, function( cy ) density.panel( lg[[ cy ]]$events, lg[[ cy ]]$gate, paste0( "Experiment 1, ", cy ) ) ),
           list( density.panel( o3$unstained.scatter, o3$gate.lymphocytes, "Experiment 2, Aurora" ),
                 density.panel( cb$scatter$Direct, cb$gates$Direct, "Uncoated PBMC, Aurora" ),
                 density.panel( cb$scatter$CaptureBody, cb$gates$CaptureBody, "CaptureBody PBMC, Aurora" ) ) )
  # Table S8d,e: density gates of the experiments without a gate per file
  dg <- list( `Aurora, Experiment 2` = list( o3$unstained.scatter, o3$gate.lymphocytes ),
              `Aurora, uncoated PBMC` = list( cb$scatter$Direct, cb$gates$Direct ),
              `Aurora, CaptureBody-coated PBMC` = list( cb$scatter$CaptureBody, cb$gates$CaptureBody ) )
  gate.dir <- file.path( work.dir, "Gates", "tables" )
  utils::write.csv( do.call( rbind, lapply( names( dg ), function( n ) data.frame( Gate = n, FSC.A = dg[[ n ]][[ 2 ]]$x, SSC.A = dg[[ n ]][[ 2 ]]$y ) ) ),
                    file.path( gate.dir, "Lymphocyte_gate_boundaries.csv" ), row.names = FALSE )
  utils::write.csv( do.call( rbind, lapply( names( dg ), function( n ) {
    e <- as.matrix( dg[[ n ]][[ 1 ]] ); g <- dg[[ n ]][[ 2 ]]
    data.frame( Gate = n, Events = nrow( e ), In.gate = sum( utils::getFromNamespace( ".point.in.polygon", "AutoSpectral" )( e[ , 1 ], e[ , 2 ], g$x, g$y ) > 0 ) )
  } ) ), file.path( gate.dir, "Lymphocyte_gate_statistics.csv" ), row.names = FALSE )
  save.figure( plot_grid( plot_grid( plotlist = gp, nrow = 1 ), plot_grid( plotlist = dp, nrow = 2 ),
                          ncol = 1, labels = c( "a", "b" ), label_size = 10, rel_heights = c( 1, 2 ) ), sup.file[[ "S_gates" ]], 6.4 )
}

if ( draw( "S_checks" ) ) {
  ck <- o3$checks
  ck$Set <- paste0( ifelse( ck$check == "FlowJo", "FlowJo vs analysis", "Control-file pipeline\nvs analysis" ),
                    "\n(", ifelse( ck$particle == "Cells", "cells", paste0( "BD beads, ", ck$arm ) ), ")" )
  ck$Set <- factor( ck$Set, levels = unique( ck$Set ) )
  ck.plot <- ggplot( ck, aes( Set, cosine, colour = marker, shape = fluor ) ) +
    geom_point( position = position_dodge( width = 0.7 ), size = 1.8 ) +
    scale_colour_brewer( palette = "Dark2", name = NULL ) + scale_shape( name = NULL ) +
    labs( x = NULL, y = "Cosine similarity" ) + theme.ms()
}

# =============================================================================
# Figure 4, per-cytometer slopes and contrasts (supplementary)
# =============================================================================

if ( any( vapply( c( "4", "5", "S_cytometers", "S_checks" ), draw, logical( 1 ) ) ) ) {
  o4 <- objects( 4 )
  cl <- o4$class.labels
  class.scale <- scale_colour_manual( values = pal$class, labels = cl, breaks = o4$class.order, name = NULL )
  fc <- function( d ) factor( d, levels = cyto.order )
  slopes <- function( cyto ) {
    s <- function( e, pred, lab ) {
      e <- e[ e$Predictor == pred & ( e$Cytometer == "Pooled" ) == !cyto, ]
      data.frame( Facet = e$Cytometer, Label = lab, e[ , c( "Estimate", "Lower", "Upper" ) ], P = e$P.holm )
    }
    r <- rbind( s( o4$est.c, "log2.Vbead", "Variation on beads" ), s( o4$est.c, "log2.Vcell", "Variation on cells" ),
                s( o4$est.d$PR, "log2.Mess.PR", "Spectral complexity" ),
                s( o4$est.f, "log2.Emission", "Emission wavelength" ) )
    r[ order( match( r$Facet, cyto.order ) ), ]
  }
  contrasts <- function( e, group = NULL, cyto = FALSE ) {
    e <- e[ ( e$Cytometer == "Pooled" ) == !cyto, ]
    e <- e[ order( match( e$Cytometer, cyto.order ), match( e$Class, o4$class.order ) ), ]
    d <- data.frame( Facet = e$Cytometer, Label = cl[ e$Class ], Key = e$Class, e[ , c( "Estimate", "Lower", "Upper" ) ], P = e$P.holm )
    if ( !is.null( e$Group ) ) d$Group <- e$Group
    d
  }
}

if ( draw( "4" ) ) {
  fm <- o4$fl.mean
  box <- function( d, y, ylab ) {
    d <- d[ is.finite( d[[ y ]] ) & d[[ y ]] > 0, ]; d$Y <- d[[ y ]]
    d$Class <- factor( d$Class, levels = o4$class.order ); d$Cytometer <- fc( d$Cytometer )
    ggplot( d, aes( Class, Y ) ) +
      geom_boxplot( aes( fill = Class ), outlier.shape = NA, alpha = 0.3, linewidth = 0.3, width = 0.65 ) +
      geom_point( aes( colour = Class ), size = 0.8, position = position_jitter( width = 0.15, height = 0, seed = 1 ) ) +
      facet_grid( . ~ Cytometer ) + scale_y_log10( breaks = c( 0.01, 0.03, 0.1, 0.3, 1, 3, 10, 30 ), labels = as.character ) +
      scale_colour_manual( values = pal$class, guide = "none" ) + scale_fill_manual( values = pal$class, guide = "none" ) +
      scale_x_discrete( labels = cl ) + labs( x = NULL, y = ylab ) + theme.ms() +
      theme( axis.text.x = element_text( angle = 45, hjust = 1 ), panel.grid.major.x = element_blank() )
  }
  scat <- function( x, xlab, br, d = fm, size = 0.9 ) {
    d <- d[ is.finite( d[[ x ]] ) & d[[ x ]] > 0, ]; d$X <- d[[ x ]]; d$Cytometer <- fc( d$Cytometer )
    ggplot( d, aes( X, Angle ) ) + geom_point( aes( colour = Class ), size = size ) +
      geom_smooth( method = "lm", formula = y ~ x, colour = "black", linewidth = 0.4, fill = "grey70", alpha = 0.3 ) +
      facet_grid( . ~ Cytometer ) + scale_x_log10( breaks = br, labels = as.character( br ) ) +
      scale_y_log10( breaks = c( 0.3, 1, 3, 10 ), labels = as.character ) + class.scale +
      labs( x = xlab, y = "Angle (\u00b0)" ) + theme.ms() + theme( legend.position = "none" )
  }
  p.a <- box( fm, "Angle", "Spectral angle (\u00b0)" )
  p.b <- forest( contrasts( o4$est.a )[ , -1 ], "Ratio of spectral angles vs small-molecule dyes, pooled (95% CI)", colors = pal$class ) + theme( plot.margin = margin( 6, 122, 4, 20 ) )
  # one point per fluorochrome and bead product: variation on that bead
  bv <- o4$dm[ is.finite( o4$dm$log2.Vbead ), ]
  bv$Var.bead <- 2^bv$log2.Vbead; bv$Angle <- 2^bv$log2A
  p.c <- scat( "Var.bead", "Spectral variation on beads beyond detector noise (\u00b0)", c( 0.1, 0.3, 1, 3, 10 ), d = bv, size = 0.7 )
  p.d <- scat( "Messiness.PR", "Spectral complexity (participation ratio / detectors)", c( 0.03, 0.05, 0.1, 0.2, 0.3 ) )
  p.e <- scat( "Emission.nm", "Nominal emission peak (nm)", c( 400, 500, 600, 700, 800 ) )
  p.f <- forest( slopes( FALSE )[ , -1 ], "Ratio of spectral angles per doubling, pooled (95% CI)" )
  key <- get_plot_component( p.e + theme( legend.position = "bottom" ) + guides( colour = guide_legend( nrow = 1, override.aes = list( size = 2 ) ) ),
                             "guide-box-bottom", return_all = TRUE )
  save.figure( grid.of( p.a, p.b, p.c, p.d, p.e, key, p.f, ncol = 1, labels = c( letters[ 1:5 ], "", "f" ),
                        rel_heights = c( 2.3, 1.35, 1.5, 1.5, 1.5, 0.2, 1.25 ) ), "Figure_4", 9.6 )
}

if ( draw( "S_cytometers" ) ) {
  p.b <- forest( contrasts( o4$est.a, cyto = TRUE ), "Ratio of spectral angles vs small-molecule dyes (95% CI)", colors = pal$class ) + theme( plot.margin = margin( 14, 122, 4, 6 ) )
  p.c <- forest( slopes( TRUE ), "Ratio of spectral angles per doubling (95% CI)", x.breaks = c( 1/4, 1/2, 1, 2, 4, 8, 16, 32 ) ) + theme( plot.margin = margin( 14, 122, 4, 6 ) )
  save.figure( grid.of( fig2.cyto + theme( plot.margin = margin( 14, 122, 4, 6 ) ), p.b, p.c, ncol = 1, labels = c( "a", "b", "c" ), rel_heights = c( 2.5, 3.6, 3 ) ),
               sup.file[[ "S_cytometers" ]], 9.4 )
  eb <- o4$est.b
  p.b <- forest( contrasts( eb )[ , -1 ], "Ratio of spectral variation vs small-molecule dyes, pooled (95% CI)",
                 group.colors = c( Cells = "grey45", Beads = "black" ) )
  v <- o4$variability[ is.finite( o4$variability$Variability ) & o4$variability$Variability > 0, ]
  v$Cytometer <- droplevels( fc( v$Cytometer ) ); v$Class <- factor( v$Class, levels = o4$class.order )
  v$Particle <- factor( v$Particle, levels = c( "Cells", o4$bead.order ) )
  p.a <- ggplot( v, aes( Class, Variability, fill = Particle ) ) +
    geom_boxplot( outlier.size = 0.3, linewidth = 0.25, alpha = 0.6 ) + facet_grid( . ~ Cytometer ) +
    scale_y_log10( labels = function( x ) format( x, drop0trailing = TRUE, trim = TRUE ) ) +
    scale_fill_manual( values = pal$particle, labels = particle.labels, name = NULL ) + scale_x_discrete( labels = cl ) +
    labs( x = NULL, y = "Variation beyond noise (\u00b0)" ) + theme.ms() +
    theme( axis.text.x = element_text( angle = 45, hjust = 1 ), legend.position = "top" ) + guides( fill = guide_legend( nrow = 1 ) )
  al <- o4$al
  p.c <- NULL
  if ( !is.null( al ) && nrow( al ) ) {
    ll <- rbind( data.frame( al[ , c( "Shapes.from", "Bead" ) ], Set = "Same\nfluorochrome", F = al$Fraction, id = seq_len( nrow( al ) ) ),
                 data.frame( al[ , c( "Shapes.from", "Bead" ) ], Set = "Other\nfluorochromes", F = al$Null.median, id = seq_len( nrow( al ) ) ) )
    ll$Set <- factor( ll$Set, levels = unique( ll$Set ) )
    ll$Shapes.from <- factor( ll$Shapes.from, levels = c( "Cells", "Beads" ), labels = c( "Variation learned on cells", "Variation learned on beads" ) )
    p.c <- ggplot( ll, aes( Set, F ) ) + geom_line( aes( group = id ), colour = "grey80", linewidth = 0.2 ) +
      geom_boxplot( outlier.shape = NA, width = 0.4, fill = NA, linewidth = 0.35 ) +
      geom_point( aes( colour = Bead ), size = 0.7 ) + scale_colour_manual( values = pal$bead, labels = bead.labels, name = NULL ) +
      facet_grid( . ~ Shapes.from ) + theme.ms() + theme( legend.position = "right" ) +
      labs( x = NULL, y = "Fraction of bead\u2013cell\ndifference along variation" )
  }
  save.figure( grid.of( p.a, p.b, p.c, ncol = 1, labels = c( "a", "b", "c" ), rel_heights = c( 2.7, 2, 2.2 ) ),
               sup.file[[ "S_variation" ]], 6.9 )
}

if ( draw( "S_checks" ) ) {
  sc4 <- function( e, lab ) { e <- e[ e$Cytometer == "Pooled", ]; data.frame( Label = lab, e[ , c( "Estimate", "Lower", "Upper" ) ], P = e$P.holm ) }
  p.b <- forest( rbind( sc4( o4$est.d$PR, "Participation ratio" ), sc4( o4$est.d$Linf, "Mean / peak" ) ),
                 "Ratio of spectral angles per doubling of spectral complexity, pooled (95% CI)", x.breaks = c( 1, 1.2, 1.4, 1.6, 1.8 ) )
  save.figure( grid.of( ck.plot, p.b, ncol = 1, labels = c( "a", "b" ), rel_heights = c( 2.6, 1.1 ) ), sup.file[[ "S_checks" ]], 3.8 )
}

# =============================================================================
# Figure 5: consequences and remedies
# =============================================================================

sup.table <- function( n ) utils::read.csv( file.path( work.dir, "Supplementary", "tables", paste0( n, ".csv" ) ), check.names = FALSE )

if ( draw( "5" ) ) {
  p.a <- print.biplot( o4$e.plot.args$high, "BB700", legend.inside = FALSE ) + theme( legend.position = "none" )
  p.b <- print.biplot( o4$e.plot.args$low, "BB515", legend.inside = FALSE ) + theme( legend.position = "none" )
  ssi.key <- function( args ) {
    lab <- unname( args$legend.labels[ -1 ] ); k <- names( args$legend.labels )[ -1 ]
    d <- data.frame( y = -seq_along( k ), lab = lab, k = k )
    ggplot( d, aes( 0, y ) ) + geom_point( aes( colour = k ), size = 1.8 ) +
      geom_text( aes( x = 0.12, label = lab ), hjust = 0, size = small.size / .pt ) +
      annotate( "text", x = -0.05, y = 0, label = paste0( args$x.dim, " (SSI)" ), hjust = 0, size = small.size / .pt, fontface = "bold" ) +
      scale_colour_manual( values = args$population.colors, guide = "none" ) +
      coord_cartesian( xlim = c( -0.1, 2 ), ylim = c( -length( k ) - 0.6, 0.6 ), clip = "off" ) + theme_void()
  }
  top <- grid.of( p.a, p.b, plot_grid( ssi.key( o4$e.plot.args$high ), ssi.key( o4$e.plot.args$low ), ncol = 1 ),
                  nrow = 1, rel_widths = c( 1, 1, 0.62 ), labels = c( "a", "b", "" ) )

  # c: three dyes with a similar emission peak, same bead types and cytometers
  d <- objects( 2 )$angles
  d <- d[ d$Fluorophore %in% swap.dyes, ]
  d$Fluorophore <- factor( d$Fluorophore, levels = swap.dyes ); d$Cytometer <- fc( as.character( d$Cytometer ) )
  d$id <- paste( d$Cytometer, d$Bead )
  utils::write.csv( d[ , c( "Cytometer", "Bead", "Fluorophore", "Angle" ) ], file.path( output.dir, "tables", "Fig5c_similar_emission_angles.csv" ), row.names = FALSE )
  p.c <- ggplot( d, aes( Fluorophore, Angle, colour = Bead ) ) + geom_line( aes( group = id ), linewidth = 0.4 ) +
    geom_point( size = 1.2 ) + facet_grid( . ~ Cytometer ) + scale_y_log10( breaks = c( 0.3, 1, 3, 10, 30 ), labels = as.character ) +
    scale_colour_manual( values = pal$bead, labels = bead.labels, name = NULL ) + labs( x = NULL, y = "Spectral angle (\u00b0)" ) +
    theme.ms() + theme( axis.text.x = element_text( angle = 45, hjust = 1 ), legend.position = "right" )

  # d: monocyte blocking buffer
  m <- sup.table( "Monocyte_block_paired" )
  # labels of the largest changes on UltraComp beads, placed by hand
  hi <- data.frame( Bead = "UltraComp", Dye = c( "PerCPCy5.5", "PerCPe710", "BB660", "APC-e780", "PerCP" ),
                    Label = c( "PerCP-Cy5.5", "PerCP-eFluor 710", "BB660", "APC-eFluor 780", "PerCP" ),
                    lx = c( 15, 9.5, 24, 9.5, 0.55 ), ly = c( 3.4, 0.82, 1.4, 0.48, 5.2 ) )
  hi <- merge( hi, m, by = c( "Bead", "Dye" ) )
  m$Bead <- factor( m$Bead, levels = c( "UltraComp", "SpectraComp" ) ); hi$Bead <- factor( hi$Bead, levels = levels( m$Bead ) )
  lim <- range( c( m$Angle.vs.cells.none, m$Angle.vs.cells.block ) ) * c( 0.85, 1.2 )
  p.d <- ggplot( m, aes( Angle.vs.cells.none, Angle.vs.cells.block, colour = Bead ) ) +
    geom_abline( linetype = "dashed", colour = "grey40", linewidth = 0.3 ) + geom_point( size = 1.1 ) +
    geom_segment( data = hi, aes( xend = lx, yend = ly ), colour = "grey50", linewidth = 0.25 ) +
    geom_label( data = hi, aes( x = lx, y = ly, label = Label ), colour = "black", size = small.size / .pt,
                label.size = 0, label.padding = unit( 0.08, "lines" ) ) +
    facet_grid( . ~ Bead ) + scale_colour_manual( values = pal$bead, guide = "none" ) +
    scale_x_log10( limits = lim, breaks = c( 0.3, 1, 3, 10, 30 ), labels = as.character ) +
    scale_y_log10( limits = lim, breaks = c( 0.3, 1, 3, 10, 30 ), labels = as.character ) +
    labs( x = "Spectral angle vs cells, no blocking buffer (\u00b0)", y = "With monocyte\nblocking buffer (\u00b0)" ) +
    theme.ms() + theme( aspect.ratio = 1 )

  # e, f: CaptureBody-coated cells as controls (human PBMC)
  cb <- readRDS( file.path( work.dir, "CaptureBody", "cache", "CaptureBody_objects.rds" ) )
  control.colors <- c( Direct = "grey30", CaptureBody = "#1B9E77", pal$bead[ c( "BD", "BioLegend" ) ] )
  a <- cb$angles[ cb$angles$Set != "Direct" & is.finite( cb$angles$Angle ), ]
  a$Set <- factor( a$Set, levels = c( "BD", "BioLegend", "CaptureBody" ) )
  mn <- cb$means; mn$Set <- factor( mn$Set, levels = levels( a$Set ) )
  p.e <- ggplot( a, aes( Set, Angle ) ) + geom_line( aes( group = Conjugate ), colour = "grey80", linewidth = 0.3 ) +
    geom_point( aes( colour = Set, shape = Set ), size = 1.2 ) +
    geom_errorbar( data = mn, aes( y = Geometric.mean, ymin = Lower, ymax = Upper ), width = 0.12, linewidth = 0.45, position = position_nudge( x = 0.25 ) ) +
    geom_point( data = mn, aes( y = Geometric.mean ), size = 1.8, position = position_nudge( x = 0.25 ) ) +
    scale_colour_manual( values = control.colors, guide = "none" ) + scale_shape_manual( values = c( 16, 15, 17 ), guide = "none" ) +
    scale_x_discrete( labels = c( BD = "BD\nbeads", BioLegend = "BioLegend\nbeads", CaptureBody = "CaptureBody" ) ) +
    scale_y_log10( breaks = c( 0.1, 0.3, 1, 3, 10 ), labels = as.character ) + labs( x = NULL, y = "Angle vs directly\nstained cells (\u00b0)" ) +
    theme.ms() + theme( panel.grid.major.x = element_blank() )
  control.biplot <- function( fl ) {
    b <- cb$biplots[[ fl ]]; k <- c( "BD", "BioLegend", "CaptureBody", "Direct" )
    tab <- c( Direct = "Direct", CaptureBody = "CaptureBody", BD = "BD", BioLegend = "BioLegend" )
    x <- unlist( lapply( b$stained, function( m ) m[ , fl ] ) ); y <- c( unlist( lapply( b$stained, function( m ) m[ , b$y ] ) ), b$unstained[ , b$y ] )
    ssi <- b$table$SSI[ match( k, b$table$Particle ) ]
    print.biplot( list( populations = c( list( Unstained = b$unstained ), b$stained[ k ] ), x.dim = fl, y.dim = b$y, asp = cb$asp,
      population.colors = c( Unstained = "grey70", control.colors ), spread = b$spread, spread.color = "black", point.alpha = 0.5,
      legend.labels = c( Unstained = "Unstained", stats::setNames( sprintf( "%s (SSI %.1f)", tab[ k ], ssi ), k ) ),
      x.min = min( -1000, 2 * stats::quantile( b$unstained[ , fl ], 0.01 ) ), y.max = 1e8, y.min = min( -1000, 1.3 * stats::quantile( y, 0.002 ) ) ), NULL )
  }
  p.f <- plot_grid( plotlist = lapply( capture.dyes, control.biplot ), nrow = 1 )
  save.figure( grid.of( top, p.c, p.d, plot_grid( p.e, p.f, nrow = 1, rel_widths = c( 1, 1.75 ), labels = c( "e", "f" ), label_size = 10 ),
                        ncol = 1, labels = c( "", "c", "d", "" ), rel_heights = c( 2.4, 1.85, 2.6, 2.45 ) ), "Figure_5", 9.3 )
}

# =============================================================================
# Supplementary experiments
# =============================================================================

if ( draw( "S_titration" ) ) {
  t <- sup.table( "Titration_angles" )
  t <- t[ t$Kept %in% TRUE & is.finite( t$Angle.vs.cells ), ]
  t$Angle.vs.cells[ t$Angle.vs.cells < 1e-4 ] <- NA   # the reference itself
  t$Dye <- factor( t$Dye, levels = c( "PerCP", "PerCP-Cy5.5", "BV421", "BV711" ) )
  t$Cytometer <- factor( t$Cytometer, levels = c( "Aurora", "ID7000", "Xenith", "Mosaic" ) )
  t$Comp <- ifelse( t$Unlabeled, "With unlabeled antibody", "Without unlabeled antibody" )
  t$Particle <- ifelse( t$Particle == "Beads", "BD beads", "Cells" )
  base <- function( y, ylab ) {
    t$Y <- t[[ y ]]
    ggplot( t, aes( Amount, Y, colour = Particle, linetype = Comp, shape = Comp ) ) +
      geom_line( linewidth = 0.4 ) + geom_point( size = 1.2 ) + facet_grid( Dye ~ Cytometer ) +
      scale_x_log10( breaks = c( 0.2, 0.67, 2, 6.7, 20 ), labels = as.character ) +
      scale_colour_manual( values = c( `BD beads` = pal$bead[[ "BD" ]], Cells = "grey45" ), name = NULL ) +
      scale_linetype_manual( values = c( "dashed", "solid" ), name = NULL ) + scale_shape_manual( values = c( 1, 16 ), name = NULL ) +
      labs( x = "Labeled antibody (\u00b5g/ml)", y = ylab ) + theme.ms() + theme( legend.position = "top" )
  }
  p.a <- base( "Angle.vs.cells", "Spectral angle vs cells at 20 \u00b5g/ml (\u00b0)" ) +
    scale_y_log10( breaks = c( 0.1, 0.3, 1, 3, 10, 30 ), labels = as.character )
  p.b <- base( "Signal", "Median signal over background, peak detector" ) +
    scale_y_log10( labels = scales::label_log() ) + theme( legend.position = "none" )
  save.figure( grid.of( p.a, p.b, ncol = 1, labels = c( "a", "b" ), rel_heights = c( 1.06, 1 ) ), sup.file[[ "S_titration" ]], 9.2 )
}

if ( draw( "S_replication" ) ) {
  r <- sup.table( "Replication_angles" )
  p.a <- plot.bead.angles( r, c( "UltraComp", "UltraCompSpectral", "BioLegend" ), "Aurora", pal$bead, bead.labels, point.size = 0.8,
                           y.label = "Spectral angle, beads vs cells (\u00b0)", base.size = base.size ) + theme.ms() +
    theme( axis.text.x = element_text( angle = 45, hjust = 1 ), panel.grid.major.x = element_blank(), strip.text = element_blank() )
  e1 <- objects( 2 )$angles
  e1 <- e1[ e1$Cytometer == "Aurora", ]
  m <- merge( e1[ , c( "Fluorophore", "Bead", "Angle" ) ], r[ , c( "Fluorophore", "Bead", "Angle" ) ], by = c( "Fluorophore", "Bead" ),
              suffixes = c( ".1", ".rep" ) )
  utils::write.csv( m, file.path( output.dir, "tables", "FigS_replication_shared_dyes.csv" ), row.names = FALSE )
  ct <- lapply( split( m, factor( m$Bead ), drop = TRUE ), function( x ) c( n = nrow( x ), rho = stats::cor( x$Angle.1, x$Angle.rep, method = "spearman" ) ) )
  print( ct )
  lim <- range( c( m$Angle.1, m$Angle.rep ) )
  p.b <- ggplot( m, aes( Angle.1, Angle.rep, colour = Bead ) ) + geom_abline( linetype = "dashed", colour = "grey40", linewidth = 0.3 ) +
    geom_point( size = 1.2 ) + scale_x_log10( limits = lim ) + scale_y_log10( limits = lim ) +
    scale_colour_manual( values = pal$bead, labels = bead.labels, name = NULL ) + theme.ms() +
    theme( aspect.ratio = 1, legend.position = "top" ) + labs( x = "Angle, experiment 1 (\u00b0)", y = "Angle, replication (\u00b0)" )
  save.figure( grid.of( p.a, p.b, nrow = 1, labels = c( "a", "b" ) ), sup.file[[ "S_replication" ]], 3.3 )
}

# =============================================================================
# Instrument comparison with human cells, further panels; CaptureBody spectra
# (supplementary)
# =============================================================================

if ( draw( "S_instruments" ) ) {
  h <- instruments()
  p.b <- plot.instrument.ssi( stats::setNames( lapply( names( inst.names ), function( cy ) list( ssi = h$ssi[[ cy ]] ) ), inst.names ), base.size = base.size ) +
    theme( axis.text = element_text( size = 5.5, colour = "black" ), strip.text = element_text( size = small.size ), legend.key.width = unit( 0.25, "cm" ) )
  levels( p.b$data$Control ) <- sub( " (Plus|dim|bright)$", "\n\\1", levels( p.b$data$Control ) )
  p.a <- mapply( function( cy, every, low ) instrument.spectra( h, cy, "BV650", every, "Diff.", c( 1, low ) ),
                 c( "S8", "ID7000", "A5SE" ), c( 2, 4, 1 ), c( 2.5, 2.1, 2.1 ), SIMPLIFY = FALSE )
  save.figure( grid.of( plotlist = c( unname( p.a ), list( p.b ) ), ncol = 1, labels = c( "a", "", "", "b" ),
                        rel_heights = c( 1.9, 1.85, 1.7, 4.1 ) ), sup.file[[ "S_instruments" ]], 9.55 )
}

if ( draw( "S_capturebody" ) ) {
  cb <- readRDS( file.path( work.dir, "CaptureBody", "cache", "CaptureBody_objects.rds" ) )
  set.labels <- c( BD = "BD beads", BioLegend = "BioLegend beads", CaptureBody = "CaptureBody" )
  L2 <- function( x ) x / sqrt( sum( x^2 ) )
  d <- do.call( rbind, lapply( names( set.labels ), function( s ) do.call( rbind, lapply( names( cb$spectra$Direct ), function( cj )
    data.frame( Set = set.labels[[ s ]], Conjugate = cj, x = seq_along( cb$channels ), y = L2( cb$spectra[[ s ]][[ cj ]] ) - L2( cb$spectra$Direct[[ cj ]] ) ) ) ) ) )
  d$Set <- factor( d$Set, levels = set.labels )
  vd <- function( x ) sub( "^Vd2", "V\u03b42", x )
  big <- c( "CD8 PerCP" = "#D95F02", "CD4 NovaFluor Blue 610" = "#7570B3", "CD4 Spark UV 387" = "#E7298A", "CD4 BV711" = "#1B9E77" )
  d$Key <- ifelse( d$Conjugate %in% names( big ), d$Conjugate, "Other" )
  lab <- sub( "-A$", "", cb$channels ); at <- seq( 1, length( lab ), by = 2 )
  p.a <- ggplot( d, aes( x, y, group = Conjugate ) ) + geom_hline( yintercept = 0, linewidth = 0.3 ) +
    geom_line( data = d[ d$Key == "Other", ], colour = "grey70", linewidth = 0.25 ) + geom_line( data = d[ d$Key != "Other", ], aes( colour = Key ), linewidth = 0.5 ) +
    facet_grid( Set ~ . ) + scale_colour_manual( values = big, name = NULL ) + scale_x_continuous( breaks = at, labels = lab[ at ], expand = c( 0.01, 0 ) ) +
    labs( x = NULL, y = "Control minus directly stained cells (unit-norm spectra)" ) + theme.ms() +
    theme( axis.text.x = element_text( angle = 90, vjust = 0.5, hjust = 1 ), legend.position = "top", strip.text = element_text( size = small.size ) )
  a <- cb$angles[ cb$angles$Set != "Direct", ]
  a$Conjugate <- factor( a$Conjugate, levels = rev( a$Conjugate[ a$Set == "BD" ][ order( a$Angle[ a$Set == "BD" ] ) ] ) )
  p.b <- ggplot( a, aes( Angle, stats::reorder( Conjugate, Angle, max ), colour = Set, shape = Set ) ) + geom_point( size = 1.6 ) +
    scale_colour_manual( values = c( pal$bead[ c( "BD", "BioLegend" ) ], CaptureBody = "#1B9E77" ), labels = set.labels, name = NULL ) +
    scale_y_discrete( labels = vd ) + scale_shape_manual( values = c( BD = 16, BioLegend = 15, CaptureBody = 17 ), labels = set.labels, name = NULL ) +
    scale_x_log10( breaks = c( 0.1, 0.3, 1, 3, 10 ), labels = as.character ) + labs( x = "Spectral angle vs directly stained cells (\u00b0)", y = NULL ) +
    theme.ms() + theme( legend.position = "top" )
  # c: SSI of every fluorochrome of the thinned panel into every other
  s <- cb$ssi[ cb$ssi$Channel != "AF", ]
  lv <- setdiff( rownames( cb$panel ), "AF" ); lv <- lv[ order( vapply( lv, function( f ) which.max( cb$panel[ f, ] ), 1L ) ) ]
  s <- do.call( rbind, lapply( names( set.labels ), function( x ) data.frame( Set = c( BD = "BD beads", BioLegend = "BioLegend beads", CaptureBody = "CaptureBody" )[[ x ]], Fluorophore = s$Fluorophore, Channel = s$Channel, SSI = s[[ x ]] ) ) )
  s$Set <- factor( s$Set, levels = c( "BD beads", "BioLegend beads", "CaptureBody" ) )
  s$Channel <- factor( s$Channel, levels = lv ); s$Fluorophore <- factor( s$Fluorophore, levels = rev( lv ) )
  s$SSI[ as.character( s$Channel ) == as.character( s$Fluorophore ) ] <- NA
  p.c <- ggplot( s, aes( Channel, Fluorophore, fill = pmax( pmin( SSI, 10 ), -10 ) ) ) + geom_tile( colour = "white", linewidth = 0.2 ) +
    geom_text( data = s[ which( abs( s$SSI ) >= 5 ), ], aes( label = sprintf( "%.0f", SSI ), colour = abs( SSI ) > 7 ), size = 5 / .pt ) +
    scale_colour_manual( values = c( "black", "white" ), guide = "none" ) +
    scale_fill_gradient2( low = "#2166AC", mid = "grey97", high = "#B2182B", limits = c( -10, 10 ), breaks = c( -10, 0, 10 ),
                          labels = c( "\u2264\u221210", "0", "\u226510" ), na.value = "grey75", name = "SSI" ) +
    facet_grid( . ~ Set ) + labs( x = "Unmixed into", y = "Stained with" ) + theme.ms() +
    theme( aspect.ratio = 1, panel.grid = element_blank(), axis.text.y = element_text( size = 5.5 ), axis.text.x = element_text( size = 5.5, angle = 90, vjust = 0.5, hjust = 1 ),
           legend.key.width = unit( 0.25, "cm" ) )
  save.figure( grid.of( p.a, p.b, p.c, ncol = 1, labels = c( "a", "b", "c" ), rel_heights = c( 3.5, 3.1, 2.7 ) ), sup.file[[ "S_capturebody" ]], 9.3 )
}

# =============================================================================
# All mismatch plots (supporting file)
# =============================================================================

if ( draw( "mismatch" ) ) {
  asps <- lapply( c( Aurora = "aurora", A8 = "a8", ID7000 = "id7000", Xenith = "xenith" ), function( x ) get.autospectral.param( cytometer = x ) )
  grDevices::cairo_pdf( file.path( output.dir, "Figure_mismatch_plots.pdf" ), width = 10, height = 7, onefile = TRUE )
  for ( cy in cyto.order ) {
    ex <- readRDS( file.path( results.dir, tolower( cy ), "bead_cell_comparison_results.rds" ) )$Extraction
    cells <- ex$Cells$spectra
    beads <- intersect( names( bead.labels ), names( ex ) )
    for ( fl in setdiff( rownames( cells ), c( "AF", "Negative" ) ) ) {
      b <- beads[ vapply( beads, function( x ) fl %in% rownames( ex[[ x ]]$spectra ), logical( 1 ) ) & !is.excluded.control( cy, beads, fl ) ]
      if ( !length( b ) ) next
      test <- do.call( rbind, lapply( b, function( x ) ex[[ x ]]$spectra[ fl, colnames( cells ) ] ) )
      rownames( test ) <- bead.labels[ b ]
      print( spectral.mismatch.plot( cells[ fl, , drop = FALSE ], test, ref.label = "Cells", title = paste( cy, fl ),
        fluorophore.colors = stats::setNames( c( pal$particle[[ "Cells" ]], pal$bead[ b ] ), c( "Cells", bead.labels[ b ] ) ),
        asp = asps[[ cy ]], normalization = "L2", show.angle = TRUE, label.every = NULL, label.angle = 90, line.width = 0.5,
        point.size = 0.6, base.size = 10, axis.text.size = 6, save = FALSE ) )
    }
  }
  invisible( grDevices::dev.off() )
}
