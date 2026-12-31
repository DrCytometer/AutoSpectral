# lymphocyte_gate.R
#
# Density-based lymphocyte gate, used for the cell spectra of Experiment 1
# (Experiment_1_spectra.R), the directly stained and coated cells of the
# CaptureBody experiment, and the cells shown in the unmixing examples. The
# landmark gates used for the beads are drawn around the brightest events; for
# cells they are too wide and contain larger cells, dead cells and debris.

#' Density contour around the main scatter population
#'
#' @param events Matrix of clean events (read.events(): no doublets, no
#'   saturated events), normally the unstained cells.
#' @param scatter Names of the two scatter channels.
#' @param level The gate is the contour at this fraction of the maximum density
#'   that encloses the maximum.
#' @param grid.n,bw.fraction Grid size and kernel bandwidth (fraction of the
#'   plotted range) of the two-dimensional density.
#' @param landmark Optional scatter position of the lymphocytes (for example the
#'   median of brightly stained T cells). Use it when dead cells or debris form
#'   a second dense population, as in fixed PBMC. The gate is then drawn around
#'   the peak next to the landmark, at the lowest level, from `level` upwards,
#'   at which it holds no other population. Another population is a separate
#'   contour whose peak is at least 1.5 times as high as the level at which it
#'   separates.
#' @return polygon list( x, y ), as used by apply.gate() and in.gate().
define.lymphocyte.gate <- function( events, scatter, level = 0.1, grid.n = 256, bw.fraction = 1 / 25, landmark = NULL ) {
  upper <- vapply( scatter, function( s ) stats::quantile( events[ , s ], 0.99, names = FALSE ), numeric( 1 ) )
  k <- MASS::kde2d( events[ , scatter[ 1 ] ], events[ , scatter[ 2 ] ], n = grid.n,
                    lims = c( 0, upper[ 1 ], 0, upper[ 2 ] ), h = upper * bw.fraction )
  z <- k$z
  if ( !is.null( landmark ) )
    z[ abs( k$x - landmark[ 1 ] ) > 0.15 * upper[ 1 ], ] <- 0
  if ( !is.null( landmark ) )
    z[ , abs( k$y - landmark[ 2 ] ) > 0.15 * upper[ 2 ] ] <- 0
  peak <- which( z == max( z ), arr.ind = TRUE )[ 1, ]
  top <- max( z )
  inside <- utils::getFromNamespace( ".point.in.polygon", "AutoSpectral" )
  around.peak <- function( p ) inside( k$x[ peak[ 1 ] ], k$y[ peak[ 2 ] ], p$x, p$y ) != 0
  contour.at <- function( l ) grDevices::contourLines( k, levels = l * top )
  main.contour <- function( l ) {
    contours <- contour.at( l )
    hit <- vapply( contours, around.peak, logical( 1 ) )
    if ( !any( hit ) ) stop( "No closed density contour around the main population" )
    contours[[ which( hit )[ 1 ] ]][ c( "x", "y" ) ]
  }
  if ( is.null( landmark ) ) return( main.contour( level ) )

  grid <- expand.grid( x = k$x, y = k$y )
  levels <- seq( level, 0.9, by = 0.025 )
  others <- list()                       # separate populations: level and one point
  for ( l in levels ) for ( p in contour.at( l ) ) if ( !around.peak( p ) ) {
    inner <- inside( grid$x, grid$y, p$x, p$y ) != 0
    if ( any( inner ) && max( k$z[ inner ] ) >= 1.5 * l * top )
      others[[ length( others ) + 1 ]] <- c( l, unlist( grid[ which( inner )[ which.max( k$z[ inner ] ) ], ] ) )
  }
  for ( l in levels ) {
    gate <- main.contour( l )
    if ( !any( vapply( others, function( o ) inside( o[ 2 ], o[ 3 ], gate$x, gate$y ) != 0, logical( 1 ) ) ) ) return( gate )
  }
  stop( "The lymphocytes do not separate from the other populations" )
}
