# Synthetic Spectral Correction experiment: Gaussian-peak spectra over 40
# detectors (every third with a tandem shoulder), two autofluorescent cell
# types whose spectra after their population mean are the AF library,
# photon and read noise, and a known error injected into the spectra given
# to the method (`target` gains `amount` times `source`).

correction.panel <- function( n.fluor = 8L, n.det = 40L ) {
  x <- seq_len( n.det ) - 1
  rows <- t( vapply( seq_len( n.fluor ) - 1L, function( i ) {
    centre <- 3 + i * ( n.det - 6 ) / max( n.fluor - 1, 1 )
    row <- exp( -0.5 * ( ( x - centre ) / 1.5 )^2 )
    if ( i %% 3L == 2L ) row <- row + 0.35 * exp( -0.5 * ( ( x - centre + 9 ) / 2.5 )^2 )
    row / max( row )
  }, numeric( n.det ) ) )
  dimnames( rows ) <- list( paste( "Dye", seq_len( n.fluor ) - 1L ), paste0( "D", x ) )
  rows
}

correction.af.shapes <- function( n.det = 40L ) {
  x <- seq_len( n.det ) - 1
  a1 <- exp( -0.5 * ( ( x - 6 ) / 5 )^2 ) + 0.5 * exp( -0.5 * ( ( x - 18 ) / 6 )^2 )
  a2 <- exp( -0.5 * ( ( x - 14 ) / 6 )^2 ) + 0.3 * exp( -0.5 * ( ( x - 30 ) / 5 )^2 )
  rbind( a1 / max( a1 ), a2 / max( a2 ) )
}

correction.af.cells <- function( n ) {
  shapes <- correction.af.shapes()
  kind <- stats::runif( n ) < 0.7
  level <- ifelse( kind, stats::rlnorm( n, log( 2500 ), 0.4 ), stats::rlnorm( n, log( 12000 ), 0.4 ) )
  raw <- level * shapes[ ifelse( kind, 1L, 2L ), ]
  raw + matrix( stats::rnorm( length( raw ) ), n ) * sqrt( pmax( raw, 0 ) ) +
    matrix( stats::rnorm( length( raw ), 0, 50 ), n )
}

correction.af.library <- function() {
  shapes <- correction.af.shapes()
  mean.af <- 0.7 * 2500 * shapes[ 1, ] + 0.3 * 12000 * shapes[ 2, ]
  rbind( mean.af / max( mean.af ), shapes )
}

correction.experiment <- function( n = 20000L, target = "Dye 4", source = "Dye 3", amount = 0.10, seed = 3L ) {
  set.seed( seed )
  truth <- correction.panel()
  wrong <- truth
  row <- wrong[ target, ] + amount * truth[ source, ]
  wrong[ target, ] <- row / max( row )
  unstained <- correction.af.cells( n )
  n.fluor <- nrow( truth )
  on <- matrix( stats::runif( n * n.fluor ) < 0.25, n )
  abundance <- ifelse( on, matrix( stats::rlnorm( n * n.fluor, log( 20000 ), 0.8 ), n ), 0 )
  signal <- abundance %*% truth
  stained <- correction.af.cells( n ) + signal + matrix( stats::rnorm( length( signal ) ), n ) * sqrt( signal )
  list( truth = truth, wrong = wrong, unstained = unstained, stained = stained )
}

# Per-cell AF: each event's best library row by residual, its amount
# clamped at zero.
correction.project <- function( raw, spectra, lib ) {
  U <- solve( tcrossprod( spectra ), spectra )
  best <- NULL
  for ( j in seq_len( nrow( lib ) ) ) {
    a <- lib[ j, ]
    r <- a - as.numeric( t( spectra ) %*% ( U %*% a ) )
    k <- pmax( as.numeric( raw %*% r ) / sum( r * r ), 0 )
    resid <- raw - outer( k, a )
    e <- rowSums( ( resid - ( resid %*% t( U ) ) %*% spectra )^2 )
    if ( is.null( best ) ) {
      best <- e
      idx <- rep( 1L, nrow( raw ) )
      scale <- k
    } else {
      better <- e < best
      best[ better ] <- e[ better ]
      idx[ better ] <- j
      scale[ better ] <- k[ better ]
    }
  }
  resid <- raw - scale * lib[ idx, , drop = FALSE ]
  list( abundance = resid %*% t( U ), residual = resid, af.idx = idx, af.scale = scale )
}

correction.run <- function( ex, settings = list() ) {
  ns <- asNamespace( "AutoSpectral" )
  lib <- correction.af.library()
  ns$.sc.fix( ex$wrong, correction.project( ex$unstained, ex$wrong, lib ),
              correction.project( ex$stained, ex$wrong, lib ), ns$.sc.background( list( lib ), ncol( ex$wrong ) ),
              ns$.sc.settings( settings ), true.spectra = ex$truth )
}

# Correct spectra, but the cells positive for each `partners` dye also carry
# `target` at `k` times their partner's abundance (a dim marker on the same
# cells).
correction.coexpressed <- function( n = 20000L, partners = c( "Dye 0", "Dye 6" ), target = "Dye 3", k = 0.04,
                                    seed = 3L ) {
  set.seed( seed )
  truth <- correction.panel()
  unstained <- correction.af.cells( n )
  n.fluor <- nrow( truth )
  on <- matrix( stats::runif( n * n.fluor ) < 0.25, n )
  abundance <- ifelse( on, matrix( stats::rlnorm( n * n.fluor, log( 20000 ), 0.8 ), n ), 0 )
  colnames( abundance ) <- rownames( truth )
  extra <- rowSums( vapply( partners, function( p ) k * abundance[ , p ] * stats::rlnorm( n, 0, 0.2 ), numeric( n ) ) )
  abundance[ , target ] <- ifelse( abundance[ , target ] > 0, abundance[ , target ], extra )
  signal <- abundance %*% truth
  stained <- correction.af.cells( n ) + signal + matrix( stats::rnorm( length( signal ) ), n ) * sqrt( signal )
  list( truth = truth, wrong = truth, unstained = unstained, stained = stained )
}

# Four rounds of smooth updates from ex$wrong, the last two with the gates
# lifted.
correction.rounds <- function( ex, settings = list() ) {
  ns <- asNamespace( "AutoSpectral" )
  lib <- correction.af.library()
  project <- function( spectra, keep )
    list( unstained = correction.project( ex$unstained, spectra, lib ),
          stained = correction.project( ex$stained[ keep, , drop = FALSE ], spectra, lib ),
          background = ns$.sc.background( list( lib ), ncol( spectra ) ) )
  ns$.sc.smooth( ex$wrong, project, nrow( ex$stained ),
                 ns$.sc.settings( c( list( smooth.rounds = 4L, relax.from = 3L ), settings ) ), true.spectra = ex$truth )
}
