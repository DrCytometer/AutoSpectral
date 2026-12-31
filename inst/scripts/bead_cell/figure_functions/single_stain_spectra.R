# single_stain_spectra.R
#
# Reference spectra from pairs of FCS files (one single-stained control, one
# unstained control) without a control file. Used for the supplementary
# experiments (antibody titration on four cytometers, monocyte blocking
# buffer), whose files were acquired as separate series.
#
# Same steps as Figure 3 (fig3_extraction.R):
#   * saturated events and doublets removed (read.events())
#   * landmark scatter gate around the brightest events of the stained file
#     (gate.scatter.match()), or the gate given in `gate` (for example a
#     lymphocyte gate), applied to the stained and unstained events
#   * positive events: brightest asp$positive.n above the
#     asp$positivity.threshold quantile of the gated unstained events
#   * negative events: random gated unstained events
#   * robust regression of every detector on the peak detector, peak = 1

# Spectral area channels of an FCS file for a cytometer's parameter list
spectral.channels.of <- function( file, asp ) {
  ch <- colnames( readFCS( file, start.row = 1, end.row = 1 ) )
  skip <- grepl( paste0( asp$non.spectral.channel, collapse = "|" ), ch )
  ch[ !skip & !ch %in% asp$default.scatter.parameter ]
}

# Detector with the largest rise of the bright events over the unstained ones
find.peak.channel <- function( stained, unstained, spectral.channels, prob = 0.98 ) {
  q <- function( m ) apply( m[ , spectral.channels, drop = FALSE ], 2, stats::quantile, probs = prob )
  names( which.max( q( stained ) - q( unstained ) ) )
}

single.stain.spectrum <- function(
    stained, unstained, peak.channel, spectral.channels, asp,
    n.landmark = 2000, max.fraction = 0.1, percentile = 0.7, min.positive = 100, min.unstained = 50,
    method = "rlm", gate = NULL
) {
  sc <- asp$default.scatter.parameter
  n.top <- min( n.landmark, floor( max.fraction * nrow( stained ) ) )
  top <- stained[ utils::head( order( stained[ , peak.channel ], decreasing = TRUE ), n.top ), sc, drop = FALSE ]
  if ( is.null( gate ) ) gate <- utils::getFromNamespace( "gate.scatter.match", "AutoSpectral" )(
    top, percentile = percentile, bw.factor = 1, grid.n = 100 )
  s <- stained[ in.gate( stained, gate, asp ), , drop = FALSE ]
  u <- unstained[ in.gate( unstained, gate, asp ), , drop = FALSE ]
  if ( nrow( u ) < min.unstained ) stop( "Only ", nrow( u ), " unstained events in the gate" )
  arm <- extract.arm( s, peak.channel, spectral.channels, asp, mode = "random",
                      background = u, method = method )
  if ( arm$n.pos < min.positive ) stop( "Only ", arm$n.pos, " positive events" )
  list( spectrum = arm$spectrum, n.pos = arm$n.pos, n.neg = arm$n.neg, gate = gate,
        signal = stats::median( arm$pos[ , peak.channel ] ) - stats::median( arm$neg[ , peak.channel ] ) )
}

# Spectral angle in degrees between two named spectra
spectral.angle.deg <- function( a, b ) {
  b <- b[ names( a ) ]
  acos( pmin( pmax( sum( a * b ) / sqrt( sum( a^2 ) * sum( b^2 ) ), -1 ), 1 ) ) * 180 / pi
}
