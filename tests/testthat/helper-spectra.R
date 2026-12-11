# Synthetic spectra for the tests: Gaussian emission peaks spread over the
# detectors, each row scaled to peak 1.
make.spectra <- function( n.fluor = 6L, n.det = 24L, width = 2.5 ) {
  peaks <- seq( 3, n.det - 2, length.out = n.fluor )
  s <- t( vapply( peaks, function( p ) exp( -0.5 * ( ( seq_len( n.det ) - p ) / width )^2 ), numeric( n.det ) ) )
  s <- s / apply( s, 1, max )
  dimnames( s ) <- list( paste0( "F", seq_len( n.fluor ) ), paste0( "D", seq_len( n.det ), "-A" ) )
  s
}

# Events x detectors made from known abundances (no noise).
make.events <- function( spectra, n = 500L, seed = 1L ) {
  set.seed( seed )
  a <- matrix( stats::rexp( n * nrow( spectra ), 1 / 2000 ), n, nrow( spectra ),
               dimnames = list( NULL, rownames( spectra ) ) )
  list( abundance = a, raw = a %*% spectra )
}

# An FCS file of `mat` written with writeFCS() into a temporary folder.
write.test.fcs <- function( mat, name = "test.fcs" ) {
  dir <- tempfile( "fcs_" )
  dir.create( dir )
  keys <- list()
  for ( i in seq_len( ncol( mat ) ) ) {
    keys[[ paste0( "$P", i, "N" ) ]] <- colnames( mat )[ i ]
    keys[[ paste0( "$P", i, "R" ) ]] <- "262144"
  }
  writeFCS( mat, keys, name, dir )
  file.path( dir, name )
}
