# Negative cells around zero and a bright population.
make.unmixed <- function( sd = 300, n = 4000L, seed = 1L ) {
  set.seed( seed )
  cbind( "BV421-A" = c( stats::rnorm( n, 0, sd ), stats::rnorm( n / 2, 30000, 4000 ) ),
         "PE-A" = c( stats::rnorm( n, 0, 4 * sd ), stats::rnorm( n / 2, 90000, 9000 ) ),
         "FSC-A" = stats::runif( 1.5 * n, 1e4, 1e6 ),
         "Time" = seq_len( 1.5 * n ) )
}
quiet.asp <- function( cytometer = "aurora" )
  suppressWarnings( suppressMessages( get.autospectral.param( cytometer, figures = FALSE ) ) )

test_that( "the width follows the spread of the negatives", {
  asp <- quiet.asp()
  d <- make.unmixed()
  p <- estimate.biexp( d, asp = asp )$parameters
  expect_equal( p$channel, c( "BV421-A", "PE-A" ) )
  expect_true( all( p$estimated ) )
  r <- stats::quantile( d[ d[ , 1 ] < 0, 1 ], 0.05, names = FALSE )
  w <- ( p$pos[ 1 ] - log10( p$max.range[ 1 ] / ( 2 * abs( r ) ) ) ) / 2
  expect_equal( p$width.basis[ 1 ], -10 ^ ( 2 * w ) )
  expect_lt( p$width.basis[ 2 ], p$width.basis[ 1 ] )
} )

test_that( "the cytometer sets the defaults, by name or by asp", {
  d <- make.unmixed()
  for ( cytometer in unname( .CYTOMETER.CHOICES ) ) {
    asp <- quiet.asp( cytometer )
    by.name <- suppressMessages( estimate.biexp( d, c( "BV421-A", "PE-A" ), cytometer = cytometer ) )
    expect_equal( by.name$parameters, estimate.biexp( d, c( "BV421-A", "PE-A" ), asp = asp )$parameters )
    expect_equal( by.name$parameters$pos[ 1 ], asp$default.transformation.param$pos )
    expect_equal( by.name$parameters$max.range[ 1 ], asp$default.transformation.param$max.range )
  }
} )

test_that( "the transforms apply to the data and invert", {
  d <- make.unmixed()
  biexp <- estimate.biexp( d, asp = quiet.asp() )
  scaled <- biexp$transform( d )
  expect_equal( scaled[ , c( "FSC-A", "Time" ) ], d[ , c( "FSC-A", "Time" ) ] )
  expect_lt( max( scaled[ , "PE-A" ] ), 256 )
  expect_equal( biexp$inverse( scaled ), d, tolerance = 1e-6 )
  expect_equal( as.matrix( biexp$transform( as.data.frame( d ) ) ), scaled, ignore_attr = TRUE )
} )

test_that( "channels without negatives get the default width, with a message", {
  asp <- quiet.asp()
  d <- make.unmixed()
  d[ , "PE-A" ] <- abs( d[ , "PE-A" ] ) + 10
  d[ 1:20, "PE-A" ] <- -5e4                 # outliers, under 1% of the events
  expect_message( biexp <- estimate.biexp( d, asp = asp ), "PE-A" )
  expect_equal( biexp$parameters$estimated, c( TRUE, FALSE ) )
  expect_equal( biexp$parameters$width.basis[ 2 ], asp$default.transformation.param$width )
  expect_error( estimate.biexp( d, "APC-A", asp = asp ), "APC-A" )
} )

test_that( "several samples give the median reference", {
  asp <- quiet.asp()
  samples <- list( make.unmixed( 300, seed = 1 ), make.unmixed( 600, seed = 2 ), make.unmixed( 9000, seed = 3 ) )
  expect_equal( estimate.biexp( samples, asp = asp )$parameters,
                estimate.biexp( samples[[ 2 ]], asp = asp )$parameters )
} )

test_that( "very wide negatives still give a valid transform", {
  d <- cbind( "PE-A" = stats::rnorm( 1000, 0, 5e7 ) )
  expect_silent( biexp <- estimate.biexp( d, asp = quiet.asp() ) )
  expect_true( all( is.finite( biexp$transform( d ) ) ) )
} )

test_that( "create.biplot() scales itself, and given widths win", {
  asp <- quiet.asp()
  d <- make.unmixed( 50 )
  fixed.limits <- biexp.transform( asp$default.transformation.param$length, asp$expr.data.max,
                                   log10( asp$expr.data.max ) - 1, widthBasis = -1000 )( c( -5000, asp$expr.data.max ) )
  auto <- create.biplot( d, "BV421-A", "PE-A", asp, save = FALSE )
  fixed <- create.biplot( d, "BV421-A", "PE-A", asp, save = FALSE, x.width.basis = -1000, y.width.basis = -1000 )
  expect_equal( fixed$scales$get_scales( "x" )$limits, fixed.limits )
  expect_equal( fixed$scales$get_scales( "y" )$limits, fixed.limits )
  expect_false( isTRUE( all.equal( auto$scales$get_scales( "x" )$limits, fixed.limits ) ) )
} )

test_that( "create.biplot() falls back to the fixed scale", {
  asp <- quiet.asp()
  d <- make.unmixed()
  d[ , "BV421-A" ] <- abs( d[ , "BV421-A" ] )
  expect_message( p <- create.biplot( d, "BV421-A", "PE-A", asp, save = FALSE ), "BV421-A" )
  fixed <- create.biplot( d, "BV421-A", "PE-A", asp, save = FALSE, x.width.basis = -1000, y.width.basis = -1000 )
  expect_equal( p$scales$get_scales( "x" )$limits, fixed$scales$get_scales( "x" )$limits )
  expect_equal( p$data$x.trans, fixed$data$x.trans )

  local_mocked_bindings( .estimate.width.basis = function( ... ) stop( "broken" ) )
  expect_message( p <- create.biplot( d, "BV421-A", "PE-A", asp, save = FALSE ), "PE-A" )
  expect_equal( p$data, fixed$data )
} )
