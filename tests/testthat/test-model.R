test_that( "autospectral.model() holds the spectra without an AF row", {
  s <- make.spectra()
  m <- autospectral.model( rbind( s, AF = s[ 1, ] ) )
  expect_s3_class( m, "autospectral.model" )
  expect_equal( rownames( m$spectra ), rownames( s ) )
  expect_equal( m$detectors, colnames( s ) )
} )

test_that( "a part built with other spectra is refused, naming the step", {
  s <- make.spectra()
  m <- autospectral.model( s )
  other <- s
  other[ 1, 5 ] <- other[ 1, 5 ] + 0.01
  part <- structure( list( value = 1 ),
                     built.from = AutoSpectral:::.built.from( other, step = "get.spillover.spread()" ) )
  expect_error( set.model.part( m, "spread", part ), "get.spillover.spread" )
  same <- structure( list( value = 1 ), built.from = AutoSpectral:::.built.from( s, step = "get.spillover.spread()" ) )
  expect_s3_class( set.model.part( m, "spread", same ), "autospectral.model" )
  expect_error( set.model.part( m, "spread", list( value = 1 ) ), "built.from" )
} )

test_that( "check.autospectral.model() lists every part", {
  m <- autospectral.model( make.spectra() )
  out <- suppressMessages( utils::capture.output( chk <- check.autospectral.model( m ) ) )
  expect_true( all( c( "part", "status" ) %in% names( chk ) ) )
  expect_true( all( chk$status %in% c( "ok", "absent", "stale", "unchecked" ) ) )
} )
