detectors <- c( "UV1-A", "V1-A", "V2-A", "B1-A", "R1-A" )
ref <- stats::setNames( c( 0.1, 1, 0.5, 0.2, 0 ), detectors )
tests <- rbind( One = c( 0.2, 1, 0.4, 0.2, 0.1 ), Two = c( 0, 1, 0.6, 0.3, 0 ) )
colnames( tests ) <- detectors

test_that( "spectral.mismatch.plot takes one or several test spectra", {
  one <- spectral.mismatch.plot( ref, tests[ "One", ], save = FALSE )
  two <- spectral.mismatch.plot( ref, tests, show.angle = TRUE, save = FALSE )
  expect_s3_class( two, "ggplot" )
  expect_null( names( attr( one, "spectral.angle" ) ) )
  expect_named( attr( two, "spectral.angle" ), c( "One", "Two" ) )
  expect_equal( attr( two, "spectral.angle" )[[ "One" ]], attr( one, "spectral.angle" ) )
} )

test_that( "spectral.mismatch.plot checks its labels and detectors", {
  expect_error( spectral.mismatch.plot( ref, tests, test.label = "x", save = FALSE ), "test.label" )
  expect_error( spectral.mismatch.plot( ref, tests[ , 5:1 ], save = FALSE ), "identical column names" )
} )
