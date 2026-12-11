test_that( "OLS recovers noise-free abundances", {
  s <- make.spectra()
  ev <- make.events( s )
  expect_equal( unname( unmix.ols( ev$raw, s ) ), unname( ev$abundance ), tolerance = 1e-8 )
} )

test_that( "WLS with equal weights is OLS, and the fast WLS matches WLS", {
  s <- make.spectra()
  ev <- make.events( s )
  w <- rep( 1, ncol( s ) )
  expect_equal( unname( unmix.wls( ev$raw, s, weights = w ) ), unname( unmix.ols( ev$raw, s ) ), tolerance = 1e-8 )
  expect_equal( unname( unmix.wls.fast( ev$raw, s ) ), unname( unmix.wls( ev$raw, s ) ), tolerance = 1e-8 )
} )

test_that( "cosine similarity of spectra is 1 on the diagonal and symmetric", {
  sim <- cosine.similarity( make.spectra() )
  expect_equal( unname( diag( sim ) ), rep( 1, nrow( sim ) ), tolerance = 1e-6 )
  expect_equal( sim, t( sim ) )
} )
