test_that( "a stable subsample changes by one event when the set does", {
  stable <- AutoSpectral:::.sc.stable.subsample
  parts <- AutoSpectral:::.sc.stable.parts
  set.seed( 5 )
  priority <- stats::runif( 1000 )
  members <- seq( 1L, 1000L, by = 2L )
  full <- stable( members, 100, priority, key = 3 )
  expect_length( full, 100 )
  expect_true( all( diff( full ) > 0 ) && all( full %in% members ) )
  less <- stable( members[ members != full[ 41 ] ], 100, priority, key = 3 )
  expect_equal( setdiff( full, less ), full[ 41 ] )
  expect_length( setdiff( less, full ), 1 )
  expect_lt( length( intersect( full, stable( members, 100, priority, key = 4 ) ) ), 60 )
  expect_equal( stable( members, 600, priority ), members )
  p <- parts( priority, 5, key = 2 )
  expect_setequal( unique( p ), 1:5 )
  expect_equal( p[ members ], parts( priority[ members ], 5, key = 2 ) )
} )

test_that( "the eligibility ramp is a half at the cut and flat beyond its ends", {
  ramp <- AutoSpectral:::.sc.cut.ramp
  expect_equal( ramp( 1, 2, 0.5, 2 ), 0 )
  expect_equal( ramp( 4, 2, 0.5, 2 ), 1 )
  expect_equal( ramp( 2, 2, 0.5, 2 ), 0.5 )
  expect_true( 0 < ramp( 1.5, 2, 0.5, 2 ) && ramp( 1.5, 2, 0.5, 2 ) < 0.5 )
  expect_true( 0.5 < ramp( 3, 2, 0.5, 2 ) && ramp( 3, 2, 0.5, 2 ) < 1 )
  expect_equal( ramp( NA_real_, 2, 0.5, 2 ), 0 )
  expect_equal( ramp( -1, 2, 0.5, 2 ), 0 )
  expect_equal( ramp( 1, 0, 0.5, 2 ), 1 )
  expect_equal( ramp( 0, 0, 0.5, 2 ), 0 )
} )

test_that( "the lasso's selection share is full for the true source and keeps the chosen fit", {
  set.seed( 14 )
  n <- 6000
  X <- matrix( stats::rnorm( n * 6, 0, 1000 ), n )
  X[ , 3 ] <- 0.7 * X[ , 2 ] + stats::rnorm( n, 0, 300 )
  y <- 0.08 * X[ , 2 ] + stats::rnorm( n, 0, 50 )
  s <- AutoSpectral:::.sc.settings()
  beta <- AutoSpectral:::.sc.glasso.row( X, y, s )
  shared <- AutoSpectral:::.sc.glasso.row( X, y, s, with.share = TRUE )
  expect_equal( shared$share[ 2 ], 1 )
  expect_true( all( shared$share >= 0 & shared$share <= 1 ) )
  chosen <- beta != 0
  expect_equal( shared$beta[ chosen ], beta[ chosen ] )
  expect_equal( shared$beta != 0, shared$share > 0 )
} )

test_that( "the eligibility ramp's ends are checked", {
  expect_error( AutoSpectral:::.sc.settings( list( eligibility.low = 2, eligibility.high = 1 ) ), "eligibility ramp" )
} )

test_that( "the graded options recover an injected error and repeat exactly", {
  ex <- correction.experiment( 20000L )
  settings <- list( stable.draws = TRUE, glasso.share = TRUE, eligibility.ramp = TRUE, hypernegative.graded = TRUE,
                    keep.history = TRUE )
  res <- correction.run( ex, settings )
  rec <- res$recovery
  dye4 <- rec[ rec$fluorophore == "Dye 4", ]
  expect_true( dye4$accepted )
  expect_lt( dye4$deg.after, 0.2 * dye4$deg.start )
  expect_true( all( rec$deg.after[ rec$fluorophore != "Dye 4" ] < 0.5 ) )
  expect_identical( correction.run( ex, settings )$spectra, res$spectra )
  logged <- do.call( rbind, lapply( res$spillover.history, function( h )
    AutoSpectral:::.sc.log.frame( h$coefficient.log ) ) )
  logged <- logged[ !nzchar( logged$not.eligible ), ]
  expect_gt( nrow( logged ), 0 )
  share <- logged$glasso.share[ is.finite( logged$glasso.share ) ]
  expect_true( all( share >= 0 & share <= 1 ) )
  eligible <- logged$eligibility[ is.finite( logged$eligibility ) ]
  expect_true( all( eligible > 0 & eligible <= 1 ) )
  expect_true( all( logged$trust <= logged$hypernegative.part + 1e-12 ) )
} )

test_that( "correct.unmixing.signatures() is deprecated", {
  lifecycle::expect_deprecated( try( correct.unmixing.signatures( spectra = NULL ), silent = TRUE ) )
} )
