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

test_that( "the plausibility ramp grades the edge of the box", {
  clip <- AutoSpectral:::.fix.clip.to.plausible
  reference <- c( 1, 0.5, 0, 0, 0, 0 )
  allow <- AutoSpectral:::.fix.plausible.change( reference, 1, 0.01 )
  row <- reference + c( 0, 0.2, 0.01, 0.015, 0.02, 0.05 )
  for ( reset in c( FALSE, TRUE ) ) {
    ramped <- clip( row, reference, allow, reset = reset, ramp = 2 )
    expect_equal( ramped$row[ 1:3 ], row[ 1:3 ] )
    expect_equal( ramped$row[ 5:6 ], allow[ 5:6 ] )
    expect_true( allow[ 4 ] < ramped$row[ 4 ] && ramped$row[ 4 ] < row[ 4 ] )
    expect_equal( ramped$frac, clip( row, reference, allow, reset = reset )$frac )
  }
} )

test_that( "the plausibility ramp keeps a co-expressed marker out of the rounds with the gates lifted", {
  ex <- correction.coexpressed( 40000L )
  taken <- function( res ) max( abs( t( qr.solve( t( ex$truth ), t( res$spectra - ex$truth ) ) )[ c( 1, 7 ), 4 ] ) )
  off <- function( res ) sum( AutoSpectral:::.sc.row.angle( ex$truth, res$spectra ) )
  free <- correction.rounds( ex, list( plausibility.ramp = 0 ) )
  ramped <- correction.rounds( ex )
  expect_gt( taken( free ), 0.01 )
  expect_lt( taken( ramped ), 0.3 * taken( free ) )
  expect_lt( off( ramped ), 0.5 * off( free ) )
} )

test_that( "the plausibility ramp keeps a real correction and its settings are checked", {
  rec <- correction.rounds( correction.experiment( 20000L ) )$recovery
  dye4 <- rec[ rec$fluorophore == "Dye 4", ]
  expect_lt( dye4$deg.after, 0.2 * dye4$deg.start )
  expect_error( AutoSpectral:::.sc.settings( list( plausibility.ramp = 0.5 ) ), "plausibility ramp" )
  expect_error( AutoSpectral:::.sc.settings( list( plausibility.ramp.parts = "rows" ) ), "ramp's parts" )
  expect_error( AutoSpectral:::.sc.settings( list( glasso.tol = 0 ) ), "glasso.tol" )
} )

test_that( "the check kernel gives the R run", {
  skip_if_not( AutoSpectral:::.sc.kernel( "fix_pair_checks_rcpp" ), "AutoSpectralRcpp without the check kernel" )
  ex <- correction.coexpressed()
  for ( options in list( list(), list( hypernegative.graded = FALSE ), list( hypernegative.dominant = FALSE ),
                         list( proportion.check = FALSE ) ) ) {
    in.r <- correction.run( ex, c( options, list( check.kernel = FALSE ) ) )
    in.kernel <- correction.run( ex, options )
    expect_identical( in.kernel[ c( "spectra", "spillover", "trust" ) ], in.r[ c( "spectra", "spillover", "trust" ) ] )
    expect_identical( in.kernel$coefficient.log, in.r$coefficient.log )
  }
} )

test_that( "the lasso kernel agrees with the R lasso", {
  skip_if_not( AutoSpectral:::.sc.kernel( "fix_glasso_targets_rcpp" ), "AutoSpectralRcpp without the lasso kernel" )
  set.seed( 31 )
  n <- 40000L
  f <- 10L
  u <- ifelse( matrix( stats::runif( n * f ) < 0.2, n ), matrix( stats::rlnorm( n * f, log( 20000 ), 0.8 ), n ), 0 )
  spill <- matrix( 0, f, f )
  spill[ cbind( c( 2, 8, 4 ), c( 5, 3, 9 ) ) ] <- c( 0.04, -0.03, 0.02 )
  u <- u + u %*% spill + matrix( stats::rnorm( n * f, 0, 300 ), n )
  thresholds <- rep( 1200, f )
  tm <- matrix( 1200, n, f )
  order <- stats::runif( n )
  fit <- function( kernel ) AutoSpectral:::.sc.glasso.matrix(
    u, tm, thresholds, rep( 300^2, f ), AutoSpectral:::.sc.settings( list( lasso.kernel = kernel,
                                                                           max.truncated.events = 8000L ) ),
    priority = order, with.share = TRUE )
  in.kernel <- fit( TRUE )
  in.r <- fit( FALSE )
  for ( pair in list( c( 2, 5 ), c( 8, 3 ), c( 4, 9 ) ) ) {
    expect_equal( in.kernel[ pair[ 1 ], pair[ 2 ] ], spill[ pair[ 1 ], pair[ 2 ] ], tolerance = 0.15 )
    expect_equal( attr( in.kernel, "share" )[ pair[ 1 ], pair[ 2 ] ], 1 )
  }
  expect_identical( in.kernel != 0, in.r != 0 )
  expect_equal( in.kernel, in.r, tolerance = 1e-9 )
} )

test_that( "the kernels recover an injected error", {
  skip_if_not( AutoSpectral:::.sc.kernel( "fix_glasso_targets_rcpp" ), "AutoSpectralRcpp without the lasso kernel" )
  rec <- correction.run( correction.experiment( 30000L ) )$recovery
  dye4 <- rec[ rec$fluorophore == "Dye 4", ]
  expect_true( dye4$accepted )
  expect_lt( dye4$deg.after, 0.2 * dye4$deg.start )
  expect_true( all( rec$deg.after[ rec$fluorophore != "Dye 4" ] < 0.5 ) )
} )

test_that( "correct.unmixing.signatures() is deprecated", {
  lifecycle::expect_deprecated( try( correct.unmixing.signatures( spectra = NULL ), silent = TRUE ) )
} )
