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

test_that( "the row shrink trust falls with the rounds' disagreement", {
  trust <- AutoSpectral:::.sc.shrink.trust
  # three rounds: the first row returned the same each time, the second as far apart as its change
  returned <- list( rbind( c( 0.1, 0, 0 ), c( 0.2, 0, 0 ) ), rbind( c( 0.1, 0, 0 ), c( 0, 0, 0 ) ),
                    rbind( c( 0.1, 0, 0 ), c( 0.1, 0, 0 ) ) )
  total <- Reduce( `+`, returned )
  squares <- Reduce( `+`, lapply( returned, function( m ) rowSums( m^2 ) ) )
  expect_equal( trust( total / 3, total, squares, c( 3, 3 ) ), c( 1, 0.01 / ( 0.01 + 0.02 / 6 ) ) )
  expect_equal( trust( total / 3, total, squares, c( 3, 3 ), 5 )[ 2 ], 0.01 / ( 0.01 + 5 * 0.02 / 6 ) )
  one <- returned[[ 1 ]]
  expect_equal( trust( one, one, rowSums( one^2 ), c( 1, 1 ), 5 ), c( 1, 1 ) )
  expect_equal( trust( 0 * one, total, squares, c( 3, 3 ), 5 ), c( 1, 1 ) )
} )

test_that( "the row shrink trust keeps a steady correction and holds back the rest", {
  ex <- correction.experiment( 20000L )
  moved <- function( res ) AutoSpectral:::.sc.row.angle( ex$wrong, res$spectra )[ 5 ]
  run <- function( scale ) correction.rounds( ex, list( row.shrink.trust = scale ) )
  plain <- run( 0 )
  steady <- run( 1 )
  held <- run( 1e9 )
  row <- function( res ) res$signature.log$shrink.trust[ res$signature.log$index == 5 ]
  expect_false( "shrink.trust" %in% names( plain$signature.log ) )
  expect_gt( row( steady ), 0.9 )
  expect_lt( row( held ), 0.1 )
  expect_gt( moved( steady ), 0.9 * moved( plain ) )
  expect_lt( moved( held ), 0.1 * moved( steady ) )
  expect_equal( AutoSpectral:::.sc.settings()$row.shrink.trust, 5 )
  expect_error( AutoSpectral:::.sc.settings( list( row.shrink.trust = -1 ) ), "row shrink trust" )
} )

test_that( "the gate ramp moves a row part of the way past a cut it misses", {
  ex <- correction.experiment( 30000L )
  dye4 <- function( ... ) {
    res <- correction.run( ex, utils::modifyList( list( gate.ramp = 0 ), list( ... ) ) )
    entry <- as.list( res$signature.log[ res$signature.log$fluorophore == "Dye 4", ] )
    c( entry, list( moved = AutoSpectral:::.sc.row.angle( ex$wrong, res$spectra )[ 5 ], spectra = res$spectra ) )
  }
  whole <- dye4()
  expect_true( whole$accepted )
  expect_true( is.na( whole$gate.share ) )
  # no gate is missed with the cuts as they are, so the ramp changes nothing
  expect_identical( dye4( gate.ramp = 2 )$spectra, whole$spectra )
  # a fit at 1.5 times its cut: refused without the ramp, 0.374 of the step with it, refused by a ramp ending short of it
  cut <- whole$resid.rel / 1.5
  expect_equal( dye4( max.resid = cut )$reason, "fit" )
  part <- dye4( max.resid = cut, gate.ramp = 2 )
  expect_true( part$accepted )
  expect_equal( part$gate.share, 0.374, tolerance = 0.005 )
  expect_true( 0 < part$moved && part$moved < whole$moved )
  expect_equal( dye4( max.resid = cut, gate.ramp = 1.4 )$reason, "fit" )
  # leakage that falls, by less than the margin asks for
  expect_equal( dye4( leakage.margin = -0.95 )$reason, "leakage" )
  part <- dye4( leakage.margin = -0.95, gate.ramp = 2 )
  expect_true( part$accepted )
  expect_true( 0 < part$gate.share && part$gate.share < 1 )
  expect_true( 0 < part$moved && part$moved < whole$moved )
  expect_match( part$gate.shares, "^leakage" )
  # a share of the change outside the plausibility box at 1.5 times its cut
  box <- function( ... ) dye4( plausibility.ratio = 0.05, plausibility.floor = 0.001, leakage.margin = 1e9, ... )
  cut <- box( plausibility.reject = 1 )$implausible.frac / 1.5
  expect_equal( box( plausibility.reject = cut )$reason, "implausible" )
  part <- box( plausibility.reject = cut, gate.ramp = 2 )
  expect_true( part$accepted )
  expect_equal( part$gate.share, 0.374, tolerance = 0.005 )
  # settings that lift the gates lift their ramps
  lifted <- AutoSpectral:::.SC.GATES.LIFTED
  expect_identical( do.call( dye4, c( lifted, list( gate.ramp = 2 ) ) )$spectra, do.call( dye4, lifted )$spectra )
  expect_equal( AutoSpectral:::.sc.settings()$gate.ramp, 2 )
  expect_error( AutoSpectral:::.sc.settings( list( gate.ramp = 0.5 ) ), "gate ramp" )
} )

test_that( "a cell file without an AF profile stops the correction", {
  check <- AutoSpectral:::.sc.check.af
  unstained.profile <- AutoSpectral:::.sc.unstained.profile
  model <- list( af.profiles = list( P1 = 1, P2 = 2 ),
                 samples = data.frame( file = c( "a.fcs", "b.fcs", "c.fcs" ), particle = c( "cells", "cells", "beads" ),
                                       af.profile = c( "P1", NA, NA ), stringsAsFactors = FALSE ) )
  expect_true( check( model, c( "a.fcs", "c.fcs" ), c( "P1", NA ) ) )
  expect_error( check( model, c( "a.fcs", "b.fcs", "c.fcs" ), c( "P1", NA, NA ) ), "assigned: b.fcs\\." )
  expect_equal( unstained.profile( model, "a.fcs" ), "P1" )
  expect_true( is.na( unstained.profile( model, "other.fcs" ) ) )
  expect_equal( unstained.profile( list( af.profiles = list( P1 = 1 ) ), "other.fcs" ), "P1" )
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
