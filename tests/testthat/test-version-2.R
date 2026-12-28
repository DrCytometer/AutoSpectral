test_that( "the noise pipeline is the default of unmix.fcs() and unmix.folder()", {
  expect_equal( eval( formals( unmix.fcs )$pipeline )[ 1 ], "noise" )
  expect_equal( eval( formals( unmix.folder )$pipeline )[ 1 ], "noise" )
} )

test_that( "fix.my.unmix.test() is not exported and the 2.0 functions are", {
  exports <- getNamespaceExports( "AutoSpectral" )
  expect_false( "fix.my.unmix.test" %in% exports )
  expect_true( all( c( "run.autospectral", "prepare.unmixing", "read.run.status", "unmix.m2pg",
                       "unmix.per.cell.af", "fix.my.unmix", "unmix.corrected", "launch.autospectral.app" )
                    %in% exports ) )
} )

test_that( "small panels warn about the condition number only above 10", {
  expect_equal( AutoSpectral:::.CONDITION.NUMBER.WARNING.MIN, 10 )
} )

test_that( "the app's files are installed and its modules load", {
  app.dir <- system.file( "shiny", package = "AutoSpectral" )
  expect_true( nzchar( app.dir ) && file.exists( file.path( app.dir, "app.R" ) ) )
  skip_if_not_installed( "shiny" )
  env <- new.env( parent = asNamespace( "AutoSpectral" ) )
  for ( f in sort( list.files( file.path( app.dir, "modules" ), pattern = "\\.R$", full.names = TRUE ) ) )
    expect_no_error( sys.source( f, envir = env ) )
  for ( page in c( "control.file.page", "samples.page", "run.page", "review.page" ) )
    expect_true( is.function( env[[ paste0( page, ".server" ) ]] ), info = page )
} )

test_that( "the variant terms are not used by default", {
  expect_false( eval( formals( unmix.fcs )$use.variants ) )
  expect_false( eval( formals( unmix.folder )$use.variants ) )
  expect_false( eval( formals( run.autospectral )$use.variants ) )
} )

test_that( "the Bigfoot has a parameter set, detectors and peak channels", {
  asp <- suppressMessages( get.autospectral.param( "bigfoot", figures = FALSE ) )
  expect_equal( asp$cytometer, "Bigfoot" )
  expect_equal( asp$default.scatter.parameter, c( "FSC07-A", "SSC58-A" ) )
  expect_equal( asp$expr.data.max, 100000 )
  db <- utils::read.csv( system.file( "extdata", "cytometer_database.csv", package = "AutoSpectral" ) )
  det <- db$Bigfoot[ !is.na( db$Bigfoot ) & db$Bigfoot != "" ]
  expect_length( det, 51L )
  expect_false( anyDuplicated( det ) > 0 )
  expect_true( all( db$Bigfoot_laser[ db$Bigfoot %in% det ] %in% c( "UV", "Violet", "Blue", "YellowGreen", "Red", "IR" ) ) )
  fl <- utils::read.csv( system.file( "extdata", "fluorophore_database.csv", package = "AutoSpectral" ) )
  has.xenith <- !is.na( fl$channel.xenith ) & fl$channel.xenith != ""
  expect_true( all( fl$channel.bigfoot[ has.xenith ] %in% det ) )
  expect_true( "Bigfoot" %in% names( AutoSpectral:::.CYTOMETER.CHOICES ) )
} )

test_that( "a cytometer without a reference library gets an empty library", {
  asp <- suppressMessages( get.autospectral.param( "bigfoot", figures = FALSE ) )
  ref <- AutoSpectral:::.reference.library.spectra( asp, c( "FL13-A", "FL14-A" ) )
  expect_equal( nrow( ref ), 0L )
  expect_equal( colnames( ref ), c( "FL13-A", "FL14-A" ) )
} )

test_that( "markers come from the control file and label the axes", {
  f <- tempfile( fileext = ".csv" )
  utils::write.csv( data.frame( filename = c( "a.fcs", "b.fcs", "c.fcs" ), fluorophore = c( "BV421", "PE", "AF" ),
                                marker = c( "CD4", "", "" ) ), f, row.names = FALSE )
  markers <- AutoSpectral:::.control.file.markers( f )
  expect_equal( markers, c( BV421 = "CD4" ) )
  expect_equal( AutoSpectral:::.marker.label( c( "BV421-A", "PE-A", "AF-A" ), markers ),
                c( "CD4 BV421-A", "PE-A", "AF-A" ) )
  expect_equal( AutoSpectral:::.marker.label( "BV421-A", NULL ), "BV421-A" )
} )

test_that( "an unnamed af.assignment gives every cell file that profile", {
  files <- data.frame( path = c( "a cells.fcs", "b beads.fcs" ), folder = "x", stringsAsFactors = FALSE )
  plan <- data.frame( name = c( "P1", "P2" ), path = c( "u1.fcs", "u2.fcs" ), stringsAsFactors = FALSE )
  tab <- AutoSpectral:::.run.sample.table( files, plan, NULL, "P2", correction = "none" )
  expect_equal( tab$af.profile, c( "P2", NA ) )
  tab <- AutoSpectral:::.run.sample.table( files, plan, NULL, c( "a cells.fcs" = "P1" ), correction = "none" )
  expect_equal( tab$af.profile[ 1 ], "P1" )
  # a cell file without AF may be unmixed, not corrected
  none <- c( "a cells.fcs" = NA_character_ )
  expect_true( is.na( AutoSpectral:::.run.sample.table( files, plan, NULL, none )$af.profile[ 1 ] ) )
  expect_error( AutoSpectral:::.run.sample.table( files, plan, NULL, none, "all" ), "No AF profile assigned: a cells.fcs" )
} )
