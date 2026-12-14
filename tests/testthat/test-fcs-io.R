test_that( "writeFCS and readFCS round-trip float32 values", {
  mat <- matrix( ( 1:600 ) / 4, ncol = 6, dimnames = list( NULL, paste0( "C", 1:6 ) ) )
  path <- write.test.fcs( mat )
  back <- readFCS( path )
  expect_equal( dim( back ), dim( mat ) )
  expect_equal( colnames( back ), colnames( mat ) )
  expect_equal( unname( back ), unname( mat ) )
  expect_equal( as.numeric( readFCSheader( path, keyword = "$TOT" )[[ 1 ]] ), nrow( mat ) )
} )

test_that( "readFCS reads a block of rows and given rows in the order given", {
  mat <- matrix( ( 1:600 ) / 4, ncol = 6, dimnames = list( NULL, paste0( "C", 1:6 ) ) )
  path <- write.test.fcs( mat )
  expect_equal( unname( readFCS( path, start.row = 10, end.row = 20 ) ), unname( mat[ 10:20, ] ) )
  rows <- c( 57L, 3L, 99L, 3L, 41L )
  expect_equal( unname( readFCS( path, rows = rows, block.rows = 7L ) ), unname( mat[ rows, ] ) )
  expect_error( readFCS( path, rows = 1:3, start.row = 1 ), "cannot be combined" )
  expect_error( readFCS( path, rows = c( 0L, 5L ) ), "event indices" )
} )

test_that( "readFCS reads chosen columns", {
  mat <- matrix( ( 1:600 ) / 4, ncol = 6, dimnames = list( NULL, paste0( "C", 1:6 ) ) )
  path <- write.test.fcs( mat )
  expect_equal( unname( readFCS( path, columns = c( "C2", "C5" ) ) ), unname( mat[ , c( 2, 5 ) ] ) )
} )

test_that( "a detector without a voltage keyword reads as NA", {
  header <- c( "$P1N" = "V1-A", "$P1G" = "139", "$P2N" = "V2-A", "$P2V" = "450" )
  expect_equal( AutoSpectral:::.extract.spectral.voltages( header, c( "V1-A", "V2-A", "V3-A" ), "V" ),
                c( "V1-A" = NA, "V2-A" = "450", "V3-A" = NA ) )
} )

test_that( "concatenateFCS keeps only keywords true for every input file", {
  mat <- matrix( ( 1:120 ) / 4, ncol = 2, dimnames = list( NULL, c( "C1", "C2" ) ) )
  dir <- tempfile( "fcs_" )
  dir.create( dir )
  keys.for <- function( btim, range, marker ) {
    list( "$P1N" = "C1", "$P1R" = range, "$P1S" = "CD4", "$P1DISPLAY" = "LOG",
          "$P2N" = "C2", "$P2R" = "262144", "$P2S" = marker,
          "$DATE" = "01-DEC-2026", "$BTIM" = btim, "$CYT" = "Aurora",
          "TUBE NAME" = "Tube 1", "CREATOR" = "SpectroFlo" )
  }
  writeFCS( mat, keys.for( "10:00:00", "262144", "CD8" ), "a.fcs", dir )
  writeFCS( mat, keys.for( "11:00:00", "4194304", "CD3" ), "b.fcs", dir )

  out <- concatenateFCS( file.path( dir, c( "a.fcs", "b.fcs" ) ), output.dir = dir )
  kw <- readFCSheader( out )[[ 1 ]]
  expect_equal( unname( kw[ c( "$TOT", "$DATE", "$CYT", "TUBE NAME", "$P1S", "$P1R", "P1DISPLAY" ) ] ),
                c( "120", "01-DEC-2026", "Aurora", "Tube 1", "CD4", "4194304", "LOG" ) )
  expect_equal( unname( kw[ "$ORIGINALITY" ] ), "Appended" )
  expect_false( any( c( "$BTIM", "$P2S", "CREATOR", "$P1DISPLAY" ) %in% names( kw ) ) )
  expect_match( unname( kw[ "$LAST_MODIFIED" ] ), "^\\d{2}-[A-Z]{3}-\\d{4} \\d{2}:\\d{2}:\\d{2}\\.\\d{2}$" )
  expect_equal( unname( readFCS( out ) ), unname( rbind( mat, mat ) ) )
} )
