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
