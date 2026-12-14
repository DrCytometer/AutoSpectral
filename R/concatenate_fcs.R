# concatenate_fcs.r

#' @title Concatenate Multiple FCS Files
#'
#' @description
#' Takes a string/list of input .fcs file paths, reads in the data, combines it
#' and writes a new .fcs file with all the data together.
#'
#' @param fcs.paths A character vector of full file paths to the input .fcs files.
#' @param output.name A character string for the name of the new .fcs file.
#' Default is `Concatenated.fcs`.
#' @param output.dir A character string specifying the directory to save the new
#' file. Default is `./concatenated_fcs`
#'
#' @return Path to the newly created FCS file.
#'
#' @export

concatenateFCS <- function(
    fcs.paths,
    output.name = "Concatenated.fcs",
    output.dir = "./concatenated_fcs"
) {

  if ( length( fcs.paths ) < 1 ) stop( "No file paths provided." )

  message( "\033[32m", paste( "Concatenating", length( fcs.paths ), "FCS files..." ), "\033[0m" )

  # -- Pass 1: headers only -- event counts and column-consistency check,
  # without reading any binary DATA segment
  headers <- lapply( fcs.paths, function( p ) readFCSheader( p )[[ 1 ]] )

  get.col.names <- function( kw ) {
    n.par <- as.numeric( kw[[ "$PAR" ]] )
    unname( vapply( seq_len( n.par ), function( i ) {
      val <- kw[[ paste0( "$P", i, "N" ) ]]
      if ( is.null( val ) ) paste0( "Channel_", i ) else val
    }, character( 1 ) ) )
  }

  col.names.template <- get.col.names( headers[[ 1 ]] )

  if ( length( fcs.paths ) > 1 ) {
    for ( i in 2:length( fcs.paths ) ) {
      if ( !identical( get.col.names( headers[[ i ]] ), col.names.template ) ) {
        stop( paste( "Column mismatch in file:", fcs.paths[ i ] ) )
      }
    }
  }

  event.counts <- vapply( headers, function( kw ) as.numeric( kw[[ "$TOT" ]] ), numeric( 1 ) )
  total.events <- sum( event.counts )

  # -- Pass 2: pre-allocate the combined matrix once, then fill it file by
  # file -- avoids holding every input file plus a second, rbind-ed copy in
  # memory at the same time
  combined.mat <- matrix( 0, nrow = total.events, ncol = length( col.names.template ) )
  colnames( combined.mat ) <- col.names.template

  row.offset <- 0L
  for ( i in seq_along( fcs.paths ) ) {
    current.data <- readFCS( fcs.paths[ i ], return.keywords = FALSE )
    n.i <- nrow( current.data )
    combined.mat[ ( row.offset + 1L ):( row.offset + n.i ), ] <- current.data
    row.offset <- row.offset + n.i
    rm( current.data )
    if ( i %% 5 == 0 ) gc()
  }

  # Carry over only keywords that stay true for the combined file: the
  # acquisition and sample keywords define.keywords() carries, the parameter
  # keywords, the spillover matrix and AutoSpectral's record of the unmixing,
  # each only when every input file gives it the same value. A parameter's
  # range ($PnR) is the largest over the files. Everything else describes a
  # single input file (its timing, byte offsets, vendor settings) and is
  # dropped. PnDISPLAY and PnTYPE are not FCS 3.1 keywords, so they are
  # written without '$'.
  carry.extra <- c( "$SPILLOVER", "$SPILL", "SPILL", "SPECTRA", "FLUOROCHROMES",
                    "UNMIXINGMETHOD", "AUTOFLUORESCENCE", "WEIGHTS",
                    "AUTOSPECTRALPIPELINE", "UNMIXINGSETTINGS", "AUTOSPECTRAL",
                    "AUTOSPECTRALRCPP" )
  first <- headers[[ 1 ]]
  key.names <- toupper( names( first ) )
  is.param <- grepl( "^\\$?P\\d+[A-Z]+$", key.names )
  is.range <- grepl( "^\\$P\\d+R$", key.names )
  is.standard <- grepl( "^\\$", key.names ) &
    sub( "^\\$", "", key.names ) %in% .fcs.carry.standard
  carried <- is.param | is.standard | key.names %in% c( .fcs.carry.vendor, carry.extra )
  agree <- vapply( names( first ), function( k ) {
    all( vapply( headers, function( kw ) identical( unname( kw[ k ] ), unname( first[ k ] ) ),
                 logical( 1 ) ) )
  }, logical( 1 ) )

  final.keywords <- as.list( first[ carried & ( agree | is.range ) ] )
  for ( k in names( first )[ carried & is.range ] ) {
    ranges <- vapply( headers, function( kw ) as.numeric( kw[ k ] ), numeric( 1 ) )
    final.keywords[[ k ]] <- format( max( ranges, na.rm = TRUE ), scientific = FALSE, trim = TRUE )
  }
  names( final.keywords ) <- sub( "^\\$(P\\d+(DISPLAY|TYPE))$", "\\1", names( final.keywords ),
                                  ignore.case = TRUE )
  final.keywords <- final.keywords[ !duplicated( names( final.keywords ) ) ]

  # The combined file keeps every input event and adds the others' events
  # (FCS 3.1 $ORIGINALITY/Appended/), unless an input was already modified
  data.modified <- any( vapply( headers, function( kw ) {
    identical( unname( kw[ "$ORIGINALITY" ] ), "DataModified" )
  }, logical( 1 ) ) )

  final.keywords[[ "$TOT" ]] <- as.character( nrow( combined.mat ) )
  final.keywords[[ "$FIL" ]] <- output.name
  final.keywords[[ "$ORIGINALITY" ]] <- if ( data.modified ) "DataModified" else "Appended"
  final.keywords[[ "$LAST_MODIFIED" ]] <- .fcs.last.modified()
  final.keywords[[ "$LAST_MODIFIER" ]] <- sprintf( "AutoSpectral_%s",
                                                   utils::packageVersion( "AutoSpectral" ) )

  if ( !dir.exists( output.dir ) ) dir.create( output.dir )

  # Write the file
  writeFCS(
    mat = combined.mat,
    keys = final.keywords,
    file.name = output.name,
    output.dir = output.dir
  )

  return( file.path( output.dir, output.name ) )
}
