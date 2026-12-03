# match_markers.r

#' @title Match Markers
#'
#' @description
#' This function matches control filenames to markers in the marker database,
#' including synonyms, and returns the matched markers. A marker joined to
#' its neighbours by hyphens (e.g., "AU1" in "transfer-AU1-A647") is matched
#' only when no marker matches with hyphens treated as part of the name.
#'
#' @param control.filenames Vector of control filenames.
#' @param marker.database Data frame containing marker information.
#' @param verbose Logical. Whether to print progress messages. Default
#'   \code{TRUE}.
#'
#' @return A named vector of matched markers for each control filename.
#'
#' @export

match.markers <- function( control.filenames, marker.database, verbose = TRUE ) {

  delim.start <- "(?<![A-Za-z0-9-])"
  delim.end   <- "(?![A-Za-z0-9-])"
  hyphen.delim.start <- "(?<![A-Za-z0-9])"
  hyphen.delim.end   <- "(?![A-Za-z0-9])"

  marker.matches <- list()

  # columns in order of importance: "marker", then every synonymN column present,
  # so adding more synonym columns to marker_database.csv works automatically
  syn.cols <- grep( "^synonym[0-9]+$", colnames( marker.database ), value = TRUE )
  syn.cols <- syn.cols[ order( as.integer( sub( "synonym", "", syn.cols ) ) ) ]
  antigen.cols <- c( "marker", syn.cols )

  for ( filename in control.filenames ) {

    all.matches <- list()

    for ( col in antigen.cols ) {
      vals <- marker.database[[ col ]]

      for ( i in seq_along( vals ) ) {
        antigen <- vals[ i ]
        if ( is.na( antigen ) || antigen == "" ) next

        # escape regex
        antigen.escaped <- gsub( "([][{}()^$.|*+?\\\\])", "\\\\\\1", antigen )
        antigen.escaped <- gsub( " ", "\\\\s*", antigen.escaped )

        pattern <- paste0( delim.start, antigen.escaped, delim.end )
        hyphen.pattern <- paste0( hyphen.delim.start, antigen.escaped, hyphen.delim.end )

        strict <- grepl( pattern, filename, ignore.case = TRUE, perl = TRUE )

        if ( strict || grepl( hyphen.pattern, filename, ignore.case = TRUE, perl = TRUE ) ) {
          all.matches[[ length( all.matches ) + 1 ]] <- list(
            antigen = antigen,
            marker  = marker.database$marker[ i ],
            nchar   = nchar( antigen ),
            strict  = strict
          )
        }
      }
    }

    # hyphen-separated matches count only when nothing matches strictly
    strict.matches <- Filter( function( m ) m$strict, all.matches )
    if ( length( strict.matches ) > 0 ) all.matches <- strict.matches

    # decide best match
    if ( length( all.matches ) == 0 ) {

      marker.matches[[filename]] <- ""

      if ( !grepl( "Unstained", filename, ignore.case = TRUE ) &&
           !grepl( "Negative", filename, ignore.case = TRUE )
           & verbose ) {
        message( sprintf( "\033[31mNo matching marker for: %s\033[0m", filename ) )
      }

    } else {
      # choose longest antigen match
      best <- all.matches[[ which.max( sapply( all.matches, `[[`, "nchar" ) ) ]]

      marker.matches[[ filename ]] <- best$marker
      if ( verbose ) {
        message( sprintf(
          "\033[32mMarker match: %s -> %s in %s\033[0m",
          best$antigen, best$marker, filename
        ) )
      }
    }
  }

  return( unlist( marker.matches ) )
}


