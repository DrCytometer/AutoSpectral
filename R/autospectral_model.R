# autospectral_model.R

# Parts of an autospectral.model, in the order the preparation builds them,
# with the step that builds each one.
.MODEL.PARTS <- c(
  af.profiles    = "get.af.spectra()",
  spread         = "get.spillover.spread()",
  noise.model    = "estimate.noise.model()",
  af.priors      = "set.model.af.priors()",
  af.bend        = "set.model.af.bend()",
  variant.terms  = "set.model.variant.terms()",
  settled.spread = "set.model.settled.spread()",
  corrections    = "the spectral correction step"
)

#' @title Create an AutoSpectral Model
#'
#' @description
#' Creates the object that carries everything the noise-model unmixing needs:
#' the fluorophore spectra, the AF profiles, the spillover spread, the noise
#' model, and the per-sample choices (which AF profile each file uses,
#' whether it holds cells or beads, and its correction group). Later parts
#' (AF shape bend, spectral variant terms, settled spread, corrections) are
#' added to the same object.
#'
#' In plain terms: the unmixing needs several pieces measured from the
#' controls, and each piece is only right for the spectra it was measured
#' with. The model records, for every piece, a fingerprint of the spectra,
#' control file and settings it was built from, so a piece built with other
#' spectra is refused with the name of the step to run again, rather than
#' used without a word.
#'
#' Save the model with `saveRDS()` and read it back with `readRDS()`.
#'
#' @param spectra Numeric matrix, the fluorophore spectra (fluorophores x
#'   detectors). An `AF` row is dropped.
#' @param asp Optional AutoSpectral parameter list; its `cytometer` is
#'   recorded.
#' @param af.profiles Optional named list of AF spectra matrices (from
#'   `get.af.spectra()`), one per unstained sample, or a single matrix.
#' @param spread Optional result of `get.spillover.spread()`.
#' @param noise.model Optional result of `estimate.noise.model()`.
#' @param samples Optional per-sample table (`define.sample.table()`).
#' @param markers Optional named character vector, the marker of each
#'   fluorophore (names), written to the unmixed files' `$PnS` keywords.
#'   `run.autospectral()` and `prepare.unmixing()` set it from the control
#'   file's `marker` column.
#'
#' @return A list of class `autospectral.model`: `spectra`, `detectors`,
#'   `cytometer`, `fingerprint` (of the spectra), `markers`, `created`,
#'   `version` and
#'   one element per part (`af.profiles`, `spread`, `noise.model`,
#'   `af.priors` (per-file AF priors, see `set.model.af.priors()`), `af.bend`,
#'   `variant.terms`, `settled.spread`, `corrections`; `NULL` until set) and
#'   `samples`.
#'
#' @seealso [set.model.part()], [check.autospectral.model()],
#'   [define.sample.table()], [set.model.samples()]
#'
#' @export

autospectral.model <- function( spectra, asp = NULL, af.profiles = NULL,
                                spread = NULL, noise.model = NULL,
                                samples = NULL, markers = NULL ) {

  spectra <- as.matrix( spectra )
  storage.mode( spectra ) <- "double"
  if ( is.null( rownames( spectra ) ) || is.null( colnames( spectra ) ) )
    stop( "`spectra` needs fluorophore rownames and detector colnames.", call. = FALSE )
  spectra <- spectra[ rownames( spectra ) != "AF", , drop = FALSE ]

  model <- c(
    list(
      version     = as.character( utils::packageVersion( "AutoSpectral" ) ),
      created     = Sys.time(),
      cytometer   = if ( is.null( asp$cytometer ) ) NA_character_ else asp$cytometer,
      spectra     = spectra,
      detectors   = colnames( spectra ),
      fingerprint = list( spectra = .spectra.fingerprint( spectra ) ),
      markers     = markers
    ),
    stats::setNames( vector( "list", length( .MODEL.PARTS ) ), names( .MODEL.PARTS ) ),
    list( samples = NULL )
  )
  class( model ) <- "autospectral.model"

  if ( !is.null( af.profiles ) ) {
    if ( is.matrix( af.profiles ) ) af.profiles <- list( af.profiles = af.profiles )
    if ( is.null( names( af.profiles ) ) || any( names( af.profiles ) == "" ) )
      stop( "`af.profiles` must be a named list of AF spectra matrices.", call. = FALSE )
    for ( nm in names( af.profiles ) )
      model <- set.model.part( model, "af.profiles", af.profiles[[ nm ]], name = nm )
  }
  if ( !is.null( spread ) ) model <- set.model.part( model, "spread", spread )
  if ( !is.null( noise.model ) ) model <- set.model.part( model, "noise.model", noise.model )
  if ( !is.null( samples ) ) model <- set.model.samples( model, samples )

  model
}


#' @title Add a Part to an AutoSpectral Model
#'
#' @description
#' Adds one part to an `autospectral.model`, after checking that it was built
#' with the model's spectra and detectors. A part built with other spectra is
#' refused, naming the step to run again.
#'
#' AF profiles are added one at a time under a name (usually the unstained
#' sample they came from); they must have the model's detectors. Every other
#' part must carry the `built.from` record its step attaches.
#'
#' @param model An `autospectral.model`.
#' @param part Character, one of `"af.profiles"`, `"spread"`,
#'   `"noise.model"`, `"af.priors"`, `"af.bend"`, `"variant.terms"`,
#'   `"settled.spread"`, `"corrections"`.
#' @param value The part. `NULL` removes it (or, for `"af.profiles"` and
#'   `"af.priors"` with a `name`, that entry).
#' @param name Character, the AF profile's name, or for `"af.priors"` the
#'   file name the prior is used for. Required for those two parts.
#'
#' @return The model with the part set.
#'
#' @export

set.model.part <- function( model, part, value, name = NULL ) {

  .check.model.class( model )
  part <- match.arg( part, names( .MODEL.PARTS ) )

  if ( part == "af.profiles" ) {
    if ( is.null( name ) || !nzchar( name ) )
      stop( "An AF profile needs a `name`.", call. = FALSE )
    if ( is.null( model$af.profiles ) ) model$af.profiles <- list()
    if ( is.null( value ) ) {
      model$af.profiles[[ name ]] <- NULL
      return( model )
    }
    value <- as.matrix( value )
    if ( !identical( colnames( value ), model$detectors ) ) {
      if ( setequal( colnames( value ), model$detectors ) ) {
        kept <- attributes( value )[ c( "af.envelope", "built.from" ) ]
        value <- value[ , model$detectors, drop = FALSE ]
        for ( a in names( kept ) ) attr( value, a ) <- kept[[ a ]]
      } else {
        stop( "AF profile `", name, "` does not have the model's detectors; run ",
              .MODEL.PARTS[[ "af.profiles" ]], " again with these spectra.", call. = FALSE )
      }
    }
    env <- attr( value, "af.envelope" )
    if ( is.null( env ) ) {
      warning( "AF profile `", name, "` has no negative envelope, so the noise pipeline chooses its ",
               "AF spectra by the joint L2 score. Extract it again with get.af.spectra() to store one.",
               call. = FALSE )
    } else if ( !identical( env$fingerprint, model$fingerprint$spectra ) ) {
      message( "\033[32m", "AF profile `", name, "`: negative envelope measured again from its stored unstained ",
               "events with the model's spectra.", "\033[0m" )
      value <- .refresh.af.envelope( value, model$spectra )
    }
    model$af.profiles[[ name ]] <- value
    return( model )
  }

  if ( part == "af.priors" ) {
    if ( is.null( name ) || !nzchar( name ) )
      stop( "An AF prior needs a `name`, the file it is used for.", call. = FALSE )
    if ( is.null( model$af.priors ) ) model$af.priors <- list()
    if ( is.null( value ) ) {
      model$af.priors[[ basename( name ) ]] <- NULL
      return( model )
    }
    if ( !inherits( value, "autospectral.af.prior" ) )
      stop( "An AF prior must come from fit.af.prior().", call. = FALSE )
    if ( !identical( attr( value, "built.from" )$spectra, model$fingerprint$spectra ) )
      stop( "The AF prior of ", basename( name ), " was fitted with other spectra than the model's. ",
            "Run set.model.af.priors() again.", call. = FALSE )
    model$af.priors[[ basename( name ) ]] <- value
    return( model )
  }

  if ( is.null( value ) ) {
    model[ part ] <- list( NULL )
    return( model )
  }

  stamp <- attr( value, "built.from" )
  if ( is.null( stamp ) )
    stop( "The ", part, " has no `built.from` record, so it cannot be checked against ",
          "the model's spectra. Run ", .MODEL.PARTS[[ part ]], " again.", call. = FALSE )
  if ( !identical( stamp$spectra, model$fingerprint$spectra ) )
    stop( "The ", part, " was built with other spectra than the model's. Run ",
          if ( is.null( stamp$step ) ) .MODEL.PARTS[[ part ]] else stamp$step, " again with the model's spectra.",
          call. = FALSE )

  model[ part ] <- list( value )
  model
}


#' @title Check an AutoSpectral Model
#'
#' @description
#' Checks that every part of an `autospectral.model` still belongs with its
#' spectra: the stored spectra are fingerprinted again, and each part's
#' `built.from` record is compared with them. Optionally checks the model
#' against a spectra matrix, for example the one about to be used for
#' unmixing.
#'
#' @param model An `autospectral.model`.
#' @param spectra Optional spectra matrix the model must match.
#' @param parts Character, the parts that must be present. Default `NULL`
#'   (none required).
#' @param stop.on.problem Logical, stop with the steps to run again when a
#'   part is missing or does not match. Default `TRUE`.
#'
#' @return Invisibly, a data frame with one row per part: `part`, `status`
#'   (`"ok"`, `"absent"`, `"stale"`, `"unchecked"`), `step` (the step that
#'   builds it) and `built` (when it was built, if recorded).
#'
#' @export

check.autospectral.model <- function( model, spectra = NULL, parts = NULL,
                                      stop.on.problem = TRUE ) {

  .check.model.class( model )
  problems <- character( 0 )

  current <- .spectra.fingerprint( model$spectra )
  if ( !identical( current, model$fingerprint$spectra ) )
    problems <- c( problems, paste0(
      "The model's spectra were changed after it was created; create the model again ",
      "with autospectral.model() and add its parts again." ) )

  if ( !is.null( spectra ) ) {
    spectra <- as.matrix( spectra )
    spectra <- spectra[ rownames( spectra ) != "AF", , drop = FALSE ]
    if ( !identical( .spectra.fingerprint( spectra ), current ) )
      problems <- c( problems, paste0(
        "The model was prepared with other spectra than the ones given. Prepare the ",
        "model again with these spectra." ) )
  }

  report <- lapply( names( .MODEL.PARTS ), function( p ) {
    value <- model[[ p ]]
    if ( is.null( value ) || ( p %in% c( "af.profiles", "af.priors" ) && length( value ) == 0L ) )
      return( data.frame( part = p, status = "absent", step = .MODEL.PARTS[[ p ]],
                          built = NA_character_, stringsAsFactors = FALSE ) )
    if ( p == "af.profiles" ) {
      ok <- vapply( value, function( v ) identical( colnames( v ), model$detectors ), logical( 1 ) )
      return( data.frame( part = p, status = if ( all( ok ) ) "ok" else "stale",
                          step = .MODEL.PARTS[[ p ]], built = NA_character_,
                          stringsAsFactors = FALSE ) )
    }
    if ( p == "af.priors" ) {
      ok <- vapply( value, function( v ) identical( attr( v, "built.from" )$spectra, current ), logical( 1 ) )
      return( data.frame( part = p, status = if ( all( ok ) ) "ok" else "stale",
                          step = .MODEL.PARTS[[ p ]], built = NA_character_,
                          stringsAsFactors = FALSE ) )
    }
    stamp <- attr( value, "built.from" )
    status <- if ( is.null( stamp ) ) "unchecked" else
      if ( identical( stamp$spectra, current ) ) "ok" else "stale"
    data.frame( part = p, status = status, step = .MODEL.PARTS[[ p ]],
                built = if ( is.null( stamp$created ) ) NA_character_ else
                  format( stamp$created, "%Y-%m-%d %H:%M" ),
                stringsAsFactors = FALSE )
  } )
  report <- do.call( rbind, report )

  stale <- report$part[ report$status %in% c( "stale", "unchecked" ) ]
  if ( length( stale ) )
    problems <- c( problems, paste0(
      "Not built with the model's spectra: ", paste( stale, collapse = ", " ), ". Run again: ",
      paste( unique( report$step[ report$part %in% stale ] ), collapse = ", " ), "." ) )
  missing <- intersect( parts, report$part[ report$status == "absent" ] )
  if ( length( missing ) )
    problems <- c( problems, paste0(
      "Missing: ", paste( missing, collapse = ", " ), ". Run: ",
      paste( unique( report$step[ report$part %in% missing ] ), collapse = ", " ), "." ) )

  if ( !is.null( model$samples ) && !is.null( model$af.profiles ) ) {
    unknown <- setdiff( .af.profile.names( model$samples$af.profile ),
                        c( "auto", names( model$af.profiles ) ) )
    if ( length( unknown ) )
      problems <- c( problems, paste0(
        "The sample table names AF profiles the model does not hold: ",
        paste( unknown, collapse = ", " ), "." ) )
  }

  if ( length( problems ) && stop.on.problem )
    stop( paste( problems, collapse = "\n" ), call. = FALSE )
  if ( length( problems ) ) for ( p in problems ) warning( p, call. = FALSE )

  invisible( report )
}


#' @title Define the Per-Sample Table
#'
#' @description
#' Makes the table of per-sample choices the noise-model unmixing uses: one
#' row per FCS file, with the AF profile it is unmixed with, whether it holds
#' cells or beads, and its correction group. Edit the table (in R or in a
#' spreadsheet) and add it to the model with `set.model.samples()`.
#'
#' Particle type from the file name: a file whose name (not its folders)
#' contains "bead" and not "cells" is `"beads"`; everything else is
#' `"cells"`.
#'
#' AF profile: the model's only AF profile when it holds one; otherwise
#' `"auto"` (chosen per file by scatter matching when unmixing). Bead files
#' get `NA` (no AF).
#'
#' @param files Character, FCS file paths, or a folder whose FCS files are
#'   listed.
#' @param model Optional `autospectral.model`, for its AF profile names.
#' @param af.profile Optional character, one AF profile name for every cell
#'   file (overrides the default above).
#' @param correction.group Optional character, a correction group per file
#'   (recycled). Default `NA` (none).
#'
#' @return A data frame: `file`, `particle` (`"cells"` or `"beads"`),
#'   `af.profile` (a profile name, several separated by `";"`, `"auto"`, or
#'   `NA` for no AF) and `correction.group`.
#'
#' @export

define.sample.table <- function( files, model = NULL, af.profile = NULL,
                                 correction.group = NA_character_ ) {

  if ( length( files ) == 1L && dir.exists( files ) )
    files <- list.files( files, pattern = "\\.fcs$", ignore.case = TRUE, full.names = TRUE )
  if ( !length( files ) ) stop( "No FCS files given.", call. = FALSE )

  is.bead <- .is.bead.name( files )
  profiles <- if ( is.null( model ) ) character( 0 ) else names( model$af.profiles )
  default.profile <- if ( !is.null( af.profile ) ) af.profile else
    if ( length( profiles ) == 1L ) profiles else "auto"

  data.frame(
    file             = files,
    particle         = ifelse( is.bead, "beads", "cells" ),
    af.profile       = ifelse( is.bead, NA_character_, default.profile ),
    correction.group = rep_len( as.character( correction.group ), length( files ) ),
    stringsAsFactors = FALSE
  )
}


#' @title Set the Per-Sample Table of an AutoSpectral Model
#'
#' @description
#' Checks a per-sample table (see `define.sample.table()`) and stores it in
#' the model: each file's AF profile must be one the model holds, several of
#' them separated by `";"` (combined into one AF library, as for a sample
#' with lymphocytes and monocytes), `"auto"`, or `NA` (no AF), and its
#' particle type `"cells"` or `"beads"`.
#'
#' @param model An `autospectral.model`.
#' @param samples Data frame with columns `file`, `particle`, `af.profile`
#'   and optionally `correction.group`.
#'
#' @return The model with `samples` set.
#'
#' @export

set.model.samples <- function( model, samples ) {

  .check.model.class( model )
  samples <- as.data.frame( samples, stringsAsFactors = FALSE )
  need <- c( "file", "particle", "af.profile" )
  if ( !all( need %in% names( samples ) ) )
    stop( "The sample table needs the columns ", paste( need, collapse = ", " ), ".", call. = FALSE )
  if ( !"correction.group" %in% names( samples ) ) samples$correction.group <- NA_character_
  if ( anyDuplicated( samples$file ) )
    stop( "A file is listed twice in the sample table: ",
          paste( unique( samples$file[ duplicated( samples$file ) ] ), collapse = ", " ), ".",
          call. = FALSE )
  bad <- setdiff( unique( samples$particle ), c( "cells", "beads" ) )
  if ( length( bad ) )
    stop( "`particle` must be \"cells\" or \"beads\", not: ", paste( bad, collapse = ", " ), ".",
          call. = FALSE )
  known <- c( "auto", names( model$af.profiles ) )
  unknown <- setdiff( .af.profile.names( samples$af.profile ), known )
  if ( length( unknown ) )
    stop( "The model holds no AF profile called: ", paste( unknown, collapse = ", " ),
          ". Add it with set.model.part( model, \"af.profiles\", ... ) or use \"auto\".",
          call. = FALSE )

  model$samples <- samples[ , c( "file", "particle", "af.profile", "correction.group" ) ]
  model
}


# Copies particle, AF profile and correction group onto the rows of `table`
# from the rows of `known` with the same file name (folders ignored).
.merge.sample.rows <- function( table, known ) {
  if ( is.null( known ) || !nrow( known ) ) return( table )
  if ( !"correction.group" %in% names( known ) ) known$correction.group <- NA_character_
  hit <- match( basename( table$file ), basename( known$file ) )
  found <- !is.na( hit )
  cols <- c( "particle", "af.profile", "correction.group" )
  table[ found, cols ] <- known[ hit[ found ], cols ]
  table
}


#' @export
print.autospectral.model <- function( x, ... ) {
  cat( "AutoSpectral model (", x$version, "), ", nrow( x$spectra ), " fluorophores x ",
       length( x$detectors ), " detectors",
       if ( !is.na( x$cytometer ) ) paste0( ", ", x$cytometer ) else "", "\n", sep = "" )
  report <- check.autospectral.model( x, stop.on.problem = FALSE )
  n.prof <- length( x$af.profiles )
  for ( i in seq_len( nrow( report ) ) ) {
    p <- report$part[ i ]
    extra <- if ( p == "af.profiles" && n.prof ) paste0( " (", n.prof, ": ",
                 paste( names( x$af.profiles ), collapse = ", " ), ")" ) else
      if ( p == "af.priors" && length( x$af.priors ) ) paste0( " (", length( x$af.priors ), " files)" ) else ""
    cat( sprintf( "  %-15s %s%s\n", p, report$status[ i ], extra ) )
  }
  cat( sprintf( "  %-15s %s\n", "samples",
                if ( is.null( x$samples ) ) "absent" else paste( nrow( x$samples ), "files" ) ) )
  invisible( x )
}


# ---------------------------------------------------------------------------
# Fingerprints
# ---------------------------------------------------------------------------
# A fingerprint is the MD5 (first 16 hex digits) of a canonical text form of
# an object: numbers rounded to 8 decimals and written with 15 significant
# digits, names kept, so the same values give the same fingerprint on every
# platform and R version.

.canonical.text <- function( x ) {
  if ( is.null( x ) ) return( "NULL" )
  if ( is.list( x ) ) {
    nm <- names( x )
    if ( is.null( nm ) ) nm <- rep( "", length( x ) )
    return( paste0( "list(", paste0( nm, "=", vapply( x, .canonical.text, character( 1 ) ),
                                     collapse = ";" ), ")" ) )
  }
  dn <- if ( !is.null( dim( x ) ) ) paste0( "dim=", paste( dim( x ), collapse = "x" ), ";dimnames=",
          paste( unlist( dimnames( x ) ), collapse = "," ), ";" ) else
          if ( !is.null( names( x ) ) ) paste0( "names=", paste( names( x ), collapse = "," ), ";" ) else ""
  body <- if ( is.numeric( x ) ) {
    v <- round( as.numeric( x ), 8 )
    v[ v == 0 ] <- 0
    paste( ifelse( is.na( v ), "NA", sprintf( "%.15g", v ) ), collapse = "," )
  } else {
    paste( ifelse( is.na( x ), "NA", as.character( x ) ), collapse = "\u001f" )
  }
  paste0( class( x )[ 1 ], "(", dn, body, ")" )
}

.object.fingerprint <- function( x ) {
  f <- tempfile( fileext = ".txt" )
  on.exit( unlink( f ) )
  writeLines( enc2utf8( .canonical.text( x ) ), f, useBytes = TRUE )
  substr( unname( tools::md5sum( f ) ), 1L, 16L )
}

# The noise model's fingerprint. Writing the noise model out as text (its fit
# table and stored negatives) takes about a second, so while an unmix.fcs()
# or unmix.folder() call runs it is computed once and reused: the model's
# noise model does not change during the call.
.noise.model.fingerprint <- function( model ) {
  if ( !isTRUE( .model.checks$active ) ) return( .object.fingerprint( model$noise.model ) )
  if ( is.null( .model.checks$noise ) ) .model.checks$noise <- .object.fingerprint( model$noise.model )
  .model.checks$noise
}

.model.checks <- new.env( parent = emptyenv() )

# Starts reusing the noise model's fingerprint for the calling function, unless
# an outer call already does. TRUE when it started; the caller then ends it on
# exit with .end.model.checks().
.begin.model.checks <- function() {
  if ( isTRUE( .model.checks$active ) ) return( FALSE )
  .model.checks$active <- TRUE
  .model.checks$noise <- NULL
  TRUE
}

.end.model.checks <- function() {
  .model.checks$active <- FALSE
  .model.checks$noise <- NULL
}

.spectra.fingerprint <- function( spectra ) {
  spectra <- as.matrix( spectra )
  spectra <- spectra[ rownames( spectra ) != "AF", , drop = FALSE ]
  storage.mode( spectra ) <- "double"
  .object.fingerprint( spectra )
}

# The control file's contents, line endings and trailing spaces ignored.
.file.fingerprint <- function( path ) {
  if ( is.null( path ) || !file.exists( path ) ) return( NA_character_ )
  .object.fingerprint( sub( "[[:space:]]+$", "", readLines( path, warn = FALSE ) ) )
}

# The record a step attaches to what it builds: what it was built from.
.built.from <- function( spectra, control.def.file = NULL, step, settings = list() ) {
  list(
    step     = step,
    spectra  = .spectra.fingerprint( spectra ),
    controls = .file.fingerprint( control.def.file ),
    settings = .object.fingerprint( settings ),
    created  = Sys.time(),
    version  = as.character( utils::packageVersion( "AutoSpectral" ) )
  )
}

.check.model.class <- function( model ) {
  if ( !inherits( model, "autospectral.model" ) )
    stop( "`model` must be an autospectral.model (see autospectral.model()).", call. = FALSE )
  invisible( TRUE )
}

# Whether each file holds beads, from its file name (not its folders): it
# contains "bead" and not "cells".
.is.bead.name <- function( files ) {
  base <- basename( files )
  grepl( "bead", base, ignore.case = TRUE ) & !grepl( "cells", base, ignore.case = TRUE )
}
