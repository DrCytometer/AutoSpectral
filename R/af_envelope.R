# af_envelope.R

# The negative envelope of an AF profile: how wide each fluorophore's
# negative is on unstained cells once the profile's mean AF spectrum is
# taken out, as a function of how much AF a cell has. The per-cell AF
# choice uses it to tell a channel that is genuinely positive for a dye from
# one that is only off zero because of AF and noise.
#
# Stored as the "af.envelope" attribute of the AF spectra matrix returned by
# get.af.spectra(): the variance coefficients, the spectra they were
# measured with and a 5,000-event subsample of the unstained events, so the
# coefficients can be measured again under other spectra (a corrected set,
# or a model built with changed spectra) without the source file.

.AF.ENVELOPE.SAMPLE.EVENTS <- 5000L
.AF.ENVELOPE.SEED          <- 0L
.AF.NULL.VAR.BINS          <- 20L
.AF.NULL.VAR.MIN.EVENTS    <- 20L
.AF.NULL.VAR.FLOOR         <- 0.05
.AF.SATURATED.FRAC         <- 0.999
.AF.VAR.FLOOR              <- 1e-24


#' @title Fluorophore Positions With the Mean AF Removed
#'
#' @description
#' Each event's AF-free OLS unmix with the AF library's first spectrum (the
#' mean AF, as `get.af.spectra()` orders the library) removed, and that
#' spectrum's abundance, clamped at zero, estimated from the part of the
#' event no fluorophore can explain.
#'
#' @param raw Numeric matrix, events x detectors.
#' @param spectra Fluorophore spectra, fluorophores x detectors.
#' @param af.spectra AF spectra, variants x detectors, mean AF first.
#'
#' @return A list: `position` (events x fluorophores) and `k0` (the mean
#'   AF abundance per event).
#'
#' @noRd
.mean.af.position <- function( raw, spectra, af.spectra ) {
  lib <- .af.library( spectra, af.spectra )
  k0 <- pmax( as.vector( raw %*% lib$r[ , 1 ] ) / lib$k.denom[ 1 ], 0 )
  position <- raw %*% t( lib$U ) - outer( k0, lib$v[ , 1 ] )
  list( position = position, k0 = k0 )
}


#' @title Variance of the Negative at the Mean AF
#'
#' @description
#' In plain terms: on an unstained cell, every fluorophore should read zero
#' once the AF is taken out, but it never does exactly. How far off it reads
#' depends on how much AF the cell has: more AF means more photon noise, and
#' brighter AF also varies more in shape than the AF library can follow.
#' This measures that width per fluorophore as a smooth function of the AF
#' abundance, so the per-cell AF choice knows how large a reading has to be
#' before it is more likely real staining than AF.
#'
#' The maths: events are unmixed with the mean AF spectrum (row 1) removed
#' and split into 20 quantile bins of the mean AF abundance k. The squared
#' normalised MAD of every fluorophore in each bin is fitted as
#' c0 + c1 k + c2 k^2 by non-negative least squares on the relative error,
#' so the variance never falls with brighter AF. The linear part is the
#' AF's photon noise, the quadratic part its shape varying more than the
#' library resolves. With fewer than 4 bins of at least 20 events the
#' variance is the overall squared MAD. c0 is floored at 5% of the overall
#' squared MAD.
#'
#' @param raw Numeric matrix of unstained events, events x detectors.
#' @param spectra Fluorophore spectra, fluorophores x detectors.
#' @param af.spectra AF spectra, mean AF first.
#'
#' @return Numeric matrix, 3 x fluorophores, rows `c0`, `c1`, `c2`.
#'
#' @noRd
.af.null.variance <- function( raw, spectra, af.spectra ) {

  pos <- .mean.af.position( raw, spectra, af.spectra )
  position <- pos$position
  k0 <- pos$k0
  overall <- .robust.var( position )
  fluor.n <- ncol( position )

  coef <- matrix( 0, nrow = 3L, ncol = fluor.n,
                  dimnames = list( c( "c0", "c1", "c2" ), rownames( spectra ) ) )
  coef[ 1, ] <- overall

  n.bins <- as.integer( max( 1L, min( .AF.NULL.VAR.BINS, length( k0 ) %/% .AF.NULL.VAR.MIN.EVENTS ) ) )
  if ( n.bins >= 4L ) {
    edges <- stats::quantile( k0, seq( 0, 1, length.out = n.bins + 1L ), names = FALSE, type = 7 )
    bin <- pmin( pmax( findInterval( k0, edges ), 1L ), n.bins )
    centres <- numeric( 0 )
    variances <- NULL
    for ( b in seq_len( n.bins ) ) {
      sel <- bin == b
      if ( sum( sel ) >= .AF.NULL.VAR.MIN.EVENTS ) {
        centres <- c( centres, mean( k0[ sel ] ) )
        variances <- rbind( variances, .robust.var( position[ sel, , drop = FALSE ] ) )
      }
    }
    if ( length( centres ) >= 4L ) {
      top <- max( max( centres ), 1e-12 )
      scale <- c( 1, top, top^2 )
      design <- cbind( 1, centres, centres^2 ) / rep( scale, each = length( centres ) )
      for ( f in seq_len( fluor.n ) ) {
        v <- pmax( variances[ , f ], .AF.VAR.FLOOR )
        a <- design / v
        coef[ , f ] <- .nnls.normal( crossprod( a ), colSums( a ) ) / scale
      }
    }
  }

  coef[ 1, ] <- pmax( coef[ 1, ], .AF.NULL.VAR.FLOOR * overall )
  coef
}


#' @title Make the Negative Envelope of an AF Profile
#'
#' @description
#' Draws a seeded 5,000-event subsample of the unstained events the profile
#' was extracted from and measures the variance of the negative on it
#' (`.af.null.variance()`), so the same numbers can be measured again later
#' from the stored subsample.
#'
#' @param unstained.raw Numeric matrix of unstained events (detectors as in
#'   `spectra`).
#' @param spectra Fluorophore spectra, fluorophores x detectors.
#' @param af.spectra AF spectra, mean AF first.
#' @param unstained.file Character, the file's name.
#' @param unstained.path Character, the file's full path, or `NA` when the
#'   events were not read from a file.
#'
#' @return A list: `null.var` (3 x fluorophores), `fluorophores`, `spectra`
#'   (the spectra it was measured with), `fingerprint` (of those spectra),
#'   `sample` (the unstained subsample), `unstained.file` and
#'   `unstained.path`.
#'
#' @noRd
.make.af.envelope <- function( unstained.raw, spectra, af.spectra, unstained.file = NA_character_,
                               unstained.path = NA_character_ ) {
  raw <- as.matrix( unstained.raw[ , colnames( spectra ), drop = FALSE ] )
  storage.mode( raw ) <- "double"
  raw <- raw[ .subsample.idx( nrow( raw ), .AF.ENVELOPE.SAMPLE.EVENTS, .AF.ENVELOPE.SEED ), , drop = FALSE ]
  .af.envelope.from.sample( raw, spectra, af.spectra, unstained.file, unstained.path )
}

.af.envelope.from.sample <- function( sample, spectra, af.spectra, unstained.file,
                                      unstained.path = NA_character_ ) {
  spectra <- spectra[ rownames( spectra ) != "AF", , drop = FALSE ]
  list(
    null.var       = .af.null.variance( sample, spectra, af.spectra ),
    fluorophores   = rownames( spectra ),
    spectra        = spectra,
    fingerprint    = .spectra.fingerprint( spectra ),
    sample         = sample,
    unstained.file = unstained.file,
    unstained.path = unstained.path
  )
}

# The full path of a file that exists, otherwise NA.
.existing.path <- function( path ) {
  if ( is.character( path ) && length( path ) == 1L && !is.na( path ) && file.exists( path ) )
    normalizePath( path ) else NA_character_
}


#' @title Bring an AF Profile's Envelope Up to Date With Other Spectra
#'
#' @description
#' Measures the variance of the negative again from the stored unstained
#' subsample when the envelope was made with other spectra than `spectra`.
#' A profile without an envelope is returned unchanged.
#'
#' @param af.spectra AF spectra matrix, possibly carrying an `"af.envelope"`.
#' @param spectra Fluorophore spectra the envelope must match.
#'
#' @return `af.spectra`, its envelope measured with `spectra`.
#'
#' @noRd
.refresh.af.envelope <- function( af.spectra, spectra ) {
  env <- attr( af.spectra, "af.envelope" )
  if ( is.null( env ) ) return( af.spectra )
  spectra <- spectra[ rownames( spectra ) != "AF", , drop = FALSE ]
  if ( identical( env$fingerprint, .spectra.fingerprint( spectra ) ) ) return( af.spectra )
  sample <- env$sample[ , colnames( spectra ), drop = FALSE ]
  attr( af.spectra, "af.envelope" ) <- .af.envelope.from.sample(
    sample, spectra, af.spectra[ , colnames( spectra ), drop = FALSE ], env$unstained.file,
    if ( is.null( env$unstained.path ) ) NA_character_ else env$unstained.path )
  af.spectra
}


#' @title Envelope Used When Scoring AF Candidates
#'
#' @description
#' The stored variance of the negative plus the spillover spread: a bright
#' dye widens the negatives of the fluorophores its spectrum overlaps, so a
#' channel beside it needs a larger reading before it counts as positive.
#' The spread is made finite, non-negative and zero on the diagonal, and
#' fluorophores without a measured row get none.
#'
#' @param af.spectra AF spectra with an `"af.envelope"` measured with
#'   `spectra`.
#' @param spectra Fluorophore spectra.
#' @param spread Optional spread matrix, source x target fluorophores, in
#'   variance per unit of the source's abundance.
#' @param ceiling Numeric, the detector value at which a detector saturates.
#'
#' @return A list (`null.var`, `spread`, `mean.row`, `ceiling`,
#'   `saturated.frac`), or `NULL` when the profile has no envelope.
#'
#' @noRd
.runtime.af.envelope <- function( af.spectra, spectra, spread = NULL, ceiling = Inf ) {
  env <- attr( af.spectra, "af.envelope" )
  if ( is.null( env ) ) return( NULL )
  fluors <- rownames( spectra )
  null.var <- env$null.var[ , fluors, drop = FALSE ]
  list( null.var = null.var, spread = .spread.matrix( spread, fluors ), mean.row = 1L,
        ceiling = as.numeric( ceiling ), saturated.frac = .AF.SATURATED.FRAC )
}

# The spillover spread on the given fluorophores (source x target): finite,
# non-negative and zero on the diagonal; fluorophores without a measured row
# get none. NULL without a spread or when nothing spreads.
.spread.matrix <- function( spread, fluors ) {
  if ( is.null( spread ) ) return( NULL )
  ss <- matrix( 0, length( fluors ), length( fluors ), dimnames = list( fluors, fluors ) )
  src <- intersect( rownames( spread ), fluors )
  tgt <- intersect( colnames( spread ), fluors )
  ss[ src, tgt ] <- spread[ src, tgt, drop = FALSE ]
  ss[ !is.finite( ss ) | ss < 0 ] <- 0
  diag( ss ) <- 0
  if ( !any( ss > 0 ) ) NULL else ss
}


#' @title Add the Negative Envelope to an Existing AF Profile
#'
#' @description
#' Adds the negative envelope that the `"noise"` pipeline's per-cell AF
#' choice needs to an AF profile extracted without one (for example a CSV
#' saved by AutoSpectral 1.9.x), from the unstained sample the profile was
#' extracted from. The AF spectra themselves, and with them the AF Index
#' numbering, are not changed.
#'
#' In plain terms: the envelope records how wide each fluorophore's negative
#' is on the unstained cells once the mean AF is taken out, as a function of
#' how much AF a cell has, so the per-cell AF choice can tell a channel that
#' is only off zero because of AF and noise from one that is stained. It is
#' measured exactly as `get.af.spectra()` measures it: on the unstained
#' events left after the same contaminant filter, from a seeded 5,000-event
#' subsample that is stored with it.
#'
#' The maths: see `get.af.spectra()`, argument `envelope`. The first row of
#' `af.spectra` must be the mean AF spectrum, as `get.af.spectra()` orders
#' the library.
#'
#' @param af.spectra AF spectra matrix (variants x detectors), or the path of
#'   a CSV file saved by `get.af.spectra()`.
#' @param unstained.sample Path of the unstained FCS file the profile was
#'   extracted from.
#' @param spectra Fluorophore spectra, fluorophores x detectors.
#' @param remove.contaminants Logical, apply `get.af.spectra()`'s contaminant
#'   filter before measuring. Default `TRUE`; use the setting the profile was
#'   extracted with.
#' @param contaminant.threshold Numeric, the filter's cosine similarity
#'   threshold. Default `0.99`.
#' @param verbose Logical. Default `TRUE`.
#'
#' @return `af.spectra` with an `"af.envelope"` attribute and a
#'   `"built.from"` record, ready for `set.model.part()`.
#'
#' @seealso [get.af.spectra()], [unmix.per.cell.af()]
#'
#' @export

add.af.envelope <- function( af.spectra, unstained.sample, spectra, remove.contaminants = TRUE,
                             contaminant.threshold = 0.99, verbose = TRUE ) {

  if ( is.character( af.spectra ) )
    af.spectra <- as.matrix( utils::read.csv( af.spectra, row.names = 1, check.names = FALSE ) )
  if ( !file.exists( unstained.sample ) ) stop( "File not found: ", unstained.sample, call. = FALSE )
  spectra <- spectra[ rownames( spectra ) != "AF", , drop = FALSE ]
  missing <- setdiff( colnames( spectra ), colnames( af.spectra ) )
  if ( length( missing ) )
    stop( "af.spectra lacks the detectors of spectra: ", paste( missing, collapse = ", " ), ".",
          call. = FALSE )

  raw <- readFCS( unstained.sample, columns = colnames( spectra ) )
  if ( remove.contaminants ) {
    keep <- .filter.contaminant.events( sweep( raw, 2, colMeans( raw ), "-" ), spectra,
                                        contaminant.threshold )
    if ( verbose && any( !keep ) )
      message( "\033[32m", sum( !keep ), " event(s) removed by the contaminant filter.", "\033[0m" )
    raw <- raw[ keep, , drop = FALSE ]
  }

  af <- af.spectra[ , colnames( spectra ), drop = FALSE ]
  attr( af, "af.envelope" ) <- .make.af.envelope( raw, spectra, af, basename( unstained.sample ),
                                                  .existing.path( unstained.sample ) )
  attr( af, "built.from" ) <- .built.from(
    spectra, step = "add.af.envelope()",
    settings = list( unstained = basename( unstained.sample ), remove.contaminants = remove.contaminants,
                     contaminant.threshold = contaminant.threshold ) )
  if ( verbose ) message( "\033[32m", "Negative envelope measured on ", min( nrow( raw ), .AF.ENVELOPE.SAMPLE.EVENTS ),
                          " events of ", basename( unstained.sample ), ".", "\033[0m" )
  af
}
