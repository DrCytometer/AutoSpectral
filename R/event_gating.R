# event_gating.R
#
# Which events of the control files the spillover spread, the settled spread
# and the spectral variant terms read: the events the fluorophore spectra
# were isolated from, so that what is measured on the controls describes the
# same cells as the spectra.

.GATING.SINGLET.QUANTILES <- c( 0.85, 0.975 )

#' @title Event Gating of the Control Measurements
#'
#' @description
#' The events of each control file that `get.spillover.spread()`,
#' `settle.spillover.spread()` and `learn.variant.terms()` read, as one of:
#' \itemize{
#'   \item `"automated"`: the cleaning `get.spectra.automated()` applies to
#'     every control (`read.fcs.clean()`): events at the scatter maxima
#'     removed and, with `remove.doublets`, the two-pass Area/Height singlet
#'     gate at `singlet.quantiles`. Use the same `singlet.quantiles` and
#'     `remove.doublets` as the spectra were extracted with.
#'   \item a `flow.control` from `define.flow.control()`: the events inside
#'     each control's scatter gate, as the spectra were isolated from. A file
#'     the flow.control does not hold (an unstained sample not in its control
#'     file) is read with the `"automated"` cleaning, with a warning.
#'   \item `"none"`: every event of the file.
#' }
#' Saturated events are handled by each step as before.
#'
#' @param gating `"automated"`, `"none"` or a `flow.control`.
#' @param singlet.quantiles,remove.doublets As in `get.spectra.automated()`.
#'
#' @return A list: `type`, `flow.control`, `singlet.quantiles`,
#'   `remove.doublets`.
#'
#' @noRd
.event.gating <- function( gating = "automated", singlet.quantiles = .GATING.SINGLET.QUANTILES,
                           remove.doublets = TRUE ) {
  if ( .is.flow.control( gating ) )
    return( list( type = "flow.control", flow.control = gating, singlet.quantiles = singlet.quantiles,
                  remove.doublets = remove.doublets ) )
  if ( !is.character( gating ) || length( gating ) != 1L || !gating %in% c( "automated", "none" ) )
    stop( "`gating` must be \"automated\", \"none\" or a flow.control from define.flow.control().",
          call. = FALSE )
  list( type = gating, flow.control = NULL, singlet.quantiles = singlet.quantiles,
        remove.doublets = remove.doublets )
}

.is.flow.control <- function( x ) {
  is.list( x ) && !is.null( x$expr.data ) && !is.null( x$event.sample ) && !is.null( x$filename )
}

# A short record of the gating for fingerprints and settings: a flow.control
# is described by its files and the per-sample sums of its gated events.
.gating.description <- function( g ) {
  if ( is.null( g ) || identical( g$type, "none" ) ) return( list( type = "none" ) )
  out <- list( type = g$type, singlet.quantiles = g$singlet.quantiles, remove.doublets = g$remove.doublets )
  if ( identical( g$type, "flow.control" ) ) {
    fc <- g$flow.control
    out$flow.control <- .object.fingerprint( list(
      files = fc$filename,
      sums  = rowsum( fc$expr.data, as.character( fc$event.sample ), reorder = TRUE ) ) )
  }
  out
}

# Step arguments with the gating replaced by its description (filled in with
# the defaults when absent), for the stage fingerprints of a run.
.gating.args.fingerprint <- function( args ) {
  args <- if ( is.null( args ) ) list() else args
  g <- .event.gating(
    if ( is.null( args$gating ) ) "automated" else args$gating,
    if ( is.null( args$singlet.quantiles ) ) .GATING.SINGLET.QUANTILES else args$singlet.quantiles,
    if ( is.null( args$remove.doublets ) ) TRUE else args$remove.doublets )
  args$gating <- .gating.description( g )
  args
}

# The events of an FCS file in the gating, with the columns of `columns`
# that the file holds, in that order. NULL gating reads every event.
.read.gated.events <- function( path, columns, gating, asp ) {
  if ( is.null( gating ) || identical( gating$type, "none" ) ) return( readFCS( path, columns = columns ) )
  if ( identical( gating$type, "flow.control" ) ) {
    ev <- .flow.control.events( gating$flow.control, path, columns )
    if ( !is.null( ev ) ) return( ev )
    warning( basename( path ), " is not in the flow.control (or lacks some of its channels); its events are ",
             "selected with the automated cleaning.", call. = FALSE )
  }
  scatter <- read.scatter.parameter( asp )
  ev <- read.fcs.clean( path, basename( path ), setdiff( columns, scatter ), scatter, Inf,
                        gating$singlet.quantiles, gating$remove.doublets, asp, verbose = FALSE )
  ev[ , intersect( columns, colnames( ev ) ), drop = FALSE ]
}

# The gated events of a file in a flow.control (its first sample of that
# file); NULL when the file is not there or a column is missing.
.flow.control.events <- function( fc, path, columns ) {
  hit <- which( tolower( basename( as.character( fc$filename ) ) ) == tolower( basename( path ) ) )
  if ( !length( hit ) ) return( NULL )
  sample <- names( fc$filename )[ hit[ 1L ] ]
  if ( is.null( sample ) || !all( columns %in% colnames( fc$expr.data ) ) ) return( NULL )
  rows <- which( as.character( fc$event.sample ) == sample )
  fc$expr.data[ rows, columns, drop = FALSE ]
}

# The gating arguments that measure a spread again as the model's spread was
# measured. A flow.control is not stored with the spread, so a spread
# measured in one is measured again with the automated cleaning, with a
# warning; a spread with no gating recorded reads every event.
.spread.gating.args <- function( spread ) {
  g <- spread$gating
  if ( is.null( g ) ) return( list( gating = "none" ) )
  if ( identical( g$type, "flow.control" ) )
    warning( "The model's spread was measured in a flow.control's gates, which the model does not store; the ",
             "spread under the corrected spectra is measured with the automated cleaning.", call. = FALSE )
  list( gating = if ( identical( g$type, "none" ) ) "none" else "automated",
        singlet.quantiles = if ( is.null( g$singlet.quantiles ) ) .GATING.SINGLET.QUANTILES else g$singlet.quantiles,
        remove.doublets = if ( is.null( g$remove.doublets ) ) TRUE else g$remove.doublets )
}
