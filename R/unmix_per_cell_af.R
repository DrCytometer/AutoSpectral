# unmix_per_cell_af.R

#' @title Per-Cell AF Unmixing With the Noise Model
#'
#' @description
#' Unmixes each cell with its own autofluorescence (AF) spectrum, chosen from
#' an AF profile, as the `"noise"` pipeline does before (or instead of) the
#' noise-weighted fluorophore fit. Three things differ from the per-cell AF
#' of the `joint` pipeline.
#'
#' **Positivity-weighted AF choice.** In plain terms: when judging which AF
#' spectrum fits a cell, the fluorophores the cell is clearly positive for
#' are left out of the judgement, so real staining is not mistaken for AF and
#' cancelled. How positive a channel is is judged against how wide its
#' negative is at the cell's AF level (the profile's envelope, see
#' `get.af.spectra()`) plus the spillover spread from the dyes the cell is
#' bright for. Without an envelope the choice is the joint L2 score of
#' `assign.af.joint.cov.l2()`.
#'
#' The maths: for each candidate j with abundance k_j (the projection on the
#' candidate's out-of-span residual, clamped at 0), the score is
#' log(e_fluor) + log(e_resid). e_resid is the proportional raw-space
#' residual, as in the joint L2 score. e_fluor is
#' sum_f w_f (1 - p_f) (u_f - k_j v_jf)^2 / sum_f w_f (1 - p_f) u_f^2, with u
#' the AF-free unmix, v_j the candidate's in-span projection and w_f the AF
#' library's covariance weight. p_f = erf(max(x_f, 0) / sqrt(2 var_f)) is how
#' clearly positive channel f is at x = u - k_m v_m (the mean AF removed),
#' with var_f = c0 + c1 k_m + c2 k_m^2 (the envelope) + sum_a `SS[a, f]`
#' max(x_a, 0) (the spillover spread). Ties go to the first candidate.
#'
#' **Noise-aware AF abundance.** In plain terms: on a cell that is bright for
#' a dye, the part of its spectrum that no dye explains also carries that
#' dye's photon noise, so its AF reading is mostly noise. Clamping negative
#' readings at 0 piles such cells up at exactly 0 (their AF left in the dye
#' channels) and leaves a tail with too much AF taken out. The noise-aware
#' abundance weighs each cell's reading against what cells of the same size
#' (SSC) in the sample have, by how informative the reading is: a dim cell
#' keeps its own value, a bright cell is pulled towards the typical AF of
#' cells of its size. The prior is fitted per sample by `fit.af.prior()`.
#' The chosen AF spectrum is the same either way.
#'
#' The maths: the posterior mean of the AF abundance under the sample's
#' two-component prior truncated at 0, with the reading's sampling variance
#' from the noise model (see `fit.af.prior()`).
#'
#' **Saturated detectors.** Events with a detector at the ceiling
#' (`asp$expr.data.max`) are refitted on their unsaturated detectors,
#' grouped by which detectors are saturated, when every fluorophore can still
#' be told apart without them. Needs an envelope.
#'
#' **AF shape bend.** With the noise-aware abundance and a bend learnt for
#' the profile (`set.model.af.bend()`), the fluorophores of high-AF events
#' are reported with their AF allowed to bend a little along the learnt
#' shapes (see `learn.af.bend()`). The AF abundance and AF Index are
#' unchanged.
#'
#' **Several AF profiles.** A sample can be given several profiles (for
#' example lymphocytes and monocytes): their spectra are stacked into one
#' library, each keeping its own envelope. Positivity is judged at the mean
#' AF spectrum of the profile that best fits the cell's residual, with that
#' profile's variance of the negative. The prior and the AF shape bend are
#' those of the combined library.
#'
#' Simplifications of this version: the prior mean depends on log SSC only;
#' events refitted on their unsaturated detectors are not bent.
#'
#' @param raw.data Numeric matrix of raw events, events x detectors. Columns
#'   are matched to the model's detectors by name; other columns are ignored,
#'   except the prior's SSC channel, which is read when present.
#' @param model An `autospectral.model` holding the spectra, the AF profile
#'   and (for the positivity weighting with spread, and the noise-aware
#'   abundance) the spillover spread and the noise model. The AF choice
#'   uses the first-pass spread; the settled spread is for `unmix.m2pg()`.
#' @param af.profile Character, the name of the AF profile in `model`, or
#'   several, as a vector or separated by `";"` (combined into one library).
#'   Default: the model's only profile.
#' @param asp The AutoSpectral parameter list; `asp$expr.data.max` is the
#'   detector ceiling.
#' @param af.prior Optional `autospectral.af.prior` from `fit.af.prior()`.
#'   Required for `abundance = "noise.aware"`; without it the abundance is
#'   clamped, with a warning.
#' @param log.ssc Optional numeric vector, log SSC of each event. Default:
#'   read from `raw.data` when it holds the prior's SSC channel; otherwise
#'   every event gets the sample's median.
#' @param particle `"cells"` (default) or `"beads"`: which noise class.
#' @param abundance `"noise.aware"` (default) or `"clamped"`.
#' @param positivity Logical, use the positivity-weighted choice when the
#'   profile has an envelope. Default `TRUE`; `FALSE` gives the joint L2
#'   score.
#' @param handle.saturation Logical, refit events with saturated detectors.
#'   Default `TRUE`.
#' @param chunk.size Integer, events per block of the R code. Default
#'   `50000`.
#' @param use.rcpp Logical, run the per-cell work in AutoSpectralRcpp
#'   (`unmix.per.cell.af.fast()`, OpenMP). Default `FALSE`. The results equal
#'   the R code to rounding; without a version of AutoSpectralRcpp that has
#'   it, the R code runs, with a warning.
#' @param threads Integer, OpenMP threads for `use.rcpp = TRUE`. Default
#'   `asp$worker.process.n` when set, otherwise `1`.
#' @param af.shape.bend Logical, apply the model's AF shape bend for the
#'   profile with the noise-aware abundance. Default `TRUE`; no effect when
#'   the model holds no bend for the profile.
#'
#' @return Numeric matrix, events x (fluorophores, `"AF"`, `"AF Index"`),
#'   as `unmix.autospectral()` returns: AF-corrected OLS abundances, the AF
#'   abundance and the row of the AF profile each event was given.
#'
#' @seealso [fit.af.prior()], [get.af.spectra()], [autospectral.model()]
#'
#' @export

unmix.per.cell.af <- function(
    raw.data,
    model,
    af.profile        = NULL,
    asp,
    af.prior          = NULL,
    log.ssc           = NULL,
    particle          = c( "cells", "beads" ),
    abundance         = c( "noise.aware", "clamped" ),
    positivity        = TRUE,
    handle.saturation = TRUE,
    chunk.size        = 50000L,
    use.rcpp          = FALSE,
    threads           = NULL,
    af.shape.bend     = TRUE
) {

  .check.model.class( model )
  particle  <- match.arg( particle )
  abundance <- match.arg( abundance )
  fast <- .per.cell.af.engine( use.rcpp, threads, asp )

  lib <- .model.af.library( model, af.profile, asp, positivity, settled = FALSE )
  raw <- .model.raw( raw.data, model )

  posterior <- NULL
  if ( abundance == "noise.aware" ) {
    if ( is.null( af.prior ) ) {
      warning( "No AF prior given; the AF abundance is clamped at 0. Fit one with fit.af.prior().",
               call. = FALSE )
    } else {
      .check.af.prior( af.prior, model, lib$profile.fingerprint )
      posterior <- .af.posterior( af.prior, model, particle )
      if ( is.null( log.ssc ) && !is.na( af.prior$ssc.channel ) &&
           af.prior$ssc.channel %in% colnames( raw.data ) )
        log.ssc <- log( pmax( as.numeric( raw.data[ , af.prior$ssc.channel ] ), 1 ) )
    }
  }

  bend <- if ( isTRUE( af.shape.bend ) && !is.null( posterior ) ) .model.af.bend( model, lib ) else NULL
  res <- .per.cell.af( raw, lib, posterior, log.ssc, handle.saturation, chunk.size, fast, bend = bend )

  out <- cbind( res$fluorophores, AF = res$af, `AF Index` = res$af.index )
  colnames( out ) <- c( rownames( model$spectra ), "AF", "AF Index" )
  out
}


# ---------------------------------------------------------------------------
# AF library terms
# ---------------------------------------------------------------------------

#' @title Precomputed Terms of an AF Library
#'
#' @description
#' The matrices the per-cell AF choice needs, computed once per library:
#' the OLS unmixing matrix `U`, each AF spectrum's in-span projection `v`
#' (fluorophores x variants) and out-of-span residual `r` (detectors x
#' variants), `r.dots` (their squared norms), the covariance weights `w`,
#' `k.denom` (`r.dots` floored at 1% of the largest, so a variant lying
#' almost inside the fluorophore span cannot receive an exploding
#' abundance) and `c.fluor` (sum_f w_f v_fj^2).
#'
#' @noRd
.af.library <- function( spectra, af.spectra, envelope = NULL ) {
  spectra <- as.matrix( spectra )
  af <- as.matrix( af.spectra )[ , colnames( spectra ), drop = FALSE ]
  U <- solve.default( tcrossprod( spectra ), spectra )
  v <- U %*% t( af )
  r <- t( af ) - t( spectra ) %*% v
  r.dots <- colSums( r^2 )
  r.dots[ r.dots <= 0 ] <- 1e-10
  af.cov <- if ( nrow( af ) > 1L ) stats::cov( af ) else matrix( 0, ncol( af ), ncol( af ) )
  w <- sqrt( abs( diag( U %*% af.cov %*% t( U ) ) ) )
  if ( max( w ) < 1e-12 ) w <- rep( 1, nrow( spectra ) )
  list(
    spectra  = spectra,
    af       = af,
    U        = U,
    v        = v,
    r        = r,
    r.dots   = r.dots,
    w        = w,
    k.denom  = pmax( r.dots, 0.01 * max( max( r.dots ), 1e-10 ) ),
    c.fluor  = colSums( w * v^2 ),
    envelope = envelope
  )
}

# The AF library of one AF profile in a model, or of several combined, with
# its runtime envelope. The envelope's spread is the model's settled spread
# when it holds a current one (settled = TRUE), otherwise the first-pass
# spread.
.model.af.library <- function( model, af.profile, asp, positivity = TRUE, settled = TRUE ) {
  profiles <- model$af.profiles
  if ( !length( profiles ) )
    stop( "The model holds no AF profile. Add one with set.model.part( model, \"af.profiles\", af.spectra, name = \"<profile name>\" ).",
          call. = FALSE )
  if ( is.null( af.profile ) ) {
    if ( length( profiles ) > 1L )
      stop( "The model holds several AF profiles; name one with `af.profile`.", call. = FALSE )
    af.profile <- names( profiles )[ 1 ]
  }
  names <- .af.profile.names( af.profile )
  missing <- setdiff( names, names( profiles ) )
  if ( !length( names ) || length( missing ) )
    stop( "The model holds no AF profile called ", paste( missing, collapse = ", " ), ".", call. = FALSE )
  ceiling <- if ( is.null( asp$expr.data.max ) ) Inf else asp$expr.data.max
  spread <- if ( settled && positivity ) .model.settled.spread( model ) else NULL
  if ( is.null( spread ) && !is.null( model$spread ) ) spread <- model$spread$spillover.spread
  afs <- lapply( names, function( p ) .refresh.af.envelope( profiles[[ p ]], model$spectra ) )
  envelope <- NULL
  if ( positivity ) {
    envelopes <- lapply( afs, .runtime.af.envelope, spectra = model$spectra, spread = spread, ceiling = ceiling )
    envelope <- .combine.af.envelopes( envelopes, vapply( afs, nrow, integer( 1 ) ) )
    if ( is.null( envelope ) )
      warning( "AF profile ", paste( names[ vapply( envelopes, is.null, logical( 1 ) ) ], collapse = ", " ),
               " has no negative envelope; the AF choice uses the joint L2 score. Extract it again with ",
               "get.af.spectra() to store one.", call. = FALSE )
  }
  af <- do.call( rbind, lapply( afs, function( a ) unclass( as.matrix( a ) )[ , colnames( model$spectra ), drop = FALSE ] ) )
  lib <- .af.library( model$spectra, af, envelope )
  lib$profile.name <- paste( names, collapse = ";" )
  lib$profile.names <- names
  lib$profile.fingerprint <- .af.library.fingerprint( afs )
  lib
}

# The fingerprint of an AF library's profiles (their spectra and variances
# of the negative): one profile's own, or of the profiles in order.
.af.library.fingerprint <- function( afs ) {
  if ( length( afs ) == 1L ) .af.profile.fingerprint( afs[[ 1 ]] ) else
    .object.fingerprint( unname( lapply( afs, .af.profile.fingerprint ) ) )
}

.af.profile.fingerprint <- function( af.spectra ) {
  env <- attr( af.spectra, "af.envelope" )
  .object.fingerprint( list( spectra = unclass( as.matrix( af.spectra ) )[ , , drop = FALSE ],
                             null.var = if ( is.null( env ) ) NULL else env$null.var ) )
}

#' @title Experiment-Wide AF Index
#'
#' @description
#' The AF Index of each row of an AF library, numbered across every AF
#' profile the model holds, as Honeychrome numbers it: every spectrum of
#' every profile gets one index, 1 to N (N the number of AF spectra in the
#' model), profiles in the order the model stores them, and within a profile
#' the spectra in order of spectral angle to the profile's mean spectrum,
#' closest first (ties keep their stored order). So a cell's AF Index names
#' the same AF spectrum in every file of the experiment, whichever profiles
#' its sample was given.
#'
#' @param model An `autospectral.model`.
#' @param profile.names The library's profiles, in the order their spectra
#'   are stacked.
#'
#' @return An integer vector, one index per library row; `NULL` when no
#'   name is a profile of the model.
#'
#' @noRd
.af.index.lookup <- function( model, profile.names ) {
  offsets <- list()
  offset <- 0L
  for ( p in names( model$af.profiles ) ) {
    af <- unclass( as.matrix( model$af.profiles[[ p ]] ) )
    n <- nrow( af )
    rank <- integer( n )
    rank[ .rank.af.spectra( af ) ] <- seq_len( n )
    offsets[[ p ]] <- offset + rank
    offset <- offset + n
  }
  parts <- offsets[ intersect( profile.names, names( offsets ) ) ]
  if ( !length( parts ) ) return( NULL )
  as.integer( unlist( parts[ profile.names[ profile.names %in% names( parts ) ] ], use.names = FALSE ) )
}

# The number of AF spectra across the model's AF profiles (the largest AF
# Index).
.af.index.total <- function( model ) {
  sum( vapply( model$af.profiles, function( a ) nrow( as.matrix( a ) ), integer( 1 ) ) )
}

# One profile's spectra in order of spectral angle to its mean spectrum,
# closest first (cosine similarity descending, ties in stored order).
.rank.af.spectra <- function( af ) {
  if ( !nrow( af ) ) return( integer( 0 ) )
  norms <- sqrt( rowSums( af^2 ) )
  norms[ norms < 1e-12 ] <- 1
  m <- colMeans( af )
  cosine <- as.vector( af %*% m ) / ( norms * max( sqrt( sum( m^2 ) ), 1e-12 ) )
  order( -cosine, seq_len( nrow( af ) ) )
}

#' @title The AF Profile Names of an Assignment
#'
#' @description
#' A sample's AF profile assignment names one profile or several, as a
#' character vector or in one string separated by `";"` (the sample table's
#' form). Returns the names, trimmed, empty and missing ones dropped, in
#' order and without repeats.
#'
#' @noRd
.af.profile.names <- function( x ) {
  if ( is.null( x ) ) return( character( 0 ) )
  x <- unlist( strsplit( as.character( x[ !is.na( x ) ] ), ";", fixed = TRUE ), use.names = FALSE )
  x <- trimws( x )
  unique( x[ nzchar( x ) ] )
}

#' @title Envelope of a Combined AF Library
#'
#' @description
#' The runtime envelope of profiles whose spectra are stacked in the order
#' given, `sizes[ i ]` spectra each: the variance of the negative of each
#' profile stacked (three rows per profile: c0, c1, c2), the library row of
#' each profile's mean AF spectrum in `mean.row`, and the spread, ceiling and
#' saturated share the profiles share. `NULL` when any profile has no
#' envelope; a single envelope is returned as it is.
#'
#' @noRd
.combine.af.envelopes <- function( envelopes, sizes ) {
  if ( !length( envelopes ) || any( vapply( envelopes, is.null, logical( 1 ) ) ) ) return( NULL )
  if ( length( envelopes ) == 1L ) return( envelopes[[ 1 ]] )
  offsets <- c( 0L, cumsum( as.integer( sizes ) ) )[ seq_along( envelopes ) ]
  merged <- envelopes[[ 1 ]]
  merged$null.var <- do.call( rbind, lapply( envelopes, function( e ) e$null.var ) )
  merged$mean.row <- as.integer( unlist( Map( function( e, o ) e$mean.row + o, envelopes, offsets ) ) )
  merged
}

#' @title The Mean AF Row Each Event Is Judged At
#'
#' @description
#' With several profiles in a library, positivity is judged at the mean AF
#' spectrum of the profile whose fit leaves the smallest proportional
#' residual (`e.resid`, events x variants); the first wins ties. Returns the
#' position in `mean.row` per event (1 with one profile).
#'
#' @noRd
.mean.row.pick <- function( e.resid, mean.row ) {
  if ( length( mean.row ) == 1L ) return( rep( 1L, nrow( e.resid ) ) )
  max.col( -e.resid[ , mean.row, drop = FALSE ], ties.method = "first" )
}

# Raw events with the model's detectors, in the model's order.
.model.raw <- function( raw.data, model ) {
  missing <- setdiff( model$detectors, colnames( raw.data ) )
  if ( length( missing ) )
    stop( "raw.data lacks the model's detectors: ", paste( missing, collapse = ", " ), ".", call. = FALSE )
  raw <- as.matrix( raw.data[ , model$detectors, drop = FALSE ] )
  storage.mode( raw ) <- "double"
  raw
}

# The compiled engine and its thread count, or NULL for the R code.
.per.cell.af.engine <- function( use.rcpp, threads, asp, fun = "unmix.per.cell.af.fast" ) {
  if ( !isTRUE( use.rcpp ) ) return( NULL )
  if ( !requireNamespace( "AutoSpectralRcpp", quietly = TRUE ) ||
       !fun %in% getNamespaceExports( "AutoSpectralRcpp" ) ) {
    warning( "This version of AutoSpectralRcpp has no ", fun, "(); the R code is used. ",
             "Install AutoSpectralRcpp 2.0.0 or later.", call. = FALSE )
    return( NULL )
  }
  if ( is.null( threads ) ) threads <- asp$worker.process.n
  if ( is.null( threads ) || !is.finite( threads ) ) threads <- 1L
  if ( threads == 0 ) threads <- parallelly::availableCores()
  list( threads = as.integer( max( threads, 1L ) ) )
}


# ---------------------------------------------------------------------------
# AF choice
# ---------------------------------------------------------------------------

# Spillover variance added to every fluorophore at the given positions.
.af.spread.variance <- function( position, envelope ) {
  if ( is.null( envelope$spread ) ) return( NULL )
  pmax( position, 0 ) %*% envelope$spread
}

# 1 - p per channel, p = erf( max( x, 0 ) / sqrt( 2 var ) ): 1 at and below
# zero, 0.317, 0.046 and 0.0027 at 1, 2 and 3 SDs, never exactly 0.
.positivity.weight <- function( position, var ) {
  2 * stats::pnorm( -pmax( position, 0 ) / sqrt( pmax( var, .AF.VAR.FLOOR ) ) )
}

# Fluorophore term of the positivity-weighted score, events x variants. With
# several profiles, each event is judged at the mean AF row of the profile
# with the smallest proportional residual (e.resid), with that profile's
# variance of the negative.
.positivity.fluor.term <- function( u, k, lib, e.resid ) {
  env <- lib$envelope
  n <- nrow( u )
  pick <- .mean.row.pick( e.resid, env$mean.row )
  m <- env$mean.row[ pick ]
  k.mean <- k[ cbind( seq_len( n ), m ) ]
  position <- u - k.mean * t( lib$v )[ m, , drop = FALSE ]
  nv <- env$null.var
  c0 <- nv[ 3L * pick - 2L, , drop = FALSE ]
  c1 <- nv[ 3L * pick - 1L, , drop = FALSE ]
  c2 <- nv[ 3L * pick, , drop = FALSE ]
  var <- c0 + k.mean * ( c1 + k.mean * c2 )
  spread.var <- .af.spread.variance( position, env )
  if ( !is.null( spread.var ) ) var <- var + spread.var
  weight <- .positivity.weight( position, var ) * rep( lib$w, each = n )
  base <- rowSums( weight * u * u ) + 1e-6
  e.fluor <- -2 * k * ( ( weight * u ) %*% lib$v ) + k * k * ( weight %*% ( lib$v * lib$v ) ) + base
  pmax( e.fluor, 0 ) / base
}

# Per row, the first column within 1e-9 of the row minimum.
.first.within.tolerance <- function( score ) {
  n <- nrow( score )
  mins <- score[ cbind( seq_len( n ), max.col( -score, ties.method = "first" ) ) ]
  max.col( ( score <= mins + 1e-9 ) * 1, ties.method = "first" )
}

#' @title Score and Choose the AF Spectrum of Each Event in a Block
#'
#' @description
#' Joint covariance-weighted L2 score (without an envelope) or the
#' positivity-weighted score (with one). Both error terms are quadratics in
#' the candidate's abundance, so all candidates are scored with a few matrix
#' products.
#'
#' @return A list: `best` (the chosen row of the AF library per event),
#'   `numerator` (events x variants, the projections on the residual
#'   directions) and `unmixed` (the AF-free OLS unmix).
#'
#' @noRd
.assign.af.block <- function( chunk, lib ) {
  n <- nrow( chunk )
  unmixed <- chunk %*% t( lib$U )
  resid <- chunk - pmax( unmixed, 0 ) %*% lib$spectra
  base.e.resid <- rowSums( resid * resid ) + 1e-6
  numerator <- chunk %*% lib$r
  k <- pmax( numerator / rep( lib$k.denom, each = n ), 0 )
  e.resid <- -2 * k * ( resid %*% lib$r ) + k * k * rep( lib$r.dots, each = n ) + base.e.resid
  e.resid <- pmax( e.resid, 0 ) / base.e.resid

  if ( !is.null( lib$envelope ) ) {
    e.fluor <- .positivity.fluor.term( unmixed, k, lib, e.resid )
    score <- log( e.fluor + 1e-12 ) + log( e.resid + 1e-12 )
    return( list( best = .first.within.tolerance( score ), numerator = numerator, unmixed = unmixed ) )
  }

  base.e.fluor <- as.vector( ( unmixed * unmixed ) %*% lib$w ) + 1e-6
  e.fluor <- -2 * k * ( ( unmixed * rep( lib$w, each = n ) ) %*% lib$v ) +
    k * k * rep( lib$c.fluor, each = n ) + base.e.fluor
  e.fluor <- pmax( e.fluor, 0 ) / base.e.fluor
  list( best = max.col( -( e.fluor * e.resid ), ties.method = "first" ),
        numerator = numerator, unmixed = unmixed )
}


# ---------------------------------------------------------------------------
# Unmixing
# ---------------------------------------------------------------------------

#' @title Per-Cell AF Unmixing on a Library
#'
#' @description
#' Chooses each event's AF spectrum, sets its abundance (clamped, or the
#' noise-aware posterior mean when `posterior` is given) and removes the
#' AF's in-span projection from the AF-free unmix (Frisch-Waugh-Lovell, as
#' `unmix.af.fwl()`). With an envelope, events with saturated detectors are
#' then refitted on their unsaturated detectors. `saturated` (events x
#' detectors, logical) replaces the envelope's ceiling test, for events that
#' were scaled before the call. With `return.variance` and the compiled
#' kernel, the kernel's variance of the negative at the mean AF is returned
#' too (from all detectors, before any refit).
#'
#' @return A list: `fluorophores`, `af`, `af.index`; `refit.rows`, the events
#'   refitted on their unsaturated detectors (when any); and `null.var`
#'   (events x fluorophores) when `return.variance` applies.
#'
#' @noRd
.per.cell.af <- function( raw, lib, posterior = NULL, log.ssc = NULL, handle.saturation = TRUE,
                          chunk.size = 50000L, fast = NULL, saturated = NULL, bend = NULL,
                          return.variance = FALSE ) {
  if ( !is.null( fast ) ) {
    out <- AutoSpectralRcpp::unmix.per.cell.af.fast( raw, lib, posterior, log.ssc, threads = fast$threads,
                                                     return.variance = return.variance )
    if ( !is.null( bend ) && !is.null( posterior ) )
      out$fluorophores <- .apply.af.bend( raw, out$fluorophores, out$af, out$af.index, lib, posterior, bend,
                                          fast )
    if ( handle.saturation && !is.null( lib$envelope ) && is.finite( lib$envelope$ceiling ) )
      out <- .refit.saturated( raw, lib, out, posterior, log.ssc, fast, saturated )
    return( out )
  }
  n <- nrow( raw )
  fluor.n <- nrow( lib$spectra )
  fluor <- matrix( 0, n, fluor.n, dimnames = list( NULL, rownames( lib$spectra ) ) )
  af <- numeric( n )
  idx <- integer( n )
  v.t <- t( lib$v )

  for ( start in seq.int( 1L, max( n, 1L ), by = as.integer( chunk.size ) ) ) {
    if ( n == 0L ) break
    rows <- start:min( start + as.integer( chunk.size ) - 1L, n )
    blk <- .assign.af.block( raw[ rows, , drop = FALSE ], lib )
    best <- blk$best
    k.raw <- blk$numerator[ cbind( seq_along( rows ), best ) ] / lib$k.denom[ best ]
    k <- if ( is.null( posterior ) ) pmax( k.raw, 0 ) else
      .af.posterior.abundance( posterior, k.raw, blk$unmixed, best, lib,
                               if ( is.null( log.ssc ) ) NULL else log.ssc[ rows ] )
    fluor[ rows, ] <- blk$unmixed - k * v.t[ best, , drop = FALSE ]
    af[ rows ] <- k
    idx[ rows ] <- best
  }

  if ( !is.null( bend ) && !is.null( posterior ) )
    fluor <- .apply.af.bend( raw, fluor, af, idx, lib, posterior, bend )
  out <- list( fluorophores = fluor, af = af, af.index = idx )
  if ( handle.saturation && !is.null( lib$envelope ) && is.finite( lib$envelope$ceiling ) )
    out <- .refit.saturated( raw, lib, out, posterior, log.ssc, saturated = saturated )
  out
}

# Whether every fluorophore can still be told apart from the detectors kept.
.fluorophores.identifiable <- function( spectra, keep, min.ratio = 1e-6 ) {
  if ( sum( keep ) < nrow( spectra ) + 2L ) return( FALSE )
  d <- svd( spectra[ , keep, drop = FALSE ], nu = 0, nv = 0 )$d
  d[ length( d ) ] > min.ratio * d[ 1 ]
}

#' @title Refit Events With Saturated Detectors
#'
#' @description
#' A saturated detector reads the ceiling, not the cell's signal, so it is
#' left out: events are grouped by which detectors are saturated and each
#' group is unmixed again on its other detectors, with the same envelope and
#' the noise of those detectors. A group that would leave a fluorophore
#' unidentifiable keeps its first result.
#'
#' @noRd
.refit.saturated <- function( raw, lib, out, posterior, log.ssc, fast = NULL, saturated = NULL ) {
  env <- lib$envelope
  if ( is.null( saturated ) ) saturated <- raw >= env$saturated.frac * env$ceiling
  any.sat <- which( rowSums( saturated ) > 0 )
  if ( !length( any.sat ) ) return( out )
  key <- apply( saturated[ any.sat, , drop = FALSE ], 1, function( s ) paste( which( s ), collapse = "," ) )
  for ( pattern in unique( key ) ) {
    keep <- !saturated[ any.sat[ match( pattern, key ) ], ]
    if ( !.fluorophores.identifiable( lib$spectra, keep ) ) next
    rows <- any.sat[ key == pattern ]
    sub <- .af.library( lib$spectra[ , keep, drop = FALSE ], lib$af[ , keep, drop = FALSE ], env )
    sub.post <- if ( is.null( posterior ) ) NULL else .af.posterior.subset( posterior, keep )
    res <- .per.cell.af( raw[ rows, keep, drop = FALSE ], sub, sub.post,
                         if ( is.null( log.ssc ) ) NULL else log.ssc[ rows ], handle.saturation = FALSE,
                         fast = fast )
    out$fluorophores[ rows, ] <- res$fluorophores
    out$af[ rows ] <- res$af
    out$af.index[ rows ] <- res$af.index
    out$refit.rows <- c( out$refit.rows, rows )
  }
  out
}
