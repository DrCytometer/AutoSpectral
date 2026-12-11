# af_prior.R

.AF.PRIOR.EVENTS      <- 20000L
.AF.PRIOR.SEED        <- 7L
.AF.PRIOR.MIN.EVENTS  <- 2000L
.AF.TAU2.FLOOR        <- 0.01
.AF.CHI2.1.MEDIAN     <- 0.45493642311957283
.AF.IRLS.EPS          <- 1e-3
.AF.CORE.ITERATIONS   <- 30L
.AF.MIXTURE.ITERATIONS <- 60L
.AF.SHRINKAGE.RANGE   <- c( 0.05, 1 )
.AF.TINY              <- 1e-300


#' @title Fit the AF Prior of a Sample
#'
#' @description
#' Fits, once per sample, what the noise-aware AF abundance of
#' `unmix.per.cell.af()` weighs each cell's own AF reading against.
#'
#' In plain terms: how much AF a cell has is read from the part of its
#' spectrum that no dye explains. For most cells that reading is good; for a
#' cell that is bright for a dye it is mostly that dye's photon noise. The
#' prior describes the AF cells of a given size (SSC) have in this sample,
#' so a noisy reading can be pulled towards it while a clean reading keeps
#' its own value. A second, broad component lets cells with clearly unusual
#' AF (dead cells, high-AF myeloid cells) keep it.
#'
#' The maths. For an event with chosen AF variant j:
#' \itemize{
#'   \item k_hat = r_j'y / D_j, not clamped (r_j the variant's out-of-span
#'     residual, D_j its floored squared norm).
#'   \item Its sampling variance s2 = sum_d r_jd^2 V_d(mu) / D_j^2, with V_d
#'     the noise model of the sample's particle class at mu = max(u, 0) S +
#'     k_typ a_j (u the AF-free unmix, k_typ the sample's median k_hat).
#'   \item s2 is multiplied by the choice shrinkage c: the robust variance
#'     of k_hat on the chosen variants over that on the library's mean
#'     spectrum, within 0.05 to 1. Choosing among many variants fits part of
#'     each event's noise, so its AF reading varies less than a fixed
#'     spectrum's would; c says how much.
#'   \item Prior: a core Normal(m, tau2), m = intercept + slope log SSC,
#'     fitted by median regression on residuals standardised by
#'     sqrt(tau2 + c s2), with tau2 set so the median standardised squared
#'     residual equals that of a normal (0.4549); and a broad
#'     Normal(m + delta, tau2_broad) of weight pi_broad, fitted by EM. Both
#'     truncated at 0.
#'   \item The reported AF is the posterior mean: per component,
#'     w = v / (v + c s2), mu_p = m + w (k_hat - m), sd_p = sqrt(w c s2),
#'     and the mean of the part above 0; the components weighted by prior
#'     weight x N(k_hat; m, v + c s2) x their posterior mass above 0.
#'     Always above 0, close to k_hat where the event's spectrum determines
#'     its AF.
#' }
#'
#' The prior is fitted on a seeded random subsample of the file (20,000
#' events, unsaturated only), read with `readFCS( rows = )`, so it never
#' depends on which events are unmixed. A sample with too few usable events
#' should use the prior of the unstained sample its AF profile was extracted
#' from (`fit.af.prior()` on that file, with the same AF profile).
#'
#' Simplifications of this version: the prior mean depends on log SSC only;
#' a sample unmixed with corrected spectra uses the prior fitted with the
#' base spectra.
#'
#' @param fcs.file Path to the sample's FCS file.
#' @param model An `autospectral.model` holding the spectra, the AF profile
#'   with its envelope, the spillover spread and the noise model.
#' @param af.profile Character, the AF profile the sample is unmixed with,
#'   or several combined (separated by `";"`). Default: the model's only
#'   profile.
#' @param asp The AutoSpectral parameter list (detector ceiling
#'   `asp$expr.data.max`, scatter parameters).
#' @param particle `"cells"` or `"beads"`, the noise class. Default: from
#'   the model's sample table when the file is listed there, otherwise from
#'   the file name.
#' @param n.events Integer, events in the subsample. Default `20000`.
#' @param seed Integer, seed of the subsample. Default `7`.
#' @param min.events Integer, fewest usable events. Default `2000`.
#' @param verbose Logical. Default `TRUE`.
#'
#' @return A list of class `autospectral.af.prior` (`intercept`, `slope`,
#'   `tau2`, `delta`, `tau2.broad`, `pi.broad`, `choice.shrinkage`,
#'   `k.typical`, `log.ssc.median`, `n.events`, `ssc.channel`, `particle`,
#'   `af.profile`, `source`, `file`, `inputs`) with a `built.from` record, or
#'   `NULL` with a warning when the file has fewer than `min.events` usable
#'   events. `inputs` fingerprints what the prior depends on (the file's size
#'   and time, the AF profile and its envelope, the spillover spread, the
#'   noise model of the particle class and the detector ceiling), so a stored
#'   prior can be checked before it is used again (`set.model.af.priors()`).
#'
#' @seealso [unmix.per.cell.af()], [set.model.af.priors()]
#'
#' @export

fit.af.prior <- function(
    fcs.file,
    model,
    af.profile = NULL,
    asp,
    particle   = NULL,
    n.events   = 20000L,
    seed       = 7L,
    min.events = 2000L,
    verbose    = TRUE
) {

  .check.model.class( model )
  if ( is.null( model$noise.model ) )
    stop( "The model holds no noise model. Run estimate.noise.model() and add it with set.model.part().",
          call. = FALSE )
  if ( !file.exists( fcs.file ) ) stop( "File not found: ", fcs.file, call. = FALSE )

  lib <- .model.af.library( model, af.profile, asp )
  if ( is.null( particle ) ) particle <- .sample.particle( model, fcs.file )
  particle <- match.arg( particle, c( "cells", "beads" ) )

  total <- as.numeric( readFCSheader( fcs.file, keyword = "$TOT" )[[ 1 ]] )
  header <- readFCS( fcs.file, return.keywords = FALSE, start.row = 1, end.row = 1 )
  ssc <- .ssc.channel( asp, colnames( header ) )
  rows <- .subsample.idx( total, n.events, seed )
  dat <- readFCS( fcs.file, rows = rows, columns = c( model$detectors, stats::na.omit( ssc ) ) )
  raw <- .model.raw( dat, model )

  ceiling <- if ( is.null( asp$expr.data.max ) ) Inf else asp$expr.data.max
  keep <- rowSums( raw >= .AF.SATURATED.FRAC * ceiling ) == 0
  if ( sum( keep ) < min.events ) {
    warning( basename( fcs.file ), ": ", sum( keep ), " usable events, fewer than ", min.events,
             "; no AF prior fitted. Use the prior of the AF profile's unstained sample.", call. = FALSE )
    return( NULL )
  }
  log.ssc <- if ( is.na( ssc ) ) rep( 0, sum( keep ) ) else log( pmax( dat[ keep, ssc ], 1 ) )

  noise <- .af.noise.arrays( model$noise.model, particle, model$detectors )
  fit <- .fit.af.prior.events( raw[ keep, , drop = FALSE ], log.ssc, lib, noise )

  prior <- c( fit, list(
    n.events    = sum( keep ),
    ssc.channel = ssc,
    particle    = particle,
    af.profile  = lib$profile.name,
    source      = basename( fcs.file ),
    file        = normalizePath( fcs.file ),
    inputs      = .af.prior.inputs( fcs.file, lib, noise, ceiling ) ) )
  class( prior ) <- "autospectral.af.prior"

  info <- file.info( fcs.file )
  attr( prior, "built.from" ) <- .built.from(
    model$spectra, step = "fit.af.prior()",
    settings = list(
      file        = basename( fcs.file ),
      file.size   = info$size,
      file.mtime  = format( info$mtime, "%Y-%m-%d %H:%M:%OS3" ),
      af.profile  = lib$profile.fingerprint,
      spread      = if ( is.null( lib$envelope$spread ) ) NULL else .object.fingerprint( lib$envelope$spread ),
      noise.model = .object.fingerprint( noise ),
      ssc         = ssc, ceiling = ceiling, n.events = n.events, seed = seed ) )

  if ( verbose )
    message( "\033[32m", sprintf( "AF prior for %s: %d events, typical AF %.1f, choice shrinkage %.2f",
                      basename( fcs.file ), prior$n.events, prior$k.typical, prior$choice.shrinkage ), "\033[0m" )
  prior
}


#' @export
print.autospectral.af.prior <- function( x, ... ) {
  cat( sprintf( "AF prior of %s (%s, AF profile %s, %d events)\n", x$source, x$particle, x$af.profile,
                x$n.events ) )
  cat( sprintf( "  core: mean %.1f %+.1f log SSC, variance %.4g\n", x$intercept, x$slope, x$tau2 ) )
  cat( sprintf( "  broad: shift %.1f, variance %.4g, weight %.3f\n", x$delta, x$tau2.broad, x$pi.broad ) )
  cat( sprintf( "  typical AF %.1f, choice shrinkage %.2f, SSC channel %s\n", x$k.typical,
                x$choice.shrinkage, x$ssc.channel ) )
  invisible( x )
}


#' @title Fit or Refresh the AF Priors Held in a Model
#'
#' @description
#' Makes sure the model holds a current AF prior (see `fit.af.prior()`) for
#' each file, fitting the ones that are missing or no longer match what they
#' were fitted from (the file, its AF profile and envelope, the spillover
#' spread or the noise model changed). Priors are held in the model's
#' `af.priors` part, keyed by file name.
#'
#' A file with too few usable events (for example a small sample, or one
#' that is mostly saturated) takes the prior of the unstained sample its AF
#' profile was extracted from, fitted with the same AF profile, as
#' Honeychrome does. That needs the unstained file's path, which
#' `get.af.spectra()` and `add.af.envelope()` store with the envelope. Without
#' either, the file has no prior and its AF abundance is clamped.
#'
#' @param model An `autospectral.model` with AF profiles, spillover spread
#'   and noise model.
#' @param asp The AutoSpectral parameter list.
#' @param files Character, FCS file paths. Default: every cell file in the
#'   model's sample table with a named AF profile (files set to `"auto"` are
#'   skipped until their profile is chosen; bead files and files without AF
#'   have no prior).
#' @param af.profile Character, the AF profile for `files` not listed in the
#'   sample table. Default: the model's only profile.
#' @param refit Logical, fit every prior again. Default `FALSE`.
#' @param verbose Logical. Default `TRUE`.
#'
#' @return The model with its `af.priors` part updated. Each entry is named by
#'   the file it is used for; an entry taken from the unstained sample keeps
#'   that sample in its `source`.
#'
#' @seealso [fit.af.prior()], [define.sample.table()]
#'
#' @export

set.model.af.priors <- function( model, asp, files = NULL, af.profile = NULL, refit = FALSE,
                                 verbose = TRUE ) {

  .check.model.class( model )
  s <- model$samples
  if ( is.null( files ) ) {
    if ( is.null( s ) )
      stop( "Give `files`, or add a sample table with set.model.samples().", call. = FALSE )
    use <- s$particle == "cells" & !is.na( s$af.profile ) & s$af.profile != "auto"
    if ( verbose && any( s$af.profile %in% "auto" ) )
      message( "\033[33m", sum( s$af.profile %in% "auto" ), " file(s) with AF profile \"auto\" skipped.", "\033[0m" )
    files <- s$file[ use ]
  }

  for ( f in files ) {
    hit <- if ( is.null( s ) ) NA else match( basename( f ), basename( s$file ) )
    profile <- if ( !is.na( hit ) ) s$af.profile[ hit ] else af.profile
    if ( !is.na( hit ) && ( is.na( profile ) || profile == "auto" ) ) next
    prior <- .model.af.prior( model, f, profile, asp, refit, verbose )
    model$af.priors[[ basename( f ) ]] <- prior
  }
  model
}

# The model's current prior for a file, fitted (or taken from the AF
# profile's unstained sample) when it is missing or stale; NULL when none
# can be had.
.model.af.prior <- function( model, fcs.file, af.profile, asp, refit = FALSE, verbose = TRUE ) {
  lib <- .model.af.library( model, af.profile, asp )
  key <- basename( fcs.file )
  stored <- model$af.priors[[ key ]]
  if ( !refit && .af.prior.current( stored, model, lib, asp ) ) return( stored )

  prior <- suppressWarnings( fit.af.prior( fcs.file, model, lib$profile.name, asp, verbose = verbose ) )
  if ( !is.null( prior ) ) return( prior )

  ref <- .af.reference.path( model, lib$profile.names )
  if ( is.na( ref ) ) {
    warning( key, ": too few usable events and the AF profile's unstained sample cannot be found; ",
             "its AF abundance will be clamped. Store the unstained sample's path with add.af.envelope().",
             call. = FALSE )
    return( NULL )
  }
  ref.stored <- model$af.priors[[ basename( ref ) ]]
  if ( !refit && .af.prior.current( ref.stored, model, lib, asp ) ) prior <- ref.stored else
    prior <- fit.af.prior( ref, model, lib$profile.name, asp, particle = "cells", verbose = verbose )
  if ( verbose && !is.null( prior ) )
    message( "\033[32m", key, ": too few usable events; using the AF prior of ", basename( ref ), ".", "\033[0m" )
  prior
}

# The unstained sample an AF library's prior and AF shape bend fall back on:
# that of the first of its profiles whose envelope records an unstained file
# found on this computer, else NA.
.af.reference.path <- function( model, profile.names ) {
  for ( p in profile.names ) {
    env <- attr( model$af.profiles[[ p ]], "af.envelope" )
    path <- env$unstained.path
    if ( !is.null( path ) && !is.na( path ) && file.exists( path ) ) return( path )
  }
  NA_character_
}

# Whether a stored prior still matches what it would be fitted from now.
.af.prior.current <- function( prior, model, lib, asp ) {
  if ( is.null( prior ) || !inherits( prior, "autospectral.af.prior" ) ) return( FALSE )
  stamp <- attr( prior, "built.from" )
  if ( is.null( stamp ) || !identical( stamp$spectra, model$fingerprint$spectra ) ) return( FALSE )
  if ( !identical( prior$af.profile, lib$profile.name ) || is.null( prior$file ) ||
       !file.exists( prior$file ) ) return( FALSE )
  noise <- .af.noise.arrays( model$noise.model, prior$particle, model$detectors )
  ceiling <- if ( is.null( asp$expr.data.max ) ) Inf else asp$expr.data.max
  identical( prior$inputs, .af.prior.inputs( prior$file, lib, noise, ceiling ) )
}

# Fingerprint of everything a prior depends on besides the spectra.
.af.prior.inputs <- function( fcs.file, lib, noise, ceiling ) {
  info <- file.info( fcs.file )
  .object.fingerprint( list(
    size    = info$size,
    mtime   = format( info$mtime, "%Y-%m-%d %H:%M:%OS3" ),
    profile = lib$profile.fingerprint,
    spread  = if ( is.null( lib$envelope$spread ) ) NULL else .object.fingerprint( lib$envelope$spread ),
    noise   = .object.fingerprint( noise ),
    ceiling = ceiling ) )
}


# ---------------------------------------------------------------------------
# Inputs
# ---------------------------------------------------------------------------

# The SSC area channel: the scatter parameter's SSC channel when the file has
# it, otherwise the first SSC*-A channel (so trigger channels such as -T are
# never used). NA when there is none.
.ssc.channel <- function( asp, columns ) {
  scatter <- read.scatter.parameter( asp )
  if ( length( scatter ) > 1L && scatter[ 2 ] %in% columns && grepl( "SSC", scatter[ 2 ] ) )
    return( scatter[ 2 ] )
  hit <- grep( "SSC.*-A$", columns, value = TRUE )
  if ( length( hit ) ) hit[ 1 ] else NA_character_
}

# A file's particle class: from the model's sample table when listed there,
# otherwise from its file name.
.sample.particle <- function( model, fcs.file ) {
  s <- model$samples
  if ( !is.null( s ) ) {
    hit <- match( basename( fcs.file ), basename( s$file ) )
    if ( !is.na( hit ) ) return( s$particle[ hit ] )
  }
  if ( .is.bead.name( fcs.file ) ) "beads" else "cells"
}

# Per-detector noise of a particle class: sigma0^2, g (= 1 / kappa) and c.
# A model fitted from bead controls alone has only the beads class, which
# cells use too.
.af.noise.arrays <- function( noise.model, particle, detectors ) {
  s0 <- noise.model$sigma0.sq
  bc <- noise.model$by.class
  if ( !is.null( bc ) ) {
    cls <- if ( particle %in% names( bc ) ) particle else names( bc )[ 1 ]
    s0 <- bc[[ cls ]]$read.var
  }
  g <- noise.model$g
  cc <- noise.model$c
  if ( is.null( cc ) ) cc <- 0
  if ( is.null( names( s0 ) ) ) names( s0 ) <- names( g )
  list( sigma0.sq = as.numeric( s0[ detectors ] ),
        g = as.numeric( g[ detectors ] ),
        c = if ( length( cc ) == 1L ) rep( as.numeric( cc ), length( detectors ) ) else
          as.numeric( cc[ detectors ] ) )
}

.check.af.prior <- function( prior, model, profile.fingerprint ) {
  if ( !inherits( prior, "autospectral.af.prior" ) )
    stop( "`af.prior` must come from fit.af.prior().", call. = FALSE )
  stamp <- attr( prior, "built.from" )
  if ( is.null( stamp ) || !identical( stamp$spectra, model$fingerprint$spectra ) )
    stop( "The AF prior was fitted with other spectra than the model's. Run fit.af.prior() again.",
          call. = FALSE )
  invisible( TRUE )
}


# ---------------------------------------------------------------------------
# Posterior
# ---------------------------------------------------------------------------

.af.posterior <- function( prior, model, particle ) {
  c( list( prior = prior ), .af.noise.arrays( model$noise.model, particle, model$detectors ) )
}

# The posterior on a subset of detectors (events with saturated detectors).
.af.posterior.subset <- function( posterior, keep ) {
  posterior$sigma0.sq <- posterior$sigma0.sq[ keep ]
  posterior$g <- posterior$g[ keep ]
  posterior$c <- posterior$c[ keep ]
  posterior
}

#' @title Sampling Variance of Each Event's AF Reading
#'
#' @description
#' sum_d r_d^2 V_d(mu) / D^2 on the chosen variant, with mu the event's
#' AF-free fitted signal plus the typical AF. Without a signal-squared term
#' the sum splits into a per-variant constant plus one product per event.
#'
#' @noRd
.af.variance <- function( u.pos, rows, lib, sigma0.sq, g, cc, k.typical ) {
  r2 <- lib$r^2
  k.typ <- max( as.numeric( k.typical ), 0 )
  if ( !any( cc != 0 ) ) {
    a <- colSums( r2 * sigma0.sq ) + k.typ * colSums( r2 * ( g * t( lib$af ) ) )
    W <- lib$spectra %*% ( g * r2 )
    total <- a[ rows ] + rowSums( u.pos * t( W )[ rows, , drop = FALSE ] )
  } else {
    n <- nrow( u.pos )
    signal <- pmax( u.pos %*% lib$spectra + k.typ * lib$af[ rows, , drop = FALSE ], 0 )
    var <- rep( sigma0.sq, each = n ) + signal * ( rep( g, each = n ) + rep( cc, each = n ) * signal )
    total <- rowSums( var * t( r2 )[ rows, , drop = FALSE ] )
  }
  pmax( total, .AF.TINY ) / lib$k.denom[ rows ]^2
}

#' @title Posterior Mean AF Under a Mixture Prior Truncated at Zero
#'
#' @description
#' Each component gives the posterior of a single normal prior; the
#' components are combined by prior weight x the likelihood of k_hat under
#' them x their posterior mass above 0, on the log scale. The mean of a
#' normal truncated at 0 uses the inverse Mills ratio, computed from log
#' densities so it stays accurate far into the tail.
#'
#' @noRd
.posterior.components <- function( k.hat, s2, means, variances, weights ) {
  n <- length( k.hat )
  log.mass <- matrix( 0, n, length( means ) )
  cond.mean <- matrix( 0, n, length( means ) )
  for ( i in seq_along( means ) ) {
    m <- means[[ i ]]
    tot <- variances[ i ] + s2
    w <- variances[ i ] / tot
    mu.p <- m + w * ( k.hat - m )
    sd.p <- sqrt( pmax( w * s2, .AF.TINY ) )
    a <- -mu.p / sd.p
    above <- stats::pnorm( a, lower.tail = FALSE, log.p = TRUE )
    log.mass[ , i ] <- log( max( weights[ i ], .AF.TINY ) ) - 0.5 * log( 2 * pi * tot ) -
      0.5 * ( k.hat - m )^2 / tot + above
    a.c <- pmax( a, -26 * sqrt( 2 ) )
    mills <- exp( stats::dnorm( a.c, log = TRUE ) - stats::pnorm( a.c, lower.tail = FALSE, log.p = TRUE ) )
    cond.mean[ , i ] <- mu.p + sd.p * mills
  }
  top <- apply( log.mass, 1, max )
  top[ !is.finite( top ) ] <- 0
  resp <- exp( log.mass - top )
  total <- rowSums( resp )
  ok <- total > 0
  resp[ ok, ] <- resp[ ok, , drop = FALSE ] / total[ ok ]
  resp[ !ok, ] <- 1 / ncol( resp )
  rowSums( resp * cond.mean )
}

.posterior.mixture <- function( k.hat, s2, log.ssc, prior ) {
  m <- prior$intercept + prior$slope * log.ssc
  .posterior.components( k.hat, s2, list( m, m + prior$delta ), c( prior$tau2, prior$tau2.broad ),
                         c( 1 - prior$pi.broad, prior$pi.broad ) )
}

# Posterior mean AF of events with unclamped readings k.hat on variants rows.
.af.posterior.abundance <- function( posterior, k.hat, unmixed, rows, lib, log.ssc ) {
  p <- posterior$prior
  s2 <- .af.variance( pmax( unmixed, 0 ), rows, lib, posterior$sigma0.sq, posterior$g, posterior$c,
                      p$k.typical ) * p$choice.shrinkage
  if ( is.null( log.ssc ) ) log.ssc <- rep( p$log.ssc.median, length( k.hat ) )
  .posterior.mixture( k.hat, s2, log.ssc, p )
}


# ---------------------------------------------------------------------------
# Fitting
# ---------------------------------------------------------------------------

.robust.sd <- function( x ) 1.4826 * stats::median( abs( x - stats::median( x ) ) )

# Every event's chosen variant, its unclamped AF reading on it (k.hat) and on
# the library's mean spectrum (k.mean), and the AF-free unmix. With several
# profiles, k.mean is read on the mean spectrum whose fit removes the most
# residual.
.af.estimates <- function( raw, lib, chunk.size = 50000L ) {
  n <- nrow( raw )
  best <- integer( n )
  k.hat <- numeric( n )
  k.mean <- numeric( n )
  u <- matrix( 0, n, nrow( lib$spectra ) )
  means <- if ( is.null( lib$envelope ) ) 1L else lib$envelope$mean.row
  for ( start in seq.int( 1L, n, by = as.integer( chunk.size ) ) ) {
    rows <- start:min( start + as.integer( chunk.size ) - 1L, n )
    blk <- .assign.af.block( raw[ rows, , drop = FALSE ], lib )
    m <- if ( length( means ) == 1L ) rep( means, length( rows ) ) else
      means[ max.col( blk$numerator[ , means, drop = FALSE ]^2 / rep( lib$r.dots[ means ], each = length( rows ) ),
                      ties.method = "first" ) ]
    idx <- cbind( seq_along( rows ), m )
    best[ rows ] <- blk$best
    k.hat[ rows ] <- blk$numerator[ cbind( seq_along( rows ), blk$best ) ] / lib$k.denom[ blk$best ]
    k.mean[ rows ] <- blk$numerator[ idx ] / lib$k.denom[ m ]
    u[ rows, ] <- blk$unmixed
  }
  list( best = best, k.hat = k.hat, k.mean = k.mean, u = u )
}

#' @title Cell-to-Cell AF Variance From the Middle of the Distribution
#'
#' @description
#' The tau2 at which the median of resid^2 / (tau2 + s2) equals the median
#' of a chi-square with one degree of freedom: the AF variance between cells
#' once each event's own noise is allowed for, set by the middle of the
#' distribution so tails do not inflate it. Bisection on a log scale.
#'
#' @noRd
.tau2.from.median <- function( resid, s2, floor ) {
  r2 <- resid * resid
  if ( stats::median( r2 / ( floor + s2 ) ) <= .AF.CHI2.1.MEDIAN ) return( floor )
  lo <- log( floor )
  hi <- log( max( stats::median( r2 ) / .AF.CHI2.1.MEDIAN, floor * 2 ) )
  while ( stats::median( r2 / ( exp( hi ) + s2 ) ) > .AF.CHI2.1.MEDIAN ) hi <- hi + log( 4 )
  for ( i in seq_len( 60L ) ) {
    mid <- 0.5 * ( lo + hi )
    if ( stats::median( r2 / ( exp( mid ) + s2 ) ) > .AF.CHI2.1.MEDIAN ) lo <- mid else hi <- mid
  }
  exp( 0.5 * ( lo + hi ) )
}

#' @title Core of the AF Prior
#'
#' @description
#' Prior mean linear in log SSC and the cell-to-cell variance tau2, both
#' resistant to tails: the mean by median regression of the standardised
#' residuals (iteratively reweighted least squares), tau2 from
#' `.tau2.from.median()`, updated in turn. Without SSC (log SSC constant)
#' only the intercept is fitted.
#'
#' @noRd
.fit.af.core <- function( k.hat, s2, log.ssc ) {
  with.slope <- stats::sd( log.ssc ) > 0
  design <- if ( with.slope ) cbind( 1, log.ssc ) else matrix( 1, length( k.hat ), 1 )
  coef <- if ( with.slope ) c( stats::median( k.hat ), 0 ) else stats::median( k.hat )
  floor <- .AF.TAU2.FLOOR * stats::median( s2 )
  tau2 <- floor
  for ( i in seq_len( .AF.CORE.ITERATIONS ) ) {
    resid <- k.hat - as.vector( design %*% coef )
    tau2 <- .tau2.from.median( resid, s2, floor )
    scale <- sqrt( tau2 + s2 )
    z <- abs( resid ) / scale
    sw <- sqrt( 1 / ( scale * scale * pmax( z, .AF.IRLS.EPS ) ) )
    coef <- qr.coef( qr( design * sw ), k.hat * sw )
  }
  list( intercept = coef[ 1 ], slope = if ( with.slope ) coef[ 2 ] else 0, tau2 = tau2 )
}

.log.normal <- function( x, var ) -0.5 * log( 2 * pi * var ) - 0.5 * x * x / var

#' @title Broad Component of the AF Prior
#'
#' @description
#' Mean m + delta, variance tau2_broad (at least 4 x tau2) and weight
#' pi_broad beside the core (kept as fitted), by EM on every event allowing
#' for its own noise s2.
#'
#' @noRd
.fit.af.mixture <- function( k.hat, s2, log.ssc, core ) {
  resid <- k.hat - ( core$intercept + core$slope * log.ssc )
  v1 <- core$tau2
  floor <- 4 * v1
  pi.b <- 0.05
  delta <- 0
  v2 <- max( 4 * .robust.sd( resid )^2, floor )
  for ( i in seq_len( .AF.MIXTURE.ITERATIONS ) ) {
    l1 <- log( 1 - pi.b ) + .log.normal( resid, v1 + s2 )
    l2 <- log( pi.b ) + .log.normal( resid - delta, v2 + s2 )
    r.b <- 1 / ( 1 + exp( pmin( pmax( l1 - l2, -700 ), 700 ) ) )
    w <- 1 / ( v2 + s2 )
    delta <- sum( r.b * w * resid ) / max( sum( r.b * w ), .AF.TINY )
    e <- resid - delta
    rw2 <- r.b * w * w
    v2 <- max( sum( rw2 * ( e * e - s2 ) ) / max( sum( rw2 ), .AF.TINY ), floor )
    pi.b <- min( max( mean( r.b ), 1e-4 ), 0.5 )
  }
  list( delta = delta, tau2.broad = v2, pi.broad = pi.b )
}

# A sample's AF prior from its unsaturated raw events and log SSC.
.fit.af.prior.events <- function( raw, log.ssc, lib, noise ) {
  est <- .af.estimates( raw, lib )
  k.typical <- max( stats::median( est$k.hat ), 0 )
  s2 <- .af.variance( pmax( est$u, 0 ), est$best, lib, noise$sigma0.sq, noise$g, noise$c, k.typical )
  shrink <- .robust.sd( est$k.hat )^2 / max( .robust.sd( est$k.mean )^2, 1e-12 )
  shrink <- min( max( shrink, .AF.SHRINKAGE.RANGE[ 1 ] ), .AF.SHRINKAGE.RANGE[ 2 ] )
  s2c <- shrink * s2
  core <- .fit.af.core( est$k.hat, s2c, log.ssc )
  mix <- .fit.af.mixture( est$k.hat, s2c, log.ssc, core )
  list( intercept = unname( core$intercept ), slope = unname( core$slope ), tau2 = core$tau2,
        delta = mix$delta, tau2.broad = mix$tau2.broad, pi.broad = mix$pi.broad,
        choice.shrinkage = shrink, k.typical = k.typical, log.ssc.median = stats::median( log.ssc ) )
}
