# unmix_m2pg.R

.M2PG.N.ITER          <- 2L
.M2PG.AF.WEIGHT.EVENTS <- 200000L
.M2PG.AF.WEIGHT.SEED  <- 0L
.M2PG.T2.FLOOR        <- 1e-12
.M2PG.DEFLATE.FLOOR   <- 1e-3
.M2PG.SATURATED.FRAC  <- 0.999
.M2PG.SATURATED.SHARE <- 1e-6

#' @title Noise-Weighted Unmixing With the Positivity Prior (M2pg)
#'
#' @description
#' Unmixes events by penalised generalised least squares under the
#' detector noise model: the unmixing of the `"noise"` pipeline.
#'
#' In plain terms: ordinary unmixing (OLS) trusts every detector equally.
#' M2pg lets each detector count according to how noisy it is expected to be
#' for that cell: a detector reading a bright signal carries a lot of photon
#' noise and counts less, a dim detector counts more. It also adds a mild
#' pull towards zero for a fluorophore whose value sits inside the spread of
#' its negative, the cells that are most likely truly negative, and reports
#' every fluorophore with its own pull removed again, so positive cells are
#' not shrunk and negatives are not biased. Each cell also gets its own AF
#' spectrum, as in `unmix.per.cell.af()`.
#'
#' The maths. For an event y (raw detectors) with fluorophore abundances x
#' and AF a_j with abundance k:
#' \itemize{
#'   \item Weights W = diag(1 / V(mu)), V_d(mu) = sigma0_d^2 + mu_d / kappa_d
#'     + c_d mu_d^2 from the noise model of the particle class, at the
#'     current fitted signal mu = max(x, 0) S + max(k, 0) a_j. A detector at
#'     the ceiling (`asp$expr.data.max`) gets 1e-6 of the event's median
#'     weight.
#'   \item Ridge per fluorophore lambda w_g / tau_g^2, w_g = erfc(max(x_g, 0)
#'     / sqrt(2 tau_g^2)) the positivity weight of the current estimate, and
#'     tau_g^2 the variance of the negative: with AF, the profile's envelope
#'     at the mean AF abundance plus the spillover spread at the mean-AF
#'     position (the settled spread when the model holds a current one, see
#'     `set.model.settled.spread()`); without AF, the noise fit's negative
#'     variance without AF plus the first-pass spillover spread at the OLS
#'     position.
#'   \item Solve (S W S' + R) x = S W y (with the AF column when the AF is
#'     solved), then report x_g / (1 - R_g N_gg), N_gg the g-th diagonal
#'     element of (S W S' + R)^-1: each fluorophore with its own ridge
#'     removed (Sherman-Morrison). Events whose AF comes out negative are
#'     solved without it.
#'   \item Two rounds, each with the weights and ridge of the previous one.
#' }
#'
#' The AF is set in one of two ways. With an AF prior (from
#' `fit.af.prior()`), each event's AF spectrum and its noise-aware abundance
#' come from `unmix.per.cell.af()` and are kept: the AF signal is taken out
#' of the event and counted in its signal for the weights, and only the
#' fluorophores are solved, so M2pg reports the same AF. Without a prior,
#' the AF spectrum is chosen by the positivity-weighted choice on events,
#' spectra and AF scaled by one weight per detector for the sample (1 / V
#' of the median raw signal), and its abundance is solved with the
#' fluorophores.
#'
#' **Data clamped at zero.** Some exports clamp negative values at zero
#' (Attune Xenith, Bigfoot), so the detectors' noise is truncated there and
#' the noise model does not describe it. `estimate.noise.model()` detects
#' this and stores weights for such data: Poisson weights with a floor, or
#' flat weights. With `noise.weights = "clamped"` M2pg uses those in place
#' of the noise model, with the positivity prior as usual but without the
#' settled spread, the AF shape bend or the variant terms. The noise-aware
#' AF abundance still uses the noise model.
#'
#' Simplifications of this version: one AF profile per call; above 200,000
#' events the median raw signal of the AF-choice weights comes from a seeded
#' random subsample drawn with R's generator (Honeychrome draws its own), so
#' those weights match Honeychrome only below that size.
#'
#' **AF shape bend.** With the AF fixed (an AF prior given) and a bend
#' learnt for the profile (`set.model.af.bend()`), M2pg is told how far each
#' high-AF event's AF spectrum may bend along the learnt shapes, and gives
#' less weight to whatever part of the event such a bend could explain,
#' instead of reporting it in the fluorophores that resemble AF. No bent
#' spectrum is estimated and the AF is unchanged. The maths: the bend's prior
#' variance T (see `learn.af.bend()`) is integrated out of the detector
#' covariance, V + E' T E, by the Woodbury identity. Events below the bend's
#' threshold, or with a detector at the ceiling, are solved as without it.
#'
#' **Spectral variant terms.** With `use.variants = TRUE` and terms learnt
#' for the model (`set.model.variant.terms()`), M2pg runs a second pass:
#' each event bright for a dye with a term is told how that dye's spectrum
#' may vary from cell to cell, along the term's shapes by an amount that
#' grows with the event's first-pass abundance, and gives less weight to
#' what such a variation could explain. The terms' prior variances are
#' stacked under the AF shape bend's and integrated out the same way. They
#' act only with the AF fixed (an AF prior given) or without AF.
#'
#' @param raw.data Numeric matrix of raw events, events x detectors. Columns
#'   are matched to the model's detectors by name; other columns are ignored,
#'   except the AF prior's SSC channel, which is read when present.
#' @param model An `autospectral.model` holding the spectra and the noise
#'   model, and for AF an AF profile; the spillover spread (with AF the
#'   settled spread when present) and (without AF) the noise fit's negative
#'   variances give the positivity prior.
#' @param asp The AutoSpectral parameter list; `asp$expr.data.max` is the
#'   detector ceiling.
#' @param af.profile Character, the AF profile in `model`, or several
#'   combined (separated by `";"`). Default: the model's only profile.
#' @param af.prior Optional `autospectral.af.prior` from `fit.af.prior()`:
#'   fixes each event's AF at its noise-aware abundance. Without it the AF
#'   is chosen and solved by M2pg.
#' @param log.ssc Optional numeric vector, log SSC per event, for the AF
#'   prior. Default: read from `raw.data` when it holds the prior's SSC
#'   channel.
#' @param particle `"cells"` (default) or `"beads"`: which noise class, and
#'   without AF which negative variances.
#' @param use.af Logical, unmix with AF. Default `TRUE` when the model holds
#'   an AF profile; `FALSE` for bead samples and samples without AF.
#' @param prior.lambda Numeric, strength of the positivity prior. Default
#'   `1`; `0` gives plain noise-weighted least squares.
#' @param use.rcpp Logical, run the per-cell AF and the M2pg rounds in
#'   AutoSpectralRcpp (OpenMP). Default `FALSE`. The results equal the R code
#'   to rounding; without a version of AutoSpectralRcpp that has them, the R
#'   code runs, with a warning.
#' @param threads Integer, OpenMP threads for `use.rcpp = TRUE`. Default
#'   `asp$worker.process.n` when set, otherwise `1`.
#' @param chunk.size Integer, events per block of the R code. Default
#'   `20000`.
#' @param af.shape.bend Logical, use the model's AF shape bend for the
#'   profile when the AF is fixed. Default `TRUE`; no effect when the model
#'   holds no bend for the profile.
#' @param use.variants Logical, run the second pass with the model's
#'   spectral variant terms. Default `FALSE`.
#' @param noise.weights `"noise.model"` (default): the noise model of the
#'   particle class. `"clamped"`: the noise fit's weights for data clamped
#'   at zero (`noise.model$clamped.weights`).
#'
#' @return Numeric matrix, events x fluorophores, with `"AF"` and
#'   `"AF Index"` (the row of the AF profile) when unmixed with AF.
#'
#' @seealso [unmix.per.cell.af()], [fit.af.prior()], [estimate.noise.model()]
#'
#' @export

unmix.m2pg <- function(
    raw.data,
    model,
    asp,
    af.profile   = NULL,
    af.prior     = NULL,
    log.ssc      = NULL,
    particle     = c( "cells", "beads" ),
    use.af       = TRUE,
    prior.lambda = 1,
    use.rcpp     = FALSE,
    threads      = NULL,
    chunk.size   = 20000L,
    af.shape.bend = TRUE,
    use.variants = FALSE,
    noise.weights = c( "noise.model", "clamped" )
) {

  .check.model.class( model )
  particle <- match.arg( particle )
  clamped <- match.arg( noise.weights ) == "clamped"
  if ( is.null( model$noise.model ) )
    stop( "The model holds no noise model. Fit one with estimate.noise.model() and add it with ",
          "set.model.part( model, \"noise.model\", noise.model ).", call. = FALSE )
  raw <- .model.raw( raw.data, model )
  spectra <- model$spectra
  noise <- if ( clamped ) .clamped.noise.arrays( model$noise.model, model$detectors ) else
    .af.noise.arrays( model$noise.model, particle, model$detectors )
  ceiling <- if ( is.null( asp$expr.data.max ) ) Inf else as.numeric( asp$expr.data.max )
  fast.af <- .per.cell.af.engine( use.rcpp, threads, asp )
  fast.m2pg <- .per.cell.af.engine( use.rcpp, threads, asp, fun = "unmix.m2pg.fast" )
  has.af <- isTRUE( use.af ) && length( model$af.profiles ) > 0L
  shapes <- NULL
  shape.var <- NULL

  if ( has.af ) {
    lib <- .model.af.library( model, af.profile, asp, positivity = TRUE, settled = !clamped )
    posterior <- NULL
    if ( !is.null( af.prior ) ) {
      .check.af.prior( af.prior, model, lib$profile.fingerprint )
      posterior <- .af.posterior( af.prior, model, particle )
      if ( is.null( log.ssc ) && !is.na( af.prior$ssc.channel ) &&
           af.prior$ssc.channel %in% colnames( raw.data ) )
        log.ssc <- log( pmax( as.numeric( raw.data[ , af.prior$ssc.channel ] ), 1 ) )
    }
    start <- .m2pg.af.start( raw, lib, noise, posterior, log.ssc, fast.af )
    tau2 <- if ( is.null( start$tau2 ) ) .m2pg.negative.variance.af( raw, lib ) else start$tau2
    af <- lib$af
    if ( isTRUE( af.shape.bend ) && start$fixed && !clamped ) {
      bend <- .model.af.bend( model, lib )
      shape.var <- .m2pg.bend.variance( bend, start$alpha, raw, ceiling )
      if ( !is.null( shape.var ) ) shapes <- bend$shapes
    }
  } else {
    nv <- .noise.null.variances( model$noise.model, spectra )
    nv <- if ( particle == "beads" && !is.null( nv$beads ) ) nv$beads else nv$cells
    spread <- if ( is.null( model$spread ) ) NULL else model$spread$spillover.spread
    start <- list( x = raw %*% t( solve.default( tcrossprod( spectra ), spectra ) ), alpha = numeric( nrow( raw ) ),
                   idx = integer( nrow( raw ) ), fixed = FALSE )
    tau2 <- .m2pg.negative.variance.no.af( start$x, nv, .spread.matrix( spread, rownames( spectra ) ) )
    af <- NULL
  }

  res <- .m2pg.rounds( raw, spectra, start, af, noise, tau2, prior.lambda, ceiling,
                       shapes = shapes, shape.var = shape.var, chunk.size = chunk.size, fast = fast.m2pg )

  if ( isTRUE( use.variants ) && clamped ) {
    warning( "use.variants: the variant terms are not used with the weights for clamped data.", call. = FALSE )
  } else if ( isTRUE( use.variants ) ) {
    vt <- .model.variant.terms( model )
    if ( is.null( vt ) ) {
      warning( "use.variants: the model holds no current variant terms; M2pg runs without them. ",
               "Learn them with set.model.variant.terms().", call. = FALSE )
    } else if ( has.af && !start$fixed ) {
      warning( "use.variants: the variant terms need each event's AF fixed; give an AF prior ",
               "(fit.af.prior()). M2pg runs without them.", call. = FALSE )
    } else {
      ev <- .variant.event.variances( vt, res$x, rownames( spectra ) )
      if ( !is.null( ev ) ) {
        res <- .m2pg.rounds( raw, spectra, start, af, noise, tau2, prior.lambda, ceiling,
                             shapes = if ( is.null( shapes ) ) ev$shapes else rbind( shapes, ev$shapes ),
                             shape.var = if ( is.null( shapes ) ) ev$var else cbind( shape.var, ev$var ),
                             chunk.size = chunk.size, fast = fast.m2pg )
      }
    }
  }

  out <- res$x
  colnames( out ) <- rownames( spectra )
  if ( has.af ) out <- cbind( out, AF = res$alpha, `AF Index` = start$idx )
  out
}


# ---------------------------------------------------------------------------
# Start and prior
# ---------------------------------------------------------------------------

#' @title Per-Detector Weights of the AF Choice
#'
#' @description
#' 1 / V(median raw signal) per detector for the sample. Above 200,000
#' events the median comes from a seeded random subsample of that size.
#'
#' @noRd
.m2pg.af.weights <- function( raw, noise ) {
  if ( nrow( raw ) > .M2PG.AF.WEIGHT.EVENTS ) {
    raw <- raw[ .subsample.idx( nrow( raw ), .M2PG.AF.WEIGHT.EVENTS, .M2PG.AF.WEIGHT.SEED ), , drop = FALSE ]
  }
  med <- matrix( pmax( apply( raw, 2, stats::median ), 0 ), nrow = 1L )
  1 / as.vector( .m2pg.noise.variance( med, noise ) )
}

# V(mu) per event and detector from the noise arrays: sigma0^2 + mu+ g + c mu+^2.
.m2pg.noise.variance <- function( mu, noise ) {
  mu.pos <- pmax( mu, 0 )
  n <- nrow( mu.pos )
  var <- mu.pos * rep( noise$g, each = n ) + rep( noise$sigma0.sq, each = n )
  if ( any( noise$c != 0 ) ) var <- var + mu.pos * mu.pos * rep( noise$c, each = n )
  pmax( var, .NOISE.TINY )
}

#' @title AF Start of M2pg
#'
#' @description
#' With a posterior: the noise-aware per-cell AF, kept fixed; the start of
#' the fluorophores is the OLS unmix of the event with that AF taken out.
#' Without: the positivity-weighted (or, without an envelope, joint L2)
#' choice on events, spectra and AF scaled by sqrt(w0) per detector, so the
#' AF spectrum is chosen in the geometry of a weighted fit; the abundances
#' keep their units. Events with detectors at the ceiling are refitted on
#' their other detectors, judged on the unscaled events.
#'
#' @return A list: `x` (events x fluorophores), `alpha`, `idx` (1-based),
#'   `fixed` and, with a posterior and the compiled kernel, `tau2`: the
#'   variance of the negative per event and fluorophore, as
#'   `.m2pg.negative.variance.af()` gives it.
#'
#' @noRd
.m2pg.af.start <- function( raw, lib, noise, posterior, log.ssc, fast ) {
  if ( !is.null( posterior ) ) {
    res <- .per.cell.af( raw, lib, posterior, log.ssc, TRUE, fast = fast, return.variance = !is.null( fast ) )
    # u - k v is ( y - k a ) U'; events refitted on their unsaturated
    # detectors start from all their detectors with the refit's AF
    x <- res$fluorophores
    rows <- res$refit.rows
    if ( length( rows ) )
      x[ rows, ] <- ( raw[ rows, , drop = FALSE ] -
                        res$af[ rows ] * lib$af[ res$af.index[ rows ], , drop = FALSE ] ) %*% t( lib$U )
    return( list( x = x, alpha = res$af, idx = res$af.index, fixed = TRUE, tau2 = res$null.var ) )
  }
  sw <- sqrt( pmax( .m2pg.af.weights( raw, noise ), 0 ) )
  n.f <- nrow( lib$spectra )
  s.w <- lib$spectra * rep( sw, each = n.f )
  a.w <- lib$af * rep( sw, each = nrow( lib$af ) )
  lib.w <- .af.library( s.w, a.w, lib$envelope )
  saturated <- if ( is.null( lib$envelope ) ) NULL else
    raw >= lib$envelope$saturated.frac * lib$envelope$ceiling
  res <- .per.cell.af( raw * rep( sw, each = nrow( raw ) ), lib.w, NULL, NULL, TRUE, fast = fast,
                       saturated = saturated )
  list( x = res$fluorophores, alpha = res$af, idx = res$af.index, fixed = FALSE )
}

# The weights for clamped data as noise arrays: sigma0^2 the stored read
# variance, g = 1 / counts per unit (0 for flat weights), no square term.
.clamped.noise.arrays <- function( noise.model, detectors ) {
  cw <- noise.model$clamped.weights$noise.model
  if ( is.null( cw ) )
    stop( "The model's noise fit holds no weights for clamped data. Fit it again with ",
          "estimate.noise.model().", call. = FALSE )
  cpu <- as.numeric( cw$counts.per.unit[ detectors ] )
  list( sigma0.sq = as.numeric( cw$read.var[ detectors ] ),
        g = ifelse( is.finite( cpu ) & cpu > 0, 1 / cpu, 0 ),
        c = numeric( length( detectors ) ) )
}

# Variance of the negative per event and fluorophore with AF: the
# envelope at the mean AF abundance plus the spread at the mean-AF position.
# NULL without an envelope (no prior).
.m2pg.negative.variance.af <- function( raw, lib ) {
  env <- lib$envelope
  if ( is.null( env ) ) return( NULL )
  mp <- .mean.af.position( raw, lib$spectra, lib$af )
  n <- nrow( raw )
  nv <- env$null.var
  k <- mp$k0
  var <- rep( nv[ 1, ], each = n ) + k * ( rep( nv[ 2, ], each = n ) + k * rep( nv[ 3, ], each = n ) )
  dim( var ) <- dim( mp$position )
  if ( !is.null( env$spread ) ) var <- var + pmax( mp$position, 0 ) %*% env$spread
  var
}

# Without AF: the noise fit's negative variance plus the spread at the OLS
# position. NULL without negative variances (no prior).
.m2pg.negative.variance.no.af <- function( position, null.var, spread ) {
  if ( is.null( null.var ) ) return( NULL )
  var <- matrix( rep( as.numeric( null.var ), each = nrow( position ) ), nrow( position ) )
  if ( !is.null( spread ) ) var <- var + pmax( position, 0 ) %*% spread
  var
}


# ---------------------------------------------------------------------------
# Penalised GLS rounds
# ---------------------------------------------------------------------------

#' @title The Penalised GLS Rounds of M2pg
#'
#' @description
#' From the start (`x`, `alpha`, `idx`, `fixed`), `n.iter` rounds of
#' penalised GLS with the weights and ridge of the previous round. With the
#' AF fixed the AF signal is subtracted and only the fluorophores are
#' solved; otherwise the AF column is solved with them. `shapes` (L x
#' detectors) and `shape.var` (events x L), used with the AF fixed or
#' without AF, integrate out shape terms along the shapes (see
#' `.pgls.event()`).
#'
#' @return A list: `x` (events x fluorophores) and `alpha`.
#'
#' @noRd
.m2pg.rounds <- function( raw, spectra, start, af, noise, tau2, lambda, ceiling, n.iter = .M2PG.N.ITER,
                          shapes = NULL, shape.var = NULL, chunk.size = 20000L, fast = NULL ) {
  has.af <- !is.null( af ) && any( start$idx > 0L )
  if ( is.null( tau2 ) ) lambda <- 0
  if ( !has.af ) start$fixed <- FALSE
  if ( !is.null( fast ) )
    return( AutoSpectralRcpp::unmix.m2pg.fast(
      raw, spectra, start$x, if ( has.af ) start$alpha else NULL, if ( has.af ) start$idx else NULL,
      if ( has.af ) af else NULL, noise, tau2, lambda, ceiling, start$fixed, n.iter,
      shapes, shape.var, threads = fast$threads ) )

  n <- nrow( raw )
  n.f <- nrow( spectra )
  outer.sq <- matrix( vapply( seq_len( ncol( spectra ) ), function( d ) as.vector( tcrossprod( spectra[ , d ] ) ),
                              numeric( n.f * n.f ) ), ncol = n.f * n.f, byrow = TRUE )
  x.out <- matrix( 0, n, n.f )
  a.out <- numeric( n )
  for ( lo in seq.int( 1L, max( n, 1L ), by = as.integer( chunk.size ) ) ) {
    if ( n == 0L ) break
    rows <- lo:min( lo + as.integer( chunk.size ) - 1L, n )
    y <- raw[ rows, , drop = FALSE ]
    x <- start$x[ rows, , drop = FALSE ]
    alpha <- if ( has.af ) start$alpha[ rows ] else numeric( length( rows ) )
    a.rows <- if ( has.af ) af[ start$idx[ rows ], , drop = FALSE ] else NULL
    t2 <- if ( lambda > 0 ) pmax( tau2[ rows, , drop = FALSE ], .M2PG.T2.FLOOR ) else NULL
    sv <- if ( is.null( shapes ) ) NULL else shape.var[ rows, , drop = FALSE ]
    for ( it in seq_len( max( 1L, as.integer( n.iter ) ) ) ) {
      mu <- pmax( x, 0 ) %*% spectra
      if ( !is.null( a.rows ) ) mu <- mu + pmax( alpha, 0 ) * a.rows
      w <- .m2pg.saturation.weights( 1 / .m2pg.noise.variance( mu, noise ), y, ceiling )
      pen <- if ( lambda > 0 ) lambda * .positivity.weight( x, t2 ) / t2 else NULL
      if ( start$fixed ) {
        sol <- .pgls.solve( y - alpha * a.rows, spectra, NULL, w, pen, outer.sq, shapes, sv, x )
        x <- sol$x
      } else {
        sol <- .pgls.solve( y, spectra, a.rows, w, pen, outer.sq,
                            if ( is.null( a.rows ) ) shapes else NULL, if ( is.null( a.rows ) ) sv else NULL,
                            x, alpha )
        x <- sol$x
        alpha <- sol$alpha
      }
      if ( !is.null( pen ) ) x <- x / pmax( 1 - pen * sol$inv.diag, .M2PG.DEFLATE.FLOOR )
    }
    x.out[ rows, ] <- x
    a.out[ rows ] <- alpha
  }
  list( x = x.out, alpha = a.out )
}

# Weights of detectors at the ceiling cut to 1e-6 of the event's median weight.
.m2pg.saturation.weights <- function( w, raw, ceiling ) {
  if ( !is.finite( ceiling ) || ceiling <= 0 ) return( w )
  sat <- raw >= .M2PG.SATURATED.FRAC * ceiling
  if ( !any( sat ) ) return( w )
  hit <- which( rowSums( sat ) > 0 )
  small <- .M2PG.SATURATED.SHARE * apply( w[ hit, , drop = FALSE ], 1, stats::median )
  sub <- w[ hit, , drop = FALSE ]
  sub[ sat[ hit, , drop = FALSE ] ] <- rep( small, times = ncol( sub ) )[ sat[ hit, , drop = FALSE ] ]
  w[ hit, ] <- sub
  w
}

#' @title Penalised GLS Solves of a Block of Events
#'
#' @description
#' Per event, the normal equations against the spectra (and the event's AF
#' row when given) with weights `w` and the ridge `pen` on the fluorophores.
#' S W S' is linear in w, so every event's block comes from one product of
#' the weights with the spectra's outer products. Events whose AF comes out
#' negative are solved again without the AF row. An event whose normal
#' matrix is not positive definite keeps its previous estimate.
#'
#' @return A list: `x`, `alpha` and `inv.diag` (the fluorophore diagonal of
#'   the inverse normal matrix).
#'
#' @noRd
.pgls.solve <- function( y, spectra, a.rows, w, pen, outer.sq, shapes, shape.var, x.prev,
                         alpha.prev = NULL ) {
  b <- nrow( y )
  n.f <- nrow( spectra )
  nss <- w %*% outer.sq
  rhs.f <- ( w * y ) %*% t( spectra )
  has.af <- !is.null( a.rows )
  if ( has.af ) {
    wa <- w * a.rows
    nsa <- wa %*% t( spectra )
    naa <- rowSums( wa * a.rows )
    rhs.a <- rowSums( wa * y )
  }
  x <- x.prev
  alpha <- if ( is.null( alpha.prev ) ) numeric( b ) else alpha.prev
  inv.diag <- matrix( 0, b, n.f )
  for ( i in seq_len( b ) ) {
    N <- matrix( nss[ i, ], n.f, n.f )
    rhs <- rhs.f[ i, ]
    if ( !has.af && !is.null( shapes ) ) {
      bent <- .shape.woodbury( N, rhs, w[ i, ], y[ i, ], spectra, shapes, shape.var[ i, ] )
      N <- bent$N
      rhs <- bent$rhs
    }
    p.i <- if ( is.null( pen ) ) NULL else pen[ i, ]
    sol <- if ( has.af )
      .pgls.event( N, rhs, p.i, nsa[ i, ], naa[ i ], rhs.a[ i ] ) else .pgls.event( N, rhs, p.i )
    if ( has.af && !is.null( sol ) && sol$theta[ n.f + 1L ] < 0 ) {
      sol <- .pgls.event( matrix( nss[ i, ], n.f, n.f ), rhs.f[ i, ], p.i )
      if ( !is.null( sol ) ) sol$theta <- c( sol$theta, 0 )
    }
    if ( is.null( sol ) ) next
    x[ i, ] <- sol$theta[ seq_len( n.f ) ]
    if ( has.af ) alpha[ i ] <- sol$theta[ n.f + 1L ]
    inv.diag[ i, ] <- sol$inv.diag
  }
  list( x = x, alpha = alpha, inv.diag = inv.diag )
}

#' @title One Event's Penalised Normal Equations
#'
#' @description
#' Adds the ridge and a tiny stabiliser (1e-12 x the mean fluorophore
#' diagonal) to the fluorophore block, appends the AF column when given and
#' solves by Cholesky.
#'
#' @return A list (`theta`, `inv.diag`), or `NULL` when the matrix is not
#'   positive definite.
#'
#' @noRd
.pgls.event <- function( N, rhs, pen, nsa = NULL, naa = NULL, rhs.a = NULL ) {
  n.f <- nrow( N )
  if ( !is.null( pen ) ) diag( N ) <- diag( N ) + pen
  diag( N ) <- diag( N ) + 1e-12 * sum( diag( N ) ) / n.f
  if ( !is.null( nsa ) ) {
    N <- rbind( cbind( N, nsa ), c( nsa, naa ) )
    rhs <- c( rhs, rhs.a )
  }
  ch <- tryCatch( chol.default( N ), error = function( e ) NULL )
  if ( is.null( ch ) ) return( NULL )
  inv <- chol2inv( ch )
  list( theta = as.vector( inv %*% rhs ), inv.diag = diag( inv )[ seq_len( n.f ) ] )
}

#' @title Shape Terms Integrated Out of One Event's Normal Equations
#'
#' @description
#' In plain terms: the event's spectrum may differ from the reference along
#' a few known shapes (the AF shape bend, a dye's spectral variability), by
#' an amount with a known spread. Allowing for that gives less weight to
#' whatever part of the event a change of shape could explain.
#'
#' The maths: with the shape amounts c ~ Normal(0, T), T = diag(shape.var),
#' the detector covariance is V + E' T E, whose inverse is W - W E' M^-1 E W
#' with M = E W E' + T^-1 (Woodbury identity). The normal equations become
#' S W S' - (S W E') M^-1 (E W S') and S W y - (S W E') M^-1 E W y. Only
#' the shapes with a positive, finite variance for the event take part; an
#' event with none is unchanged.
#'
#' @noRd
.shape.woodbury <- function( N, rhs, w, y, spectra, shapes, shape.var ) {
  act <- which( shape.var > 0 & is.finite( shape.var ) )
  if ( !length( act ) ) return( list( N = N, rhs = rhs ) )
  E <- shapes[ act, , drop = FALSE ]
  ew <- E * rep( w, each = nrow( E ) )
  M <- tcrossprod( ew, E )
  diag( M ) <- diag( M ) + 1 / shape.var[ act ]
  ch <- tryCatch( chol.default( M ), error = function( e ) NULL )
  if ( is.null( ch ) ) return( list( N = N, rhs = rhs ) )
  swe <- spectra %*% t( ew )
  z <- backsolve( ch, forwardsolve( t( ch ), t( swe ) ) )
  ewr <- backsolve( ch, forwardsolve( t( ch ), as.vector( ew %*% y ) ) )
  list( N = N - swe %*% z, rhs = rhs - as.vector( swe %*% ewr ) )
}
