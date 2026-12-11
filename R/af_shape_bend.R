# af_shape_bend.R
#
# The AF shape bend: lets the AF spectrum of high-AF cells bend a little along
# learnt shapes, in the per-cell AF and in M2pg of the "noise" pipeline.
#
# Simplifications of this version (as in Honeychrome): one bend per AF
# profile, learnt on the unstained sample the profile was extracted from and
# used for every sample unmixed with it; the bend size is the learnt one and
# the ramp runs from the 70th to the 90th AF percentile, not chosen per
# sample; the bend acts only with the noise-aware AF abundance; events whose
# saturated detectors are refitted keep the unbent result of the refit, and
# M2pg does not bend events with a detector at the ceiling.

.BEND.LEARN.EVENTS     <- 50000L
.BEND.LEARN.SEED       <- 11L
.BEND.N.SHAPES         <- 3L
.BEND.SHAPE.QUANTILE   <- 0.90
.BEND.MIN.PARTICIPATION <- 4
.BEND.LIBRARY.SV.FLOOR <- 1e-6
.BEND.MIN.OUTSIDE      <- 1e-3
.BEND.BIN.EDGES        <- c( 0, 50, 80, 90, 95, 99, 100 ) / 100
.BEND.MIN.BIN.EVENTS   <- 20L
.BEND.FROM.QUANTILE    <- 0.70
.BEND.FULL.QUANTILE    <- 0.90
.BEND.POSITIVE.SD      <- 2
.BEND.ROBUST.Z         <- 4
.BEND.ROBUST.PASSES    <- 2L
.BEND.CHI2.1.MEDIAN    <- 0.45493642311957283
.BEND.TINY             <- 1e-300
.BEND.FIXED            <- 1e30

#' @title Learn the AF Shape Bend of an AF Profile
#'
#' @description
#' Learns, on the unstained sample an AF profile was extracted from, how the
#' AF spectrum of high-AF cells may bend away from the profile's spectra.
#' `unmix.per.cell.af()` and `unmix.m2pg()` use it with the noise-aware AF
#' abundance (`af.shape.bend = TRUE`).
#'
#' In plain terms: per-cell AF gives each cell the closest AF spectrum in the
#' profile, scaled to the cell. In cells with a lot of AF (lung and liver
#' macrophages, dead cells, the high-AF tail of most tissues) the real AF
#' spectrum still differs a little from every profile spectrum, and at high
#' AF a small difference in shape leaves a large error in the fluorophores
#' whose spectra resemble AF (BUV395, BUV496, BV421, BV510 and their
#' neighbours), so their spread widens with AF. The bend lets each high-AF
#' cell's AF change shape along a few shapes learnt here, by about as much
#' as AF of that brightness varies in this sample, and no more. Cells below
#' the sample's 70th AF percentile are not bent at all; from there to the
#' 90th percentile the bend allowed grows gradually to its full size. The AF
#' abundance and AF Index never change.
#'
#' The maths. On a seeded subsample of unsaturated events (50,000) unmixed
#' with the sample's noise-aware per-cell AF, each event has a variant a_j,
#' AF k, leftover d = y - k a_j, fluorophores u and fitted signal mu = k a_j +
#' max(u, 0) S; V(mu) = sigma0^2 + g mu + c mu^2 is the noise model.
#' \itemize{
#'   \item Shapes E (unit rows): the profile's principal directions (singular
#'     values above 1e-6 of the largest), then the principal directions of
#'     the noise-scaled leftover of the top 10% AF events with each event's
#'     own variant direction removed; each orthogonalised against those kept
#'     and kept only if it spreads over at least 4 detectors (1 / sum e^4)
#'     and leaves every variant at least 1e-3 outside the shapes' span; up to
#'     3 from each source.
#'   \item Bend size by AF: each event's unpenalised bend c_hat is the least
#'     squares fit of d on its unit variant and E, with noise variance n under
#'     V(mu). In AF percentile bins (0, 50, 80, 90, 95, 99, 100), sigma_l^2 =
#'     median(c_hat_l^2 / k^2) / 0.4549 - median(n_l / k^2), floored at 0.
#'   \item Threshold and full bend at the 70th and 90th percentiles of k.
#' }
#'
#' @param fcs.file Path of the AF profile's unstained FCS file.
#' @param model An `autospectral.model` with the AF profile and the noise
#'   model.
#' @param af.profile Character, the AF profile, or several combined
#'   (separated by `";"`). Default: the model's only profile.
#' @param asp The AutoSpectral parameter list (`asp$expr.data.max`, the
#'   scatter parameter for SSC).
#' @param af.prior Optional `autospectral.af.prior` of `fcs.file`. Default:
#'   the model's stored prior for the file, fitted when missing or stale.
#' @param n.events Integer, events in the seeded subsample. Default `50000`.
#' @param seed Integer, seed of the subsample. Default `11`.
#' @param verbose Logical. Default `TRUE`.
#'
#' @return An `autospectral.af.bend`: `shapes` (shapes x detectors),
#'   `log.k` and `sigma2` (per AF bin), `from.k`, `full.k`, and what it was
#'   learnt from. A bend with no shapes changes nothing.
#'
#' @seealso [set.model.af.bend()], [unmix.per.cell.af()], [unmix.m2pg()]
#'
#' @export

learn.af.bend <- function(
    fcs.file,
    model,
    af.profile = NULL,
    asp,
    af.prior   = NULL,
    n.events   = .BEND.LEARN.EVENTS,
    seed       = .BEND.LEARN.SEED,
    verbose    = TRUE
) {

  .check.model.class( model )
  if ( !file.exists( fcs.file ) ) stop( "File not found: ", fcs.file, call. = FALSE )
  lib <- .model.af.library( model, af.profile, asp )
  if ( is.null( af.prior ) ) af.prior <- .model.af.prior( model, fcs.file, lib$profile.name, asp,
                                                         verbose = verbose )
  if ( is.null( af.prior ) )
    stop( "No AF prior could be fitted for ", basename( fcs.file ), "; the AF shape bend needs one.",
          call. = FALSE )
  .check.af.prior( af.prior, model, lib$profile.fingerprint )

  total <- as.numeric( readFCSheader( fcs.file, keyword = "$TOT" )[[ 1 ]] )
  header <- readFCS( fcs.file, return.keywords = FALSE, start.row = 1, end.row = 1 )
  ssc <- .ssc.channel( asp, colnames( header ) )
  dat <- readFCS( fcs.file, rows = .subsample.idx( total, n.events, seed ),
                  columns = c( model$detectors, stats::na.omit( ssc ) ) )
  raw <- .model.raw( dat, model )
  ceiling <- if ( is.null( asp$expr.data.max ) ) Inf else asp$expr.data.max
  keep <- rowSums( raw >= .AF.SATURATED.FRAC * ceiling ) == 0
  log.ssc <- if ( is.na( ssc ) ) NULL else log( pmax( dat[ keep, ssc ], 1 ) )

  posterior <- .af.posterior( af.prior, model, af.prior$particle )
  bend <- .learn.af.bend.events( raw[ keep, , drop = FALSE ], log.ssc, lib, posterior )
  noise <- .af.noise.arrays( model$noise.model, af.prior$particle, model$detectors )
  bend <- c( bend, list(
    n.events            = sum( keep ),
    source              = basename( fcs.file ),
    file                = normalizePath( fcs.file ),
    af.profile          = lib$profile.name,
    profile.fingerprint = lib$profile.fingerprint,
    inputs              = .af.prior.inputs( fcs.file, lib, noise, ceiling ) ) )
  class( bend ) <- "autospectral.af.bend"
  attr( bend, "built.from" ) <- .built.from(
    model$spectra, step = "learn.af.bend()",
    settings = list( file = basename( fcs.file ), af.profile = lib$profile.fingerprint,
                     n.events = n.events, seed = seed ) )
  if ( verbose )
    message( "\033[32m", sprintf( "AF shape bend for %s from %s: %d shape(s), from AF %.1f, full from AF %.1f",
                      lib$profile.name, basename( fcs.file ), nrow( bend$shapes ), bend$from.k,
                      bend$full.k ), "\033[0m" )
  bend
}

#' @export
print.autospectral.af.bend <- function( x, ... ) {
  cat( "AF shape bend of profile", x$af.profile, "learnt on", x$source, "\n" )
  cat( sprintf( "  %d shape(s), %d AF bin(s); bends from AF %.1f, fully from AF %.1f; %d events\n",
                nrow( x$shapes ), length( x$log.k ), x$from.k, x$full.k, x$n.events ) )
  invisible( x )
}


#' @title Learn and Store the AF Shape Bends of a Model
#'
#' @description
#' Learns the AF shape bend of each AF profile in the model (or of the ones
#' named) on the unstained sample its envelope records, with that sample's
#' AF prior, and stores them in the model's `af.bend` part, keyed by profile.
#' A combination of profiles that a sample of the model's sample table is
#' given (separated by `";"`) has a bend of its own, learnt with the combined
#' library on the unstained sample of the first of its profiles that records
#' one, as Honeychrome does. A stored bend is kept while its profile, the
#' unstained file, the spread and the noise model are unchanged. See
#' `learn.af.bend()`.
#'
#' @param model An `autospectral.model`.
#' @param asp The AutoSpectral parameter list.
#' @param af.profile Optional character, the profiles (or combinations,
#'   separated by `";"`) to learn. Default: every profile and every
#'   combination in the sample table.
#' @param refit Logical, learn every bend again. Default `FALSE`.
#' @param verbose Logical. Default `TRUE`.
#'
#' @return The model with its `af.bend` part updated.
#'
#' @seealso [learn.af.bend()]
#'
#' @export

set.model.af.bend <- function( model, asp, af.profile = NULL, refit = FALSE, verbose = TRUE ) {

  .check.model.class( model )
  profiles <- if ( is.null( af.profile ) ) c( names( model$af.profiles ), .af.profile.combinations( model ) ) else
    unique( vapply( af.profile, function( p ) paste( .af.profile.names( p ), collapse = ";" ), character( 1 ) ) )
  if ( !length( profiles ) ) stop( "The model holds no AF profile.", call. = FALSE )
  bends <- if ( is.null( model$af.bend ) ) list() else unclass( model$af.bend )
  attr( bends, "built.from" ) <- NULL

  for ( p in profiles ) {
    path <- .af.reference.path( model, .af.profile.names( p ) )
    if ( is.na( path ) ) {
      warning( "AF profile ", p, ": its unstained sample cannot be found, so no AF shape bend is learnt. ",
               "Store the path with add.af.envelope().", call. = FALSE )
      next
    }
    lib <- .model.af.library( model, p, asp )
    if ( !refit && .af.bend.current( bends[[ p ]], model, lib, asp ) ) next
    bends[[ p ]] <- learn.af.bend( path, model, p, asp, verbose = verbose )
  }

  class( bends ) <- "autospectral.af.bends"
  attr( bends, "built.from" ) <- .built.from( model$spectra, step = "set.model.af.bend()" )
  set.model.part( model, "af.bend", bends )
}

# The combinations of several AF profiles the model's sample table gives its
# cell files, each as its ";"-separated name.
.af.profile.combinations <- function( model ) {
  s <- model$samples
  if ( is.null( s ) || !nrow( s ) ) return( character( 0 ) )
  sets <- lapply( s$af.profile[ s$particle == "cells" & !is.na( s$af.profile ) ], .af.profile.names )
  sets <- sets[ lengths( sets ) > 1L & vapply( sets, function( x ) all( x %in% names( model$af.profiles ) ), logical( 1 ) ) ]
  unique( vapply( sets, paste, character( 1 ), collapse = ";" ) )
}

# Learns the AF shape bends of the profile combinations of the model's sample
# table that the model holds no current bend for (before a folder is
# unmixed, once the sample table is set). A combination whose bend cannot be
# learnt is unmixed without one, with a warning.
.learn.combination.bends <- function( model, asp, verbose = TRUE ) {
  combos <- .af.profile.combinations( model )
  if ( !length( combos ) ) return( model )
  tryCatch( set.model.af.bend( model, asp, af.profile = combos, verbose = verbose ), error = function( e ) {
    warning( "The AF shape bends of the AF profile combinations could not be learnt (", conditionMessage( e ),
             "); those samples are unmixed without one.", call. = FALSE )
    model } )
}

# Whether a stored bend still matches its profile, file, spread and noise model.
.af.bend.current <- function( bend, model, lib, asp ) {
  if ( is.null( bend ) || !inherits( bend, "autospectral.af.bend" ) ) return( FALSE )
  stamp <- attr( bend, "built.from" )
  if ( is.null( stamp ) || !identical( stamp$spectra, model$fingerprint$spectra ) ) return( FALSE )
  if ( !identical( bend$profile.fingerprint, lib$profile.fingerprint ) || is.null( bend$file ) ||
       !file.exists( bend$file ) ) return( FALSE )
  prior <- model$af.priors[[ basename( bend$file ) ]]
  particle <- if ( is.null( prior ) ) "cells" else prior$particle
  noise <- .af.noise.arrays( model$noise.model, particle, model$detectors )
  ceiling <- if ( is.null( asp$expr.data.max ) ) Inf else asp$expr.data.max
  identical( bend$inputs, .af.prior.inputs( bend$file, lib, noise, ceiling ) )
}

# The model's bend for an AF library, or NULL (none stored, stale or empty).
.model.af.bend <- function( model, lib ) {
  bend <- model$af.bend[[ lib$profile.name ]]
  if ( is.null( bend ) ) return( NULL )
  stamp <- attr( bend, "built.from" )
  if ( !identical( bend$profile.fingerprint, lib$profile.fingerprint ) || is.null( stamp ) ||
       !identical( stamp$spectra, model$fingerprint$spectra ) ) {
    warning( "The AF shape bend of profile ", lib$profile.name, " was learnt with another profile or ",
             "other spectra; it is not used. Run set.model.af.bend() again.", call. = FALSE )
    return( NULL )
  }
  if ( !.af.bend.active( bend, ncol( lib$spectra ) ) ) return( NULL )
  bend
}

.af.bend.active <- function( bend, n.det ) {
  !is.null( bend ) && nrow( bend$shapes ) > 0L && length( bend$log.k ) > 0L && is.finite( bend$from.k ) &&
    ncol( bend$shapes ) == n.det
}


# ---------------------------------------------------------------------------
# Learning
# ---------------------------------------------------------------------------

.bend.noise.var <- function( mu, noise ) {
  mu <- pmax( mu, 0 )
  n <- nrow( mu )
  rep( noise$sigma0.sq, each = n ) + mu * ( rep( noise$g, each = n ) + rep( noise$c, each = n ) * mu )
}

.unit.rows <- function( rows ) rows / pmax( sqrt( rowSums( rows * rows ) ), .BEND.TINY )

# The bend of a library learnt on unsaturated raw events, unmixed with the
# sample's noise-aware posterior. A bend with no shapes when there are too
# few events with AF or no shape qualifies.
.learn.af.bend.events <- function( raw, log.ssc, lib, posterior ) {
  n.det <- ncol( raw )
  empty <- list( shapes = matrix( 0, 0, n.det ), log.k = numeric( 0 ), sigma2 = matrix( 0, 0, 0 ),
                 from.k = Inf, full.k = Inf )
  res <- .per.cell.af( raw, lib, posterior, log.ssc, handle.saturation = FALSE )
  k <- res$af
  j <- res$af.index
  pos <- k > 0
  if ( sum( pos ) < .BEND.MIN.BIN.EVENTS * ( length( .BEND.BIN.EDGES ) - 1L ) ) return( empty )
  a <- k * lib$af[ j, , drop = FALSE ]
  d <- raw - a
  mu <- a + pmax( res$fluorophores, 0 ) %*% lib$spectra
  shapes <- .bend.shapes( d, k, j, mu, lib$af, posterior )
  if ( !nrow( shapes ) ) return( empty )
  rd <- .bend.readings( d, j, mu, lib$af, shapes, posterior )
  sk <- .bend.sigma.by.k( k, rd$c.hat, rd$noise.part )
  if ( !length( sk$log.k ) ) return( empty )
  list( shapes = shapes, log.k = sk$log.k, sigma2 = sk$sigma2,
        from.k = unname( stats::quantile( k[ pos ], .BEND.FROM.QUANTILE ) ),
        full.k = unname( stats::quantile( k[ pos ], .BEND.FULL.QUANTILE ) ) )
}

#' @title Shapes of the AF Shape Bend
#'
#' @description
#' The library's principal directions, then those of the noise-scaled
#' leftover of the top 10% AF events (each event's own variant direction
#' removed), each orthogonalised against those kept, spread over enough
#' detectors and leaving every variant outside the shapes' span.
#'
#' @noRd
.bend.shapes <- function( d, k, j, mu, af, noise ) {
  n.det <- ncol( af )
  lib.dirs <- matrix( 0, 0, n.det )
  if ( nrow( af ) > 1L ) {
    sv <- svd( sweep( af, 2, colMeans( af ) ) )
    lib.dirs <- t( sv$v )[ sv$d > .BEND.LIBRARY.SV.FLOOR * max( sv$d[ 1 ], .BEND.TINY ), , drop = FALSE ]
  }
  top <- k >= stats::quantile( k[ k > 0 ], .BEND.SHAPE.QUANTILE )
  a <- .unit.rows( af )[ j[ top ], , drop = FALSE ]
  dt <- d[ top, , drop = FALSE ]
  left <- dt - rowSums( dt * a ) * a
  sd <- sqrt( as.vector( .bend.noise.var( matrix( apply( mu[ top, , drop = FALSE ], 2, stats::median ), 1L ),
                                          noise ) ) )
  vt <- t( svd( left / rep( sd, each = nrow( left ) ), nu = 0 )$v )
  res.dirs <- .unit.rows( vt * rep( sd, each = nrow( vt ) ) )

  outside <- .unit.rows( af )
  kept <- list()
  for ( candidates in list( .unit.rows( lib.dirs ), res.dirs ) ) {
    taken <- 0L
    for ( i in seq_len( nrow( candidates ) ) ) {
      if ( taken == .BEND.N.SHAPES ) break
      v <- candidates[ i, ]
      for ( q in kept ) v <- v - sum( v * q ) * q
      nv <- sqrt( sum( v * v ) )
      if ( nv < 1e-6 ) next
      v <- v / nv
      if ( 1 / max( sum( v^4 ), .BEND.TINY ) < .BEND.MIN.PARTICIPATION ) next
      moved <- outside - outer( as.vector( outside %*% v ), v )
      if ( min( sqrt( rowSums( moved * moved ) ) ) < .BEND.MIN.OUTSIDE ) next
      outside <- moved
      kept[[ length( kept ) + 1L ]] <- v
      taken <- taken + 1L
    }
  }
  matrix( unlist( kept ), ncol = n.det, byrow = TRUE )
}

# Moore-Penrose inverse by SVD, cutting singular values below max(dim) x eps
# x the largest.
.pinv <- function( x ) {
  s <- svd( x )
  keep <- s$d > max( dim( x ) ) * .Machine$double.eps * max( s$d )
  s$v[ , keep, drop = FALSE ] %*% ( t( s$u[ , keep, drop = FALSE ] ) / s$d[ keep ] )
}

# Each event's unpenalised bend along the shapes (its unit variant fitted
# alongside) and that bend's noise variance under V(mu).
.bend.readings <- function( d, j, mu, af, shapes, noise ) {
  n.l <- nrow( shapes )
  c.hat <- matrix( 0, nrow( d ), n.l )
  noise.part <- c.hat
  var <- .bend.noise.var( mu, noise )
  a <- .unit.rows( af )
  for ( v in sort( unique( j ) ) ) {
    rows <- which( j == v )
    sol <- .pinv( t( rbind( a[ v, ], shapes ) ) )[ -1L, , drop = FALSE ]
    c.hat[ rows, ] <- d[ rows, , drop = FALSE ] %*% t( sol )
    noise.part[ rows, ] <- var[ rows, , drop = FALSE ] %*% t( sol * sol )
  }
  list( c.hat = c.hat, noise.part = noise.part )
}

# Median log AF and the shape variance per unit AF squared in each AF
# percentile bin, bins with fewer than 20 events left out.
.bend.sigma.by.k <- function( k, c.hat, noise.part ) {
  pos <- k > 0
  edges <- stats::quantile( k[ pos ], .BEND.BIN.EDGES, names = FALSE )
  log.k <- numeric( 0 )
  sigma2 <- NULL
  for ( b in seq_len( length( edges ) - 1L ) ) {
    sel <- pos & k >= edges[ b ] & k <= edges[ b + 1L ]
    if ( sum( sel ) < .BEND.MIN.BIN.EVENTS ) next
    k2 <- k[ sel ]^2
    s2 <- apply( c.hat[ sel, , drop = FALSE ]^2 / k2, 2, stats::median ) / .BEND.CHI2.1.MEDIAN -
      apply( noise.part[ sel, , drop = FALSE ] / k2, 2, stats::median )
    log.k <- c( log.k, stats::median( log( k[ sel ] ) ) )
    sigma2 <- rbind( sigma2, pmax( s2, 0 ) )
  }
  list( log.k = log.k, sigma2 = if ( is.null( sigma2 ) ) matrix( 0, 0, ncol( c.hat ) ) else unname( sigma2 ) )
}


# ---------------------------------------------------------------------------
# Applying
# ---------------------------------------------------------------------------

# 0 at AF lo, 1 at AF hi and above, linear in log AF between.
.bend.ramp <- function( k, lo, hi ) {
  span <- max( log( max( hi, .BEND.TINY ) ) - log( max( lo, .BEND.TINY ) ), 1e-12 )
  pmin( pmax( ( log( pmax( k, .BEND.TINY ) ) - log( max( lo, .BEND.TINY ) ) ) / span, 0 ), 1 )
}

#' @title Prior Variance of Each Event's AF Shape Bend
#'
#' @description
#' (r(k) k sigma_l(k))^2 per event and shape: sigma^2 interpolated in log k
#' between the bins (constant beyond the first and last), r the ramp from
#' `from.k` to `full.k`.
#'
#' @noRd
.bend.prior.variance <- function( k, bend ) {
  log.k <- log( pmax( k, .BEND.TINY ) )
  s2 <- vapply( seq_len( nrow( bend$shapes ) ), function( l ) {
    if ( length( bend$log.k ) == 1L ) return( rep( bend$sigma2[ 1, l ], length( k ) ) )
    stats::approx( bend$log.k, bend$sigma2[ , l ], xout = log.k, rule = 2, ties = "ordered" )$y
  }, numeric( length( k ) ) )
  s2 <- matrix( s2, nrow = length( k ) )
  t2 <- s2 * k^2
  if ( is.finite( bend$full.k ) ) t2 <- t2 * .bend.ramp( k, bend$from.k, bend$full.k )^2
  t2
}

# A shape with no prior variance is pinned at 0 by a precision of
# .BEND.FIXED. The systems holding it are then badly conditioned in the
# reciprocal-condition sense but well posed, so they are solved without
# solve()'s conditioning check (tol = 0), as the compiled code does.
.bend.precision <- function( t2 ) ifelse( t2 > 0, 1 / pmax( t2, .BEND.TINY ), .BEND.FIXED )

# Outside term of one event with detector weights w: A = E Q_W E', b =
# E Q_W d (Q_W the weighted projection off the fluorophores), and the
# fluorophore refit pieces M^-1 X and M^-1 z.
.bend.weighted.terms <- function( d, S, E, w ) {
  sw <- S * rep( w, each = nrow( S ) )
  x <- sw %*% t( E )
  z <- as.vector( sw %*% d )
  sol <- solve.default( tcrossprod( sw, S ), cbind( x, z ) )
  n.l <- nrow( E )
  mx <- sol[ , seq_len( n.l ), drop = FALSE ]
  mz <- sol[ , n.l + 1L ]
  ew <- E * rep( w, each = n.l )
  list( a = tcrossprod( ew, E ) - crossprod( x, mx ), b = as.vector( ew %*% d - crossprod( x, mz ) ),
        mx = mx, mz = mz )
}

# Outside term with Huber down-weighting of detectors far from 0 after the bend.
.bend.robust.outside <- function( d, S, E, w0, prec ) {
  w <- w0
  for ( it in seq_len( .BEND.ROBUST.PASSES ) ) {
    tm <- .bend.weighted.terms( d, S, E, w )
    cc <- solve.default( tm$a + diag( prec, nrow( E ) ), tm$b, tol = 0 )
    left <- d - as.vector( crossprod( E, cc ) ) - as.vector( crossprod( S, tm$mz - tm$mx %*% cc ) )
    w <- w0 * pmin( 1, .BEND.ROBUST.Z / pmax( abs( left ) * sqrt( w0 ), .BEND.TINY ) )
  }
  .bend.weighted.terms( d, S, E, w )
}

#' @title Bent Fluorophores of High-AF Events
#'
#' @description
#' Per event: the bend c along the shapes from the detectors the panel cannot
#' explain (outside term, noise-weighted and robust) and the fluorophores that
#' should be near 0 (fluorophore term), under the prior Normal(0, T), and each
#' fluorophore corrected by the bend estimated without its own term.
#'
#' The maths: g = E P' (each shape's effect on the fluorophores), omega_f =
#' erfc(max(u_f - 2 sd_f, 0) / (sqrt(2) sd_f)) / var_f with var_f the
#' fluorophore's noise variance (V(mu) through P^2) plus the spillover spread
#' at u; c = (A + g Omega g' + T^-1)^-1 (b + g Omega u); fluorophore f is
#' reported as u_f - (g_f' c - omega_f u_f q_f) / (1 - omega_f q_f), q_f =
#' g_f' (A + g Omega g' + T^-1)^-1 g_f (rank-one downdate).
#'
#' @param d Leftover y - k a_j, events x detectors.
#' @param u Per-cell AF fluorophores, events x fluorophores.
#' @param k AF abundance per event.
#' @param mu Fitted signal, events x detectors.
#'
#' @noRd
.bend.fluorophores <- function( d, u, k, mu, lib, noise, bend, fast = NULL ) {
  E <- bend$shapes
  P <- lib$U
  S <- lib$spectra
  t2 <- .bend.prior.variance( k, bend )
  spread <- lib$envelope$spread
  if ( !is.null( fast ) )
    return( AutoSpectralRcpp::af.bend.fluorophores.fast(
      d, u, mu, t2, S, P, E, noise, spread, .BEND.ROBUST.Z, .BEND.ROBUST.PASSES, .BEND.POSITIVE.SD,
      threads = fast$threads ) )

  g <- E %*% t( P )
  var.d <- .bend.noise.var( mu, noise )
  w0 <- 1 / pmax( var.d, .BEND.TINY )
  var.f <- var.d %*% t( P * P )
  if ( !is.null( spread ) ) var.f <- var.f + pmax( u, 0 ) %*% spread
  var.f <- pmax( var.f, 1e-12 )
  sd <- sqrt( var.f )
  omega <- 2 * stats::pnorm( -pmax( u - .BEND.POSITIVE.SD * sd, 0 ) / sd ) / var.f
  prec <- .bend.precision( t2 )
  out <- u
  for ( i in seq_len( nrow( d ) ) ) {
    tm <- .bend.robust.outside( d[ i, ], S, E, w0[ i, ], prec[ i, ] )
    om <- omega[ i, ]
    A <- tm$a + g %*% ( om * t( g ) )
    diag( A ) <- diag( A ) + prec[ i, ]
    cc <- solve.default( A, tm$b + as.vector( g %*% ( om * u[ i, ] ) ), tol = 0 )
    h <- solve.default( A, g, tol = 0 )
    q <- colSums( g * h )
    delta <- ( as.vector( crossprod( g, cc ) ) - om * u[ i, ] * q ) / pmax( 1 - om * q, 1e-12 )
    out[ i, ] <- u[ i, ] - delta
  }
  out
}

# Per-cell AF fluorophores with the events at or above the bend's threshold
# bent; the rest unchanged.
.apply.af.bend <- function( raw, fluor, k, idx, lib, noise, bend, fast = NULL ) {
  if ( !.af.bend.active( bend, ncol( raw ) ) ) return( fluor )
  sel <- which( k >= bend$from.k )
  if ( !length( sel ) ) return( fluor )
  a <- k[ sel ] * lib$af[ idx[ sel ], , drop = FALSE ]
  u <- fluor[ sel, , drop = FALSE ]
  mu <- a + pmax( u, 0 ) %*% lib$spectra
  fluor[ sel, ] <- .bend.fluorophores( raw[ sel, , drop = FALSE ] - a, u, k[ sel ], mu, lib, noise, bend, fast )
  fluor
}

# Prior variance of each event's bend for M2pg (events x shapes): 0 below the
# threshold and for events with a detector at the ceiling; NULL when no event
# bends.
.m2pg.bend.variance <- function( bend, k, raw, ceiling ) {
  if ( !.af.bend.active( bend, ncol( raw ) ) ) return( NULL )
  t2 <- .bend.prior.variance( pmax( k, 0 ), bend )
  t2[ k < bend$from.k, ] <- 0
  if ( is.finite( ceiling ) && ceiling > 0 ) t2[ rowSums( raw >= 0.999 * ceiling ) > 0, ] <- 0
  if ( !any( t2 > 0 ) ) return( NULL )
  t2
}
