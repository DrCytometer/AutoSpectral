# af_auto_assign.R
#
# AF profiles for samples from forward and side scatter.
#
# Each AF profile's source unstained sample (the reference) is modelled as a
# Gaussian mixture in log10(FSC) x log10(SSC), with 1 to 6 components chosen
# by BIC. A sample's scatter is then modelled as a mixture of these fixed
# reference densities, with weights fitted by EM. The candidates are the best
# single reference plus the references holding at least 2% of the events in
# an EM fit over all references (at most 6, by weight). Every subset of 1 to
# `max.references` candidates in which each reference keeps at least
# `min.weight` of the events is scored by
#     BIC = -2 log L + (m - 1) ln n      (m references, n events)
# and the lowest wins. With `max.references = 1` (the default, one AF profile
# per sample) each sample gets its single best reference.
#
# Each reference density is fitted on another sample, so it never describes
# a sample exactly, and a second reference raises the likelihood far more
# than the (m - 1) ln n penalty: BIC alone almost always stacks references.
# `min.weight` is the real guard (0.30: on a tissue experiment of 143
# samples and 12 tissue unstained controls, 0.10 gave 2.2 references per
# sample, 0.30 gave 1.45).
#
# Fit check: an event is outside a reference when its log density under
# that reference is below the 1% quantile of the reference's own events.
# The share of a sample's events outside every chosen reference is about 1%
# for a good match; samples at 5% or more are flagged for review.
#
# Simplifications of this version:
#   - every event is used, without a gate, as AF extraction uses the whole
#     unstained sample; non-positive and saturated events are dropped;
#   - at most `max.events` randomly chosen events are read per sample;
#   - only the mixing weights count as parameters in the sample's BIC, since
#     the reference densities are fitted beforehand on other data;
#   - the mixtures start from k-means (stats::kmeans), so they are close to,
#     not identical with, scikit-learn's fits of the same events.

.AF.ASSIGN.MIN.EVENTS       <- 200
.AF.ASSIGN.MAX.COMPONENTS   <- 6
.AF.ASSIGN.CANDIDATE.WEIGHT <- 0.02
.AF.ASSIGN.MAX.CANDIDATES   <- 6
.AF.ASSIGN.OUTSIDE.QUANTILE <- 0.01
.AF.ASSIGN.POOR.FIT.SHARE   <- 0.05


#' @title Suggest AF Profiles for Samples From Their Scatter
#'
#' @description
#' Suggests which AF profile each sample should be unmixed with, by matching
#' the sample's forward and side scatter to the scatter of the unstained
#' samples the AF profiles were extracted from. Cells of a tissue have a
#' typical size and granularity, so a sample whose FSC/SSC looks like the
#' unstained spleen sample is likely to have spleen-like autofluorescence.
#'
#' How it works: the scatter of each unstained reference (log FSC against
#' log SSC) is described by a mixture of up to six two-dimensional normal
#' distributions, the number chosen by BIC (the Bayesian information
#' criterion, which rewards fit and penalises extra components). For each
#' sample, the likelihood of its events under each reference description is
#' computed, and the reference that explains them best is suggested. With
#' `max.references` above 1, a mixture of up to that many references is
#' also tried, and kept only when each reference explains at least
#' `min.weight` of the events and the BIC improves.
#'
#' The suggestion is a starting point to review, not a decision: samples
#' whose scatter falls largely outside every reference (`outside` at 5% or
#' more) are flagged with `poor.fit`. Bead samples should not be passed.
#'
#' @param samples Character, the sample FCS files to suggest profiles for.
#' @param references Named character vector: the unstained FCS file each AF
#'   profile was extracted from, named by profile. Profiles sharing a file
#'   share a reference.
#' @param asp The AutoSpectral parameter list, for the scatter channels and
#'   their ceilings.
#' @param max.references Integer, the most references (AF profiles) a sample
#'   may be given. Default `1`: AutoSpectral unmixes a sample with one AF
#'   profile.
#' @param min.weight Numeric, the smallest share of a sample's events a
#'   second or third reference must explain. Default `0.30`.
#' @param max.events Integer, events read per file (a seeded random
#'   subsample). Default `20000`.
#' @param seed Integer, seed for the subsample and the mixture fits.
#'   Default `0`.
#' @param progress Optional function taking a status text, called as each
#'   file is read.
#'
#' @return A list:
#'   - `suggestions`: data frame with one row per sample scored: `file`,
#'     `af.profile` (the suggested profile; the first one when the chosen
#'     reference holds several), `af.profiles` (every profile of the chosen
#'     references, separated by ";"), `references`, `weights`, `n.events`,
#'     `delta.bic` (BIC of the best single reference minus that of the
#'     choice; 0 when one reference is chosen), `outside` (share of events
#'     outside every chosen reference) and `poor.fit`.
#'   - `skipped`: named character, reason per sample not scored.
#'   - `unused.references`: named character, reason per reference file not
#'     used.
#'
#' @seealso [define.sample.table()], [set.model.samples()]
#'
#' @export

suggest.af.profiles <- function( samples, references, asp, max.references = 1L, min.weight = 0.30,
                                 max.events = 20000L, seed = 0L, progress = NULL ) {

  if ( is.null( names( references ) ) || any( names( references ) == "" ) )
    stop( "`references` must be named by AF profile.", call. = FALSE )
  report <- if ( is.null( progress ) ) function( text ) NULL else progress
  sources <- unique( unname( references ) )
  ceilings <- c( if ( is.null( asp$scatter.data.max.x ) ) Inf else asp$scatter.data.max.x,
                 if ( is.null( asp$scatter.data.max.y ) ) Inf else asp$scatter.data.max.y )

  models <- list()
  floors <- numeric( 0 )
  unused <- character( 0 )
  for ( i in seq_along( sources ) ) {
    src <- sources[ i ]
    report( sprintf( "Modelling reference scatter (%d/%d): %s", i, length( sources ), basename( src ) ) )
    xy <- tryCatch( .af.assign.log.scatter( .af.assign.read.scatter( src, asp, max.events, seed ), ceilings ),
                    error = function( e ) e )
    if ( inherits( xy, "error" ) ) {
      unused[ src ] <- paste0( "not read (", conditionMessage( xy ), ")" )
      next
    }
    if ( nrow( xy ) < .AF.ASSIGN.MIN.EVENTS ) {
      unused[ src ] <- paste( nrow( xy ), "usable events" )
      next
    }
    gm <- .gmm.fit.bic( xy, .AF.ASSIGN.MAX.COMPONENTS, seed )
    models[[ src ]] <- gm
    floors[ src ] <- stats::quantile( .gmm.score( gm, xy ), .AF.ASSIGN.OUTSIDE.QUANTILE, names = FALSE, type = 7 )
  }

  empty <- data.frame( file = character( 0 ), af.profile = character( 0 ), af.profiles = character( 0 ),
                       references = character( 0 ), weights = character( 0 ), n.events = integer( 0 ),
                       delta.bic = numeric( 0 ), outside = numeric( 0 ), poor.fit = logical( 0 ),
                       stringsAsFactors = FALSE )
  skipped <- character( 0 )
  if ( !length( models ) ) {
    skipped[ samples ] <- "no usable reference"
    return( list( suggestions = empty, skipped = skipped, unused.references = unused ) )
  }
  used <- names( models )

  rows <- list()
  for ( i in seq_along( samples ) ) {
    target <- samples[ i ]
    report( sprintf( "Scoring sample scatter (%d/%d): %s", i, length( samples ), basename( target ) ) )
    xy <- tryCatch( .af.assign.log.scatter( .af.assign.read.scatter( target, asp, max.events, seed ), ceilings ),
                    error = function( e ) e )
    if ( inherits( xy, "error" ) ) {
      skipped[ target ] <- paste0( "not read (", conditionMessage( xy ), ")" )
      next
    }
    if ( nrow( xy ) < .AF.ASSIGN.MIN.EVENTS ) {
      skipped[ target ] <- paste( nrow( xy ), "usable events" )
      next
    }
    log.dens <- vapply( used, function( s ) .gmm.score( models[[ s ]], xy ), numeric( nrow( xy ) ) )
    log.dens <- matrix( log.dens, nrow = nrow( xy ) )
    choice <- .af.assign.choose( log.dens, min.weight, max.references )
    chosen <- used[ choice$indices ]
    names.out <- character( 0 )
    for ( s in chosen[ order( match( chosen, used ) ) ] ) {
      p <- names( references )[ references == s ]
      names.out <- c( names.out, setdiff( p, names.out ) )
    }
    inside <- rep( FALSE, nrow( xy ) )
    for ( j in seq_along( chosen ) ) inside <- inside | log.dens[ , choice$indices[ j ] ] >= floors[ chosen[ j ] ]
    outside <- 1 - mean( inside )
    rows[[ length( rows ) + 1L ]] <- data.frame(
      file = target, af.profile = names.out[ 1 ], af.profiles = paste( names.out, collapse = ";" ),
      references = paste( basename( chosen ), collapse = ";" ),
      weights = paste( sprintf( "%.3f", choice$weights ), collapse = ";" ),
      n.events = nrow( xy ), delta.bic = choice$bic.single - choice$bic, outside = outside,
      poor.fit = outside >= .AF.ASSIGN.POOR.FIT.SHARE, stringsAsFactors = FALSE )
  }
  list( suggestions = if ( length( rows ) ) do.call( rbind, rows ) else empty,
        skipped = skipped, unused.references = unused )
}


# Raw FSC/SSC events of a file: a seeded random subsample of at most
# `max.events` rows.
.af.assign.read.scatter <- function( path, asp, max.events, seed ) {
  n <- as.numeric( readFCSheader( path, keyword = "$TOT" )[[ 1 ]] )
  cols <- colnames( readFCS( path, start.row = 1, end.row = 1 ) )
  pair <- .af.assign.scatter.pair( asp, cols )
  rows <- .subsample.idx( n, max.events, seed )
  as.matrix( readFCS( path, rows = rows, columns = pair )[ , pair, drop = FALSE ] )
}

# The FSC and SSC channels: the parameter set's scatter channels when the
# file has them, otherwise the first FSC*-A and SSC*-A.
.af.assign.scatter.pair <- function( asp, columns ) {
  scatter <- read.scatter.parameter( asp )
  fsc <- scatter[ grepl( "FSC", scatter ) & scatter %in% columns ]
  ssc <- scatter[ grepl( "SSC", scatter ) & scatter %in% columns ]
  if ( !length( fsc ) ) fsc <- grep( "FSC.*-A$", columns, value = TRUE )
  if ( !length( ssc ) ) ssc <- grep( "SSC.*-A$", columns, value = TRUE )
  if ( !length( fsc ) || !length( ssc ) ) stop( "no forward and side scatter channels found", call. = FALSE )
  c( fsc[ 1 ], ssc[ 1 ] )
}

# log10 of the events finite, positive and below 0.999 of the ceiling on
# both channels.
.af.assign.log.scatter <- function( scatter, ceilings ) {
  keep <- rowSums( !is.finite( scatter ) ) == 0 & scatter[ , 1 ] > 0 & scatter[ , 2 ] > 0 &
    scatter[ , 1 ] < 0.999 * ceilings[ 1 ] & scatter[ , 2 ] < 0.999 * ceilings[ 2 ]
  log10( scatter[ keep, , drop = FALSE ] )
}

# Row-wise log(sum(exp(x))).
.row.logsumexp <- function( x ) {
  top <- x[ cbind( seq_len( nrow( x ) ), max.col( x, ties.method = "first" ) ) ]
  top + log( rowSums( exp( x - top ) ) )
}

# Log density of each event under each component: n x k.
.gmm.component.log.dens <- function( x, means, covs ) {
  d <- ncol( x )
  vapply( seq_len( nrow( means ) ), function( j ) {
    r <- chol( covs[ , , j ] )
    z <- backsolve( r, t( x ) - means[ j, ], transpose = TRUE )
    -0.5 * colSums( z^2 ) - sum( log( diag( r ) ) ) - 0.5 * d * log( 2 * pi )
  }, numeric( nrow( x ) ) )
}

# Full-covariance Gaussian mixture with k components by EM from a k-means
# start; tolerance on the mean log-likelihood, covariance ridge 1e-6.
.gmm.fit <- function( x, k, seed, max.iter = 200L, tol = 1e-3, reg = 1e-6 ) {
  n <- nrow( x )
  d <- ncol( x )
  set.seed( seed )
  labels <- if ( k == 1L ) rep( 1L, n ) else
    stats::kmeans( x, centers = k, iter.max = 300L, nstart = 1L,
                   algorithm = "Lloyd" )$cluster
  resp <- matrix( 0, n, k )
  resp[ cbind( seq_len( n ), labels ) ] <- 1

  m.step <- function( resp ) {
    nk <- colSums( resp ) + 10 * .Machine$double.eps
    means <- crossprod( resp, x ) / nk
    covs <- array( 0, c( d, d, k ) )
    for ( j in seq_len( k ) ) {
      diff <- sweep( x, 2, means[ j, ] )
      covs[ , , j ] <- crossprod( diff * resp[ , j ], diff ) / nk[ j ] + diag( reg, d )
    }
    list( weights = nk / n, means = means, covs = covs )
  }

  par <- m.step( resp )
  lower <- -Inf
  for ( it in seq_len( max.iter ) ) {
    wlp <- .gmm.component.log.dens( x, par$means, par$covs )
    wlp <- matrix( wlp, nrow = n ) + rep( log( par$weights ), each = n )
    lpn <- .row.logsumexp( wlp )
    new.lower <- mean( lpn )
    resp <- exp( wlp - lpn )
    par <- m.step( resp )
    converged <- abs( new.lower - lower ) < tol
    lower <- new.lower
    if ( converged ) break
  }
  ll <- sum( .gmm.score( par, x ) )
  n.par <- k * d * ( d + 1 ) / 2 + k * d + k - 1
  c( par, list( bic = -2 * ll + n.par * log( n ) ) )
}

# The mixture with the lowest BIC over 1 to `max.components` components.
.gmm.fit.bic <- function( x, max.components, seed ) {
  best <- NULL
  for ( k in seq_len( max.components ) ) {
    if ( nrow( x ) < 10 * k ) break
    gm <- .gmm.fit( x, k, seed )
    if ( is.null( best ) || gm$bic < best$bic ) best <- gm
  }
  best
}

# Log density of each event under a fitted mixture.
.gmm.score <- function( gm, x ) {
  l <- matrix( .gmm.component.log.dens( x, gm$means, gm$covs ), nrow = nrow( x ) )
  .row.logsumexp( l + rep( log( gm$weights ), each = nrow( x ) ) )
}

# EM mixing weights of fixed densities (`log.dens`, n events x m). The
# densities are scaled once by each event's largest, so each step is two
# matrix-vector products: s = L w, w <- w * (L' (1 / s)) / n.
.af.assign.weights <- function( log.dens, max.iter = 500L, tol = 1e-9 ) {
  n <- nrow( log.dens )
  m <- ncol( log.dens )
  top <- log.dens[ cbind( seq_len( n ), max.col( log.dens, ties.method = "first" ) ) ]
  dens <- exp( log.dens - top )
  offset <- sum( top )
  w <- rep( 1 / m, m )
  mix <- drop( dens %*% w )
  ll <- sum( log( mix ) ) + offset
  if ( m == 1L ) return( list( weights = w, loglik = ll ) )
  for ( it in seq_len( max.iter ) ) {
    w <- w * drop( crossprod( dens, 1 / mix ) ) / n
    mix <- drop( dens %*% w )
    new.ll <- sum( log( mix ) ) + offset
    converged <- new.ll - ll <= tol * abs( new.ll )
    ll <- new.ll
    if ( converged ) break
  }
  list( weights = w, loglik = ll )
}

# BIC choice of references for one sample (`log.dens`: n events x R).
# Returns the chosen columns by decreasing weight, their weights, and the
# BIC of the choice and of the best single reference.
.af.assign.choose <- function( log.dens, min.weight, max.references ) {
  n <- nrow( log.dens )
  single <- colSums( log.dens )
  best <- which.max( single )
  bic.single <- -2 * single[ best ]
  result <- list( indices = best, weights = 1, bic = bic.single )
  if ( max.references >= 2L ) {
    w.all <- .af.assign.weights( log.dens )$weights
    ranked <- order( -w.all )
    ranked <- ranked[ w.all[ ranked ] >= .AF.ASSIGN.CANDIDATE.WEIGHT ]
    candidates <- sort( union( utils::head( ranked, .AF.ASSIGN.MAX.CANDIDATES ), best ) )
    sizes <- if ( length( candidates ) >= 2L ) seq.int( 2L, min( max.references, length( candidates ) ) ) else
      integer( 0 )
    for ( m in sizes ) {
      combos <- utils::combn( candidates, m, simplify = FALSE )
      for ( idx in combos ) {
        fit <- .af.assign.weights( log.dens[ , idx, drop = FALSE ] )
        if ( min( fit$weights ) < min.weight ) next
        bic <- -2 * fit$loglik + ( m - 1 ) * log( n )
        if ( bic < result$bic ) result <- list( indices = idx, weights = fit$weights, bic = bic )
      }
    }
  }
  o <- order( -result$weights )
  list( indices = result$indices[ o ], weights = result$weights[ o ], bic = result$bic,
        bic.single = unname( bic.single ) )
}
