# fix_my_unmix.R
#
# Helpers of the 1.x Fix My Unmix kept for estimate.residual.spillover(),
# correct.spectra.glasso(), get.fluor.variants() and fix.my.unmix.test().
# fix.my.unmix() itself is Spectral Correction, in spectral_correction.R.

#' Residual spillover slope for one source-target pair, by two estimators.
#'
#' `slope.truncated` is a robust line through the target-negative events, with
#' no binning and no zero-abundance anchor. Negativity is decided on the target
#' with this pair's current spillover estimate already removed, and the two are
#' iterated together. Deciding it on the raw target caps the fit's source range
#' at threshold over coefficient: the larger the residual spillover, the more of
#' the bright source population it pushes across the target's boundary, until
#' the events carrying the answer are the ones excluded and the pair reports
#' nothing at all. The estimator is then least able to measure exactly the
#' coefficients that matter most.
#'
#' `slope` is the binned envelope. Source-positive events are binned by source
#' abundance, everything below the source threshold is collapsed into a single
#' zero-abundance anchor, and in each bin the envelope is a fixed quantile of
#' the target-negative events only. It is retained as an alternative and for the
#' statistics the binning produces. When the population cannot support the
#' binning, the truncated estimate is still returned; the binned quantities come
#' back as `NA`.
#'
#' `coverage` is the fraction of target-negative events in the brightest third
#' of the source-positive population, measured on the corrected target, and is
#' the identifiability test for co-expression. A target positive only because
#' the source spills into it returns to the negative set once the estimate is
#' removed; a target the cell genuinely expresses does not, so when `coverage`
#' collapses the pair carries no information about spillover whichever slope is
#' taken. `slope.alt` is fitted to the plain median of the whole bin, so
#' disagreement between the two reports co-expression rather than instability.
#' @noRd
.fix.envelope.slope <- function( x.source, x.target,
                                 threshold.source, threshold.target,
                                 spread.var, neg.var,
                                 source.mask          = NULL,
                                 quantiles            = c( 0.05, 0.5 ),
                                 n.levels             = 10L,
                                 min.events           = 200L,
                                 min.bin.negative     = 25L,
                                 spread.addback       = TRUE,
                                 anchor.weight        = 1,
                                 max.truncated.events = 20000L,
                                 max.coefficient      = 0.2,
                                 max.mask.passes      = 3L,
                                 mask.tolerance       = 0.05,
                                 start.slope          = 0 ) {

  n <- length( x.source )
  if ( n < min.events ) return( NULL )

  if ( length( threshold.source ) == 1L )
    threshold.source <- rep( threshold.source, n )
  if ( length( threshold.target ) == 1L )
    threshold.target <- rep( threshold.target, n )

  # An event that clears the source threshold while another fluorophore is
  # brighter carries that other fluorophore's abundance read through a spectral
  # error, not this source's. It corrupts both estimators the same way, so the
  # filter is applied before either: for the robust line it removes exactly the
  # high-leverage points a wrong dye supplies, which is how a dim source
  # acquires a coefficient of order one.
  if ( !is.null( source.mask ) ) {

    keep.event <- source.mask | x.source <= threshold.source

    x.source         <- x.source[ keep.event ]
    x.target         <- x.target[ keep.event ]
    threshold.source <- threshold.source[ keep.event ]
    threshold.target <- threshold.target[ keep.event ]

    n <- length( x.source )
    if ( n < min.events ) return( NULL )
  }

  # Everything above the source threshold is kept and the negative bulk below it
  # is subsampled. The bulk sits at the origin and carries no leverage, so the
  # slope is unchanged while the robust fit's cost stops scaling with file size.
  select.negative <- function( slope ) {

    index <- which( x.target - slope * x.source < threshold.target )

    if ( length( index ) <= max.truncated.events ) return( index )

    bright <- index[ x.source[ index ] > threshold.source[ index ] ]
    bulk   <- setdiff( index, bright )
    n.bulk <- max( max.truncated.events - length( bright ), min.events )

    if ( length( bulk ) > n.bulk ) bulk <- sample( bulk, n.bulk )

    c( bright, bulk )
  }

  fit.truncated <- function( index, start = NULL ) {

    if ( length( index ) < min.events ) return( NA_real_ )

    .fix.huber.slope( x.source[ index ], x.target[ index ], start = start )[ 2 ]
  }

  start.slope <- if ( is.finite( start.slope ) &&
                      abs( start.slope ) <= max.coefficient ) start.slope else 0

  truncated.index <- select.negative( start.slope )
  slope.truncated <- fit.truncated( truncated.index, start = c( 0, start.slope ) )

  for ( pass in seq_len( as.integer( max.mask.passes ) ) ) {

    if ( !is.finite( slope.truncated ) ||
         abs( slope.truncated ) > max.coefficient ) break

    index.next <- select.negative( slope.truncated )
    slope.next <- fit.truncated( index.next, start = c( 0, slope.truncated ) )

    if ( !is.finite( slope.next ) ) break

    settled <- abs( slope.next - slope.truncated ) <=
      mask.tolerance * abs( slope.next )

    slope.truncated <- slope.next
    truncated.index <- index.next

    if ( settled ) break
  }

  slope.mask <- if ( is.finite( slope.truncated ) &&
                     abs( slope.truncated ) <= max.coefficient )
    slope.truncated else 0

  target.negative <- x.target - slope.mask * x.source < threshold.target

  source.positive <- x.source > threshold.source

  coverage <- 1

  if ( sum( source.positive ) >= min.bin.negative ) {

    bright.index <- which( source.positive )
    bright.cut   <- stats::quantile( x.source[ bright.index ], probs = 2 / 3,
                                     names = FALSE )
    top.index    <- bright.index[ x.source[ bright.index ] >= bright.cut ]

    if ( length( top.index ) >= min.bin.negative )
      coverage <- mean( target.negative[ top.index ] )
  }

  span.truncated <- if ( length( truncated.index ) > 1L )
    diff( range( x.source[ truncated.index ] ) ) else 0

  # The truncated estimator needs none of the binning, so a population that
  # cannot support the bins must not take the whole pair down with it.
  truncated.only <- function() {

    if ( !is.finite( slope.truncated ) ) return( NULL )

    list( slope           = NA_real_,
          slope.truncated = slope.truncated,
          se              = NA_real_,
          slope.alt       = NA_real_,
          disagreement    = NA_real_,
          coverage        = coverage,
          n               = n,
          span            = span.truncated,
          noise           = sqrt( max( neg.var, 0 ) ) )
  }

  if ( sum( source.positive ) < min.events ) return( truncated.only() )
  if ( sum( !source.positive ) < min.bin.negative ) return( truncated.only() )

  brk <- unique( stats::quantile(
    x.source[ source.positive ],
    probs = seq( 0, 1, length.out = n.levels + 1 ), names = FALSE ) )
  if ( length( brk ) < 4 ) return( truncated.only() )

  bin <- integer( n )
  bin[ source.positive ] <- as.integer( cut(
    x.source[ source.positive ], breaks = brk, include.lowest = TRUE ) )

  bins <- sort( unique( bin ) )
  if ( length( bins ) < 5 ) return( truncated.only() )

  # Each bin's row indices are split out once and reused for every per-bin
  # statistic below, rather than re-scanning `bin == b` over all n events
  # once per bin for each of centre / neg.n / bin.n / envelope.value /
  # median.value in turn.
  idx.by.bin <- split( seq_len( n ), bin )
  idx.by.bin <- idx.by.bin[ as.character( bins ) ]

  centre <- unname( vapply( idx.by.bin, function( idx )
    stats::median( x.source[ idx ] ), numeric( 1 ) ) )
  neg.n <- unname( vapply( idx.by.bin, function( idx )
    sum( target.negative[ idx ] ), integer( 1 ) ) )
  bin.n <- unname( lengths( idx.by.bin ) )

  usable <- neg.n >= min.bin.negative
  if ( sum( usable ) < 4L ) return( truncated.only() )

  sd.bin <- sqrt( pmax( neg.var + spread.var * pmax( centre, 0 ), 0 ) )
  z      <- if ( spread.addback ) -stats::qnorm( quantiles ) else c( 0, 0 )

  # Bins are weighted by the precision of their own quantile, events over
  # variance, and the zero-abundance anchor is capped at the best positive bin.
  # Uncapped, the anchor holds most of the file and sets the slope on its own,
  # which turns the fit into a comparison between two different populations
  # rather than a trend within one.
  anchor.cap <- function( w ) {
    if ( !any( bins > 0L ) || !any( bins == 0L ) ) return( w )
    w[ bins == 0L ] <- pmin( w[ bins == 0L ],
                             anchor.weight * max( w[ bins > 0L ] ) )
    w
  }

  weight.envelope <- anchor.cap( neg.n / pmax( sd.bin^2, .Machine$double.eps ) )
  weight.compare  <- anchor.cap( bin.n / pmax( sd.bin^2, .Machine$double.eps ) )

  fit.trace <- function( value, weight ) {

    keep <- usable & is.finite( value )
    if ( sum( keep ) < 4L ) return( list( slope = NA_real_, se = NA_real_ ) )

    x.bin <- centre[ keep ]
    y.bin <- value[ keep ]
    w.bin <- weight[ keep ]

    # Closed-form weighted least squares for the two-parameter fit, in place
    # of stats::lm.wfit(). At n.levels.pair bins a QR decomposition buys
    # nothing here, and dropping it removes this function's only call into
    # compiled linear algebra, which matters both for its own overhead, run
    # tens of thousands of times per correction, and for safety under
    # mclapply on macOS, where forking a process that has touched
    # Accelerate's threaded BLAS is unreliable.
    x.mean <- sum( w.bin * x.bin ) / sum( w.bin )
    y.mean <- sum( w.bin * y.bin ) / sum( w.bin )
    sxx    <- sum( w.bin * ( x.bin - x.mean )^2 )
    sxy    <- sum( w.bin * ( x.bin - x.mean ) * ( y.bin - y.mean ) )

    slope     <- if ( sxx > 0 ) sxy / sxx else NA_real_
    intercept <- y.mean - slope * x.mean
    residuals <- y.bin - ( intercept + slope * x.bin )

    dof <- sum( keep ) - 2L

    se <- if ( is.finite( slope ) && dof > 0 && sxx > 0 )
      sqrt( sum( w.bin * residuals^2 ) / dof / sxx ) else NA_real_

    list( slope = slope, se = se )
  }

  envelope.value <- unname( vapply( idx.by.bin, function( idx ) {
    v <- x.target[ idx ][ target.negative[ idx ] ]
    if ( length( v ) < min.bin.negative ) return( NA_real_ )
    stats::quantile( v, probs = quantiles[ 1 ], names = FALSE )
  }, numeric( 1 ) ) )

  median.value <- unname( vapply( idx.by.bin, function( idx )
    stats::quantile( x.target[ idx ], probs = quantiles[ 2 ], names = FALSE ),
    numeric( 1 ) ) )

  envelope <- fit.trace( envelope.value + z[ 1 ] * sd.bin, weight.envelope )
  compare  <- fit.trace( median.value   + z[ 2 ] * sd.bin, weight.compare )

  if ( !is.finite( envelope$slope ) && !is.finite( slope.truncated ) )
    return( NULL )

  disagreement <- abs( envelope$slope - compare$slope ) /
    ( abs( envelope$slope ) + abs( compare$slope ) + .Machine$double.eps )

  list( slope           = envelope$slope,
        slope.truncated = slope.truncated,
        se              = envelope$se,
        slope.alt       = compare$slope,
        disagreement    = disagreement,
        coverage        = coverage,
        n               = n,
        span            = max( centre ) - min( centre ),
        noise           = sqrt( max( neg.var, 0 ) ) )
}


#' An empty statistics block matching what `extract.raw.signature()` reports,
#' used for fluorophores whose population could not support a fit so that every
#' row of the signature log carries the same columns.
#' @noRd
.fix.empty.signature.stats <- function() {
  data.frame(
    n.bins           = NA_integer_,
    n.active         = NA_integer_,
    joint            = NA,
    x.span           = NA_real_,
    explained        = NA_real_,
    explained.total  = NA_real_,
    resid.rel        = NA_real_,
    intercept.rel    = NA_real_,
    bg.align         = NA_real_,
    clamp.frac       = NA_real_,
    anchor.rel       = NA_real_,
    vif.target       = NA_real_,
    vif.max          = NA_real_,
    vif.partner      = NA_character_,
    deg.change       = NA_real_,
    peak.curr        = NA_character_,
    peak.new         = NA_character_,
    peak.new.rel     = NA_real_,
    row.names        = NULL,
    stringsAsFactors = FALSE )
}


#' Median off-target abundance within a fluorophore's own population, as a
#' fraction of its own signal. Needs no ground truth, so it is the acceptance
#' test that survives into production. More than `max.events` events are
#' subsampled: afresh, or with `priority` (one per event) in that fixed
#' order (`.sc.stable.subsample()`).
#' @noRd
.fix.leakage <- function( raw.data, design, target, panel, max.events = 20000L,
                          priority = NULL, key = 0L ) {

  if ( nrow( raw.data ) > max.events ) {
    rows <- if ( is.null( priority ) ) sample.int( nrow( raw.data ), max.events ) else
      .sc.stable.subsample( seq_len( nrow( raw.data ) ), max.events, priority, key )
    raw.data <- raw.data[ rows, , drop = FALSE ]
  }

  unmixed <- unmix.ols.fast( raw.data, design )
  colnames( unmixed ) <- rownames( design )

  on <- stats::median( unmixed[ , target ] )
  if ( !is.finite( on ) || on <= 0 ) return( NA_real_ )

  off <- setdiff( panel, target )
  if ( length( off ) == 0 ) return( NA_real_ )

  sum( abs( apply( unmixed[ , off, drop = FALSE ], 2, stats::median ) ) ) / on
}


#' Per-event autofluorescence library assignment for `bg.mode = "per.cell"`.
#'
#' Each event is assigned the single `af.spectra` row whose fitted removal
#' leaves the smallest total apparent fluorophore signal (L1) — `AutoSpectral`'s
#' `assign.af.fluorophores()`, or its Rcpp companion `assign.af.fluor.fast()`
#' when available. The assigned row's abundance is the scalar least-squares
#' fit of the event onto that row's component orthogonal to the panel,
#' `k = (y . r_j) / (r_j . r_j)`, clamped at zero so a poor match is never
#' added back as negative background.
#'
#' @param y Numeric matrix (events x detectors), raw data to assign.
#' @param spectra.fluor Numeric matrix (fluorophores x detectors), the panel,
#'   excluding any `af.name` row.
#' @param af.spectra Numeric matrix (n.af x detectors), the candidate library.
#' @param r.library Numeric matrix (detectors x n.af), the component of each
#'   library row the panel cannot explain.
#' @param r.dots Numeric vector, length n.af, `colSums(r.library^2)`.
#' @param n.threads Integer, OpenMP threads for
#'   `AutoSpectralRcpp::assign.af.fluor.fast()`.
#'
#' @return A list with `index` (integer, length `nrow(y)`, 1-based row of
#'   `af.spectra`) and `abundance` (numeric, length `nrow(y)`, clamped
#'   `>= 0`).
#'
#' @noRd
.fix.assign.af <- function( y, spectra.fluor, af.spectra, r.library, r.dots,
                            n.threads = 1L ) {

  k.raw <- sweep( y %*% r.library, 2, r.dots, "/" )

  af.idx <- if (
    requireNamespace( "AutoSpectralRcpp", quietly = TRUE ) &&
    "assign.af.fluor.fast" %in% ls( getNamespace( "AutoSpectralRcpp" ) )
  ) {
    AutoSpectralRcpp::assign.af.fluor.fast(
      raw.data   = y,
      spectra    = spectra.fluor,
      af.spectra = af.spectra,
      threads    = n.threads )
  } else {
    assign.af.fluorophores( raw.data = y, spectra = spectra.fluor,
                            af.spectra = af.spectra )
  }

  k.chosen <- k.raw[ cbind( seq_len( nrow( y ) ), af.idx ) ]
  k.chosen[ !is.finite( k.chosen ) | k.chosen < 0 ] <- 0

  list( index = af.idx, abundance = k.chosen )
}


#' Stratified subsample of raw events by dominant fluorophore, for
#' downsampling before the correction loops.
#'
#' A uniform subsample keeps every population in the same proportion the raw
#' file already had it in. In a fully stained sample that means the biggest
#' population, usually events with most of the panel silent, sets how hard
#' everything else gets thinned; a dim or rare fluorophore's own positive
#' population is cut at the same rate as a background bulk that was already
#' more than large enough to define its threshold, and it is exactly that
#' population the pair estimator and the signature fit need the most events
#' from.
#'
#' Membership is by positivity, not by a single winner-take-all dominance
#' label: an event above threshold for two fluorophores at once belongs to
#' both strata, not whichever scores higher. That matters specifically for a
#' fully stained sample, where co-expression is real and is exactly the
#' population downstream identifiability checks rely on; a mutually-exclusive
#' assignment would credit a co-positive event to only one of the two markers
#' and let a large stratum's subsampling discard it from the other's
#' population by chance. On a concatenated single-stain pool the distinction
#' is close to moot, since the spread-scaled boundary already keeps one
#' tube's events out of another's positive population except right at the
#' edge, so this reduces to the same partition either way there.
#'
#' Every fluorophore's stratum is sampled against its own quota: a floor that
#' keeps a dim dye's whole positive population intact whenever it is smaller
#' than the floor, and a proportional share of what is left of the budget for
#' strata that can use more. The chosen events are the union across
#' fluorophores, so a co-positive event drawn by more than one stratum is
#' kept once and effectively has a higher retention chance, which is the
#' right direction. Events positive for nothing are capped separately as a
#' flat fraction of the total, since additional events there mostly refine a
#' threshold that is already well determined.
#'
#' @param abundance Numeric matrix (events x fluorophores), a first-pass
#'   unmixed abundance under the spectra downsampling will feed into.
#' @param thresholds Named numeric vector, flat per-fluorophore positivity
#'   thresholds in the same units as `abundance`.
#' @param threshold.matrix Numeric matrix, same shape as `abundance`, the
#'   spread-scaled positivity boundary from `get.spread.thresholds()`.
#' @param n.total Integer, the total event budget.
#' @param background.frac Numeric in (0, 1), the share of `n.total` reserved
#'   for events positive for nothing. Default `0.3`.
#' @param min.stratum Integer, the floor below which a fluorophore's positive
#'   population is kept whole rather than thinned. Default `2000`.
#'
#' @return Integer vector of row indices to keep.
#'
#' @noRd
.fix.stratified.sample <- function( abundance, thresholds, threshold.matrix,
                                    n.total, background.frac = 0.3,
                                    min.stratum = 2000L ) {

  n <- nrow( abundance )
  if ( n <= n.total ) return( seq_len( n ) )

  positive <- ( abundance - threshold.matrix ) > 0

  background.idx <- which( rowSums( positive ) == 0L )
  positive.idx    <- lapply( seq_len( ncol( abundance ) ),
                             function( j ) which( positive[ , j ] ) )

  n.background <- min( length( background.idx ),
                       round( background.frac * n.total ) )
  budget.positive <- n.total - n.background

  sizes   <- vapply( positive.idx, length, integer( 1 ) )
  floor.n <- pmin( sizes, as.integer( min.stratum ) )

  # A panel with many fluorophores can demand more floor than the budget
  # holds; when it does, every stratum's floor is scaled down by the same
  # factor rather than starving whichever strata come later in column order.
  quota <- if ( sum( floor.n ) > budget.positive ) {
    pmin( sizes, floor( floor.n * budget.positive / max( sum( floor.n ), 1 ) ) )
  } else {
    spare           <- pmax( sizes - floor.n, 0 )
    leftover.budget <- budget.positive - sum( floor.n )
    extra <- if ( sum( spare ) > 0 )
      leftover.budget * spare / sum( spare ) else rep( 0, length( sizes ) )
    pmin( sizes, floor.n + round( extra ) )
  }

  chosen.positive <- unique( unlist( Map( function( idx, k )
    if ( length( idx ) <= k ) idx else sample( idx, k ),
    positive.idx, quota ), use.names = FALSE ) )

  chosen.background <- if ( n.background >= length( background.idx ) )
    background.idx else sample( background.idx, n.background )

  c( chosen.positive, chosen.background )
}

#' Closed-form Huber M-estimator for a two-parameter (intercept + slope) fit,
#' in place of fit.robust.linear.model()'s call to MASS::rlm(). Same default
#' behaviour: weights from psi.huber with tuning constant k = 1.345, scale
#' re-estimated each iteration from the MAD of the current residuals,
#' iterating to a coefficient-change tolerance, initial weights of 1 so the
#' first fit is OLS. On non-convergence it returns a zero slope rather than
#' falling back to OLS, matching fit.robust.linear.model()'s fix.unmix = TRUE
#' behaviour, since a coefficient this function cannot pin down is exactly
#' the case the caller needs to see as untrustworthy rather than as some
#' other estimator's best guess.
#'
#' Every step is the same closed-form weighted least squares fit.trace() in
#' `.fix.envelope.slope()` already uses, so this makes no call to
#' stats::lm.wfit(), solve(), or any other compiled linear-algebra routine,
#' which is the second and larger BLAS dependency this pair loop had.
#'
#' @param x,y Numeric vectors, the predictor and response.
#' @param k Numeric, the Huber tuning constant. Default `1.345`.
#' @param max.iter Integer, maximum IRLS iterations. Default `100`.
#' @param tol Numeric, relative coefficient-change convergence tolerance.
#'   Default `1e-4`.
#' @param start Optional numeric `c(intercept, slope)`, a warm start. When
#'   supplied, the first iteration's weights come from its residuals instead
#'   of OLS weights, so a caller iterating the same pair across outer passes
#'   can resume near its last estimate. Default `NULL`.
#'
#' @return Numeric vector `c(intercept, slope)`.
#'
#' @noRd
.fix.huber.slope <- function( x, y, k = 1.345, max.iter = 100L, tol = 1e-4,
                              start = NULL ) {

  if (
    requireNamespace( "AutoSpectralRcpp", quietly = TRUE ) &&
    "fix_huber_slope_rcpp" %in% ls( getNamespace( "AutoSpectralRcpp" ) )
  ) {
    AutoSpectralRcpp::fix_huber_slope_rcpp(
      x, y, k = k, max_iter = as.integer( max.iter ),
      tol = tol, start = start
    )
  } else {
    stop( "Install AutoSpectralRcpp" )
  }

}
