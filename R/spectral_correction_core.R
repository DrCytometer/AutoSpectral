# spectral_correction_core.R
#
# The numerics of Spectral Correction (fix.my.unmix()), ported from
# Honeychrome's fix_my_unmix.py. No file reading: the events come in already
# unmixed by per-cell AF (see spectral_correction.R).
#
# In plain terms. A fully stained sample holds many cells that are negative
# for a given marker, and those cells must read zero in that marker's channel
# whatever else they carry. When a dye's reference spectrum is slightly wrong,
# its bright cells lean away from zero in the channels of other dyes, in
# proportion to their brightness. Phase one measures those leans pair by pair
# (source dye into target channel), gives each one a trust weight from a set
# of checks that tell spectral error from co-expression, autofluorescence and
# noise, and builds a spillover matrix from them until it stops changing.
# Phase two re-measures each changed dye's spectrum from the raw events it
# dominates and adopts it only if it passes every gate. With smooth updates
# the whole correction runs in rounds on fresh halves of the events and the
# spectra move part of the way toward each round's result.
#
# The maths (source s, target t, compensated abundance u = a %*% solve(S)):
#   * per-event boundaries: T = thr + kappa sqrt( u+ %*% line + u+^2 %*% square )
#     (upper), the lower one with the 1 - lower quantile of the unstained;
#   * clearly positive source events: above T and above the sample's own
#     negative bound (mode + mirrored lower tail), dominated by the source;
#   * pair slope: a Huber line through the robust centre of the source's
#     negative bulk, fitted on the clearly positive events negative for t
#     (a band about the current line after the first pass);
#   * trust: prior variance / (prior variance + se^2), times the source's
#     event weight, the envelope/median agreement, the agreement with a joint
#     lasso of t on every other dye, the share of the source's cells on the
#     lean (proportion check) and the hypernegative weight, read on each
#     event's own noise SD sqrt( var_t + line_st x + square_st x^2 );
#   * step: S <- S + ( trust * E ) %*% S, rows rescaled to a unit diagonal,
#     the back-solved rows held in the plausibility box;
#   * phase two: binned joint regression of the background-subtracted raw
#     events on the abundances of the dyes present (extract.raw.signature()),
#     judged by the box, AF likeness, conditioning, leakage, the co-expression
#     gate and the restricted held-out residual.
#
# Simplifications of this version (beyond Honeychrome's own v1
# simplifications, which are kept):
#   * random draws use R's generator, so the events drawn are not the ones
#     Honeychrome draws; results are close, not identical;
#   * the joint lasso is a coordinate descent on the Gram matrix with
#     scikit-learn's objective and duality-gap stop (lasso_path in
#     Honeychrome), solved to glasso.tol.
#
# Compiled kernels. With use.kernel and AutoSpectralRcpp installed, the pair
# slopes of a source run in fix_envelope_source_rcpp(), the proportion check
# and hypernegative weight of every candidate coefficient in
# fix_pair_checks_rcpp() (check.kernel) and the joint lasso of every target
# in fix_glasso_targets_rcpp() (lasso.kernel, with stable.draws and
# glasso.share). The checks give R's numbers; the lasso gives R's to about
# 1e-13 with the path solved tightly, as it is by default.

.SC.AF.NAME <- "AF"

# Phase two's settings with the gates lifted (relax.settings).
.SC.GATES.LIFTED <- list(
  max.resid = 1e9, max.intercept = 1e9, max.clamp.frac = 1, max.angle = 180,
  min.explained = -1e9, max.explained = 1e9, min.bg.align = -2, max.anchor = 1e9,
  max.vif = 1e12, plausibility.ratio = 0, leakage.margin = 1e9, max.condition.increase = 1e9,
  residual.gate = "off", coexpression.gate = FALSE, phase.two.adopt = "combined",
  combined.part = "replicated", phase.two.rows = "all"
)

# Settings of a correction run, with their defaults (Honeychrome's
# FixSettings at the frozen commit). See ?fix.my.unmix for the ones offered
# to users; the rest are kept for testing.
.SC.DEFAULTS <- list(
  max.iter = 20L, downsample = 0L, downsample.background.frac = 0.3, downsample.min.stratum = 2000L,
  unstained.threshold = 0.95, lower.unstained.threshold = 0.99, unstained.margin = 1.3, spread.kappa = 3,
  negative.tail = 0.001, envelope.quantile = 0.05, compare.quantile = 0.5, min.negative.frac = 0.10,
  max.disagreement = 0.5, disagreement.reference = "envelope_corrected", envelope.scale.quantile = 0.25,
  min.hypernegative.frac = 0.01, max.hypernegative.frac = 0.05, min.hypernegative.events = 200L,
  hypernegative.scope = "pair", hypernegative.rule = "weight", hypernegative.dominant = TRUE,
  hypernegative.k = 2, hypernegative.low = 2, hypernegative.high = 5, hypernegative.floor = 0.005,
  fitted.noise = TRUE, fitted.boundaries = TRUE, proportion.check = TRUE, coexpression.gate = TRUE,
  coexpression.min.amount = 0.003, leakage.prior = FALSE, span.fraction = 0.6,
  source.events.low = 200L, source.events.high = 400L, min.negative.events = 200L, min.bin.negative = 25L,
  min.span = 5, min.rise = 1, n.levels = 60L, min.bin.events = 50L, n.levels.pair = 10L,
  multivariate = TRUE, ridge = 1e-6, max.truncated.events = 20000L, negative.bound.events = 50000L,
  max.mask.passes = 3L, line.start = "refused", line.backoff = numeric( 0 ), line.band = 2,
  line.min.share = 0.4, line.zero.ratio = 0.25, line.min.slope = 0.02, mask.tolerance = 0.05,
  glasso.check = TRUE, glasso.warm = TRUE, glasso.n.lambda = 40L, glasso.lambda.min.ratio = 1e-3,
  glasso.margin.frac = 0.05, glasso.tolerance = 1e-4, glasso.refit = TRUE, glasso.tol = 1e-12,
  af.gate = FALSE, af.gate.max = 0.8,
  plausibility.ratio = 1, plausibility.floor = 0.003, plausibility.reject = 0.5, plausibility.reset = TRUE,
  plausibility.ramp = 2, plausibility.ramp.parts = c( "trial", "step" ),
  shared.direction = FALSE, shared.cosine = 0.5, shared.min.slope = 0.01, shared.alignment = 0.5,
  shared.power = 1, af.penalty = FALSE, af.penalty.margin = 0.3, af.penalty.width = 0.3,
  af.exclude = 0L, af.trend = TRUE, source.dominant = TRUE, spread.addback = FALSE,
  max.coefficient = 0.5, convergence.threshold = 0.003, convergence.quantile = 1,
  stop.rule = "settled", stall.rule = "trend", stall.patience = 3L, stop.trust = 0.05, stop.confirm = 2L,
  coefficient.decay = 0, update.spectra = TRUE, phase.two.rows = "flagged", phase.two.adopt = "remeasured",
  combined.part = "replicated", phase.two.fallback = "remeasured", phase.two.active = "present",
  phase.two.present.frac = 0.02, phase.two.present.corr = 0.3, phase.two.present.mean = 0.5,
  phase.two.rescue = "backsolved", rescue.reasons = c( "leakage", "conditioning", "no.fit", "not.joint" ),
  rescue.min.weight = 0.5, leakage.channels = "negative", tandem.candidate = TRUE,
  tandem.min.coefficient = 0.01, tandem.parent.free = TRUE, tandem.majority = 0, tandem.majority.width = 0.05,
  tandem.majority.clear = 2, tandem.majority.parent.first = FALSE,
  step = 1, intercept = TRUE, min.explained = 0.8, max.explained = 1.2, max.resid = 0.03,
  max.intercept = 0.03, min.bg.align = -0.9, max.angle = 30, max.clamp.frac = 0.15, max.anchor = 0.10,
  max.vif = 500, max.condition.increase = 1.05, peak.shift.min.rel = 0.7, leakage.margin = -0.1,
  min.deg.start = 0.1, huber.k = 1.345, huber.max.iter = 100L, huber.tol = 1e-4,
  residual.gate = "restricted", residual.margin = 0, restricted.folds = 5L, restricted.min.z = 3,
  residual.ramp = FALSE, gate.ramp = 2, row.shrink.trust = 5,
  use.kernel = TRUE, check.kernel = TRUE, lasso.kernel = TRUE, n.threads = 1L, keep.history = FALSE, seed = 42L,
  stable.draws = TRUE, glasso.share = TRUE, eligibility.ramp = TRUE, eligibility.low = 0.5,
  eligibility.high = 2, hypernegative.graded = TRUE,
  smooth.updates = TRUE, smooth.rounds = 10L, smooth.fraction = 0.5, smooth.mode = "damped",
  smooth.step = "row", relax.from = 6L, relax.settings = .SC.GATES.LIFTED,
  consensus.min.rounds = 0.6, consensus.max.spread = 0.5,
  fixed.fluorophores = character( 0 ), exclude.fixed.targets = FALSE
)

.SC.CHOICES <- list(
  residual.gate = c( "off", "no_increase", "decrease", "restricted" ),
  line.start = c( "off", "refused" ),
  hypernegative.rule = c( "after", "new", "weight" ),
  hypernegative.scope = c( "pair", "exclusive" ),
  phase.two.rows = c( "all", "flagged" ),
  phase.two.adopt = c( "remeasured", "backsolved", "combined" ),
  combined.part = c( "whole", "replicated" ),
  phase.two.fallback = c( "remeasured", "backsolved", "reject" ),
  stop.rule = c( "all", "applied", "trusted", "settled" ),
  disagreement.reference = c( "envelope", "anchored", "envelope_corrected" ),
  stall.rule = c( "trend", "patience" ),
  phase.two.active = c( "all", "present" ),
  phase.two.rescue = c( "off", "backsolved" ),
  smooth.mode = c( "damped", "consensus" ),
  smooth.step = c( "round", "row" ),
  leakage.channels = c( "all", "negative" )
)


# ---------------------------------------------------------------------------
# Settings
# ---------------------------------------------------------------------------

# The defaults with `settings` (a named list) on top, checked.
.sc.settings <- function( settings = list() ) {
  if ( is.null( settings ) ) settings <- list()
  unknown <- setdiff( names( settings ), names( .SC.DEFAULTS ) )
  if ( length( unknown ) )
    stop( "Unknown spectral correction settings: ", paste( unknown, collapse = ", " ), ".", call. = FALSE )
  s <- utils::modifyList( .SC.DEFAULTS, settings, keep.null = TRUE )
  if ( "relax.settings" %in% names( settings ) ) s$relax.settings <- settings$relax.settings
  .sc.check.settings( s )
  s
}

.sc.check.settings <- function( s ) {
  for ( nm in names( .SC.CHOICES ) )
    if ( !s[[ nm ]] %in% .SC.CHOICES[[ nm ]] )
      stop( "Unknown ", nm, " \"", s[[ nm ]], "\"; one of: ", paste( .SC.CHOICES[[ nm ]], collapse = ", " ), ".",
            call. = FALSE )
  bad <- setdiff( names( s$relax.settings ), names( .SC.DEFAULTS ) )
  if ( length( bad ) ) stop( "Unknown relaxed settings: ", paste( bad, collapse = ", " ), ".", call. = FALSE )
  checks <- list(
    "The relaxed settings' round must be 0 (off) or more." = s$relax.from >= 0,
    "The tandem coefficient floor must be >= 0." = s$tandem.min.coefficient >= 0,
    "The co-expression gate reads parts above a size greater than 0." = s$coexpression.min.amount > 0,
    "The tandem majority share must be within 0 to 1, its width above 0 and its distance from zero not negative." =
      s$tandem.majority >= 0 && s$tandem.majority <= 1 && s$tandem.majority.width > 0 && s$tandem.majority.clear >= 0,
    "The present-dye shares and the rescue weight must lie between 0 and 1." =
      s$phase.two.present.frac >= 0 && s$phase.two.present.frac <= 1 && s$phase.two.present.corr >= 0 &&
      s$phase.two.present.corr <= 1 && s$phase.two.present.mean >= 0 && s$rescue.min.weight >= 0 &&
      s$rescue.min.weight <= 1,
    "Consensus needs 0 < min rounds <= 1 and a spread >= 0." =
      s$consensus.min.rounds > 0 && s$consensus.min.rounds <= 1 && s$consensus.max.spread >= 0,
    "The settled stop rule needs 0 < stop.trust <= 1 and stop.confirm >= 1." =
      s$stop.rule != "settled" || ( s$stop.trust > 0 && s$stop.trust <= 1 && s$stop.confirm >= 1 ),
    "The envelope scale quantile must lie between the envelope quantile and 1." =
      s$envelope.quantile > 0 && s$envelope.quantile < s$envelope.scale.quantile && s$envelope.scale.quantile < 1,
    "Smooth updates need at least one round and 0 < fraction <= 1." =
      s$smooth.rounds >= 1 && s$smooth.fraction > 0 && s$smooth.fraction <= 1,
    "The hypernegative weight needs k > 0, 0 <= low < high and floor > 0." =
      s$hypernegative.k > 0 && s$hypernegative.low >= 0 && s$hypernegative.low < s$hypernegative.high &&
      s$hypernegative.floor > 0,
    "The restricted residual gate needs at least 2 folds and z >= 0." =
      s$restricted.folds >= 2 && s$restricted.min.z >= 0,
    "The parts of a line-started slope to fall back on lie between 0 and 1." =
      all( s$line.backoff > 0 & s$line.backoff < 1 ),
    "The line start needs a band > 0, 0 < share <= 1, a zero ratio >= 0 and a slope >= 0." =
      s$line.band > 0 && s$line.min.share > 0 && s$line.min.share <= 1 && s$line.zero.ratio >= 0 &&
      s$line.min.slope >= 0,
    "The source event range needs 0 <= low < high." =
      s$source.events.low >= 0 && s$source.events.low < s$source.events.high,
    "The negative tail must lie between 0 and 0.5." = s$negative.tail > 0 && s$negative.tail < 0.5,
    "The unstained quantiles must lie between 0.5 and 1." =
      s$unstained.threshold > 0.5 && s$unstained.threshold < 1 && s$lower.unstained.threshold > 0.5 &&
      s$lower.unstained.threshold < 1,
    "Plausibility bounds need ratio >= 0, floor >= 0 and 0 < reject share <= 1." =
      s$plausibility.ratio >= 0 && s$plausibility.floor >= 0 && s$plausibility.reject > 0 &&
      s$plausibility.reject <= 1,
    "The shared-direction check needs 0 < cosine < 1, slope >= 0 and power >= 0." =
      s$shared.cosine > 0 && s$shared.cosine < 1 && s$shared.min.slope >= 0 && s$shared.power >= 0 &&
      s$shared.alignment >= 0 && s$shared.alignment <= 1,
    "The AF penalty needs a positive width." = s$af.penalty.width > 0,
    "The AF exclusion needs a number of directions of 0 (off) or more." = s$af.exclude >= 0,
    "The eligibility ramp needs 0 < low < high." = s$eligibility.low > 0 && s$eligibility.low < s$eligibility.high,
    "The plausibility ramp's parts may be 'projection', 'trial' and 'step'." =
      all( s$plausibility.ramp.parts %in% c( "projection", "trial", "step" ) ),
    "The plausibility ramp must be 0 (off) or above 1." = s$plausibility.ramp == 0 || s$plausibility.ramp > 1,
    "The gate ramp must be 0 (off) or above 1." = s$gate.ramp == 0 || s$gate.ramp > 1,
    "The row shrink trust is 0 (off) or a positive multiple of the squared standard error." = s$row.shrink.trust >= 0,
    "The lasso path's tolerance (glasso.tol) must be positive." = s$glasso.tol > 0
  )
  failed <- names( checks )[ !vapply( checks, isTRUE, logical( 1 ) ) ]
  if ( length( failed ) ) stop( failed[ 1 ], call. = FALSE )
  invisible( TRUE )
}


# ---------------------------------------------------------------------------
# Random draws
# ---------------------------------------------------------------------------

# Evaluates `expr` with R's generator seeded by `seed`, leaving the
# generator's state outside as it was: an own stream for one draw, as
# Honeychrome's numpy generators keyed by a seed.
.sc.with.seed <- function( seed, expr ) {
  had <- exists( ".Random.seed", envir = globalenv(), inherits = FALSE )
  old <- if ( had ) get( ".Random.seed", envir = globalenv(), inherits = FALSE ) else NULL
  on.exit( {
    if ( had ) assign( ".Random.seed", old, envir = globalenv() ) else
      if ( exists( ".Random.seed", envir = globalenv(), inherits = FALSE ) ) rm( ".Random.seed", envir = globalenv() )
  } )
  set.seed( seed )
  expr
}

# One integer seed from several keys.
.sc.seed <- function( ... ) {
  keys <- as.numeric( c( ... ) )
  mult <- c( 1, 1000003, 7919, 104729, 15485863 )[ seq_along( keys ) ]
  as.integer( sum( ( keys %% 2147483647 ) * mult ) %% 2147483647 )
}

# Up to k of the integers `idx`, sorted, drawn from the running stream.
.sc.draw <- function( idx, k ) {
  if ( length( idx ) <= k ) return( idx )
  sort( idx[ sample.int( length( idx ), k ) ] )
}

# Stable draws (setting stable.draws). Every subsample and split of the
# stained events follows one fixed random order of the events: `priority`
# holds one uniform number per event, drawn once, and `key` (a purpose
# times 1000 plus a fluorophore) turns that order by a multiple of the
# golden ratio, so each purpose and fluorophore reads its own order from
# the one vector. A set that gains or loses an event then changes its
# subsample by at most one event, where a fresh draw from the changed set
# would replace all of it.
.SC.STREAM <- c( evidence = 1L, lasso = 2L, slopes = 3L, downsample = 4L, smooth = 5L, line = 6L, order = 7L,
                 leakage = 8L, folds = 9L, halves = 10L )
.SC.ORDER.TURN <- 0.6180339887498949

.sc.stream.key <- function( stream, f ) .SC.STREAM[[ stream ]] * 1000L + ( f - 1L )

# The `size` of `members` (indices into `priority`) that come first in the
# order, sorted. Only the members near the front of the order are ranked:
# those below a cut six standard deviations above the subsample's share of
# the set (all of them in the rare case that this leaves too few).
.sc.stable.subsample <- function( members, size, priority, key = 0L ) {
  size <- as.integer( size )
  n <- length( members )
  if ( n <= size ) return( members )
  order <- priority[ members ] + key * .SC.ORDER.TURN
  order <- order - floor( order )
  front <- which( order < ( size + 6 * sqrt( size ) ) / n )
  if ( length( front ) < size ) front <- seq_len( n )
  picked <- front[ order( order[ front ] )[ seq_len( size ) ] ]
  sort( members[ picked ] )
}

# The part (1 to `parts`) each event falls in, from its own place in the
# order: an event keeps its part whichever other events are in the set.
.sc.stable.parts <- function( priority, parts, key = 0L ) {
  order <- priority + key * .SC.ORDER.TURN
  order <- order - floor( order )
  pmin( as.integer( order * parts ), parts - 1L ) + 1L
}

# Eligibility ramp: 0 where `value` is at most `low` times `cut`, 1 from
# `high` times it, and a smooth S-curve in log( value / cut ) between (a half
# at the cut when low and high are reciprocal). 0 when either is not a
# number; a cut of zero or less is passed by any value above it.
.sc.cut.ramp <- function( value, cut, low, high ) {
  if ( !( is.finite( value ) && is.finite( cut ) ) ) return( 0 )
  if ( cut <= 0 ) return( as.numeric( value > cut ) )
  if ( value <= 0 ) return( 0 )
  .fix.smoothstep( log( value / cut ), log( low ), log( high ) )
}


# ---------------------------------------------------------------------------
# Small helpers
# ---------------------------------------------------------------------------

.SC.EPS <- .Machine$double.eps

.sc.unmixing.matrix <- function( design ) solve.default( tcrossprod( design ), design )

.sc.unmix.ols <- function( raw, design ) raw %*% t( .sc.unmixing.matrix( design ) )

.sc.cosine.similarity <- function( spectra ) {
  unit <- spectra / pmax( sqrt( rowSums( spectra^2 ) ), .SC.EPS )
  tcrossprod( unit )
}

.sc.condition.number <- function( spectra ) {
  sv <- svd( spectra, nu = 0, nv = 0 )$d
  round( max( sv ) / max( min( sv ), .SC.EPS ), 2 )
}

# Angle in degrees between matching rows.
.sc.row.angle <- function( a, b ) {
  a <- matrix( a, ncol = if ( is.matrix( a ) ) ncol( a ) else length( a ) )
  b <- matrix( b, ncol = ncol( a ) )
  cs <- rowSums( a * b ) / pmax( sqrt( rowSums( a^2 ) ) * sqrt( rowSums( b^2 ) ), .SC.EPS )
  acos( pmin( pmax( cs, -1 ), 1 ) ) * 180 / pi
}

.sc.normalise.rows <- function( rows ) {
  rows <- pmax( rows, 0 )
  rows / pmax( apply( rows, 1, max ), .SC.EPS )
}

.sc.col.mad <- function( x ) apply( x, 2, stats::mad )

# Closed-form weighted least-squares slope and its standard error.
.sc.weighted.line <- function( x, y, w ) {
  sw <- sum( w )
  xm <- sum( w * x ) / sw
  ym <- sum( w * y ) / sw
  sxx <- sum( w * ( x - xm )^2 )
  if ( !( sxx > 0 ) ) return( c( NA_real_, NA_real_ ) )
  slope <- sum( w * ( x - xm ) * ( y - ym ) ) / sxx
  resid <- y - ( ym - slope * xm + slope * x )
  dof <- length( x ) - 2L
  c( slope, if ( dof > 0 ) sqrt( sum( w * resid^2 ) / dof / sxx ) else NA_real_ )
}

# Least-squares coefficients of `y` on the rows of `basis` (rows x detectors).
.sc.row.amounts <- function( basis, y ) {
  coef <- qr.coef( qr( t( basis ) ), y )
  coef[ !is.finite( coef ) ] <- 0
  coef
}

# Type 7 quantile (numpy's linear method).
.sc.quantile <- function( x, q ) stats::quantile( x, q, names = FALSE, type = 7 )

# 1-based right-closed bins, as cut( include.lowest = TRUE ).
.sc.cut.bins <- function( values, breaks ) {
  pmin( pmax( findInterval( values, breaks, left.open = TRUE ), 1L ), length( breaks ) - 1L )
}


# ---------------------------------------------------------------------------
# Autofluorescence background
# ---------------------------------------------------------------------------

# Background of a run: `basis` (the AF mean row of the main library, or no
# rows without AF) and `af.spectra`, every AF spectrum the events were
# unmixed with, stacked in the order of the projections' af.idx offsets.
.sc.background <- function( libraries, n.detectors ) {
  used <- Filter( function( lib ) !is.null( lib ) && nrow( lib ) > 0L, libraries )
  if ( !length( used ) ) {
    empty <- matrix( 0, 0, n.detectors )
    return( list( basis = empty, af.spectra = empty ) )
  }
  used <- lapply( used, function( lib ) { lib <- as.matrix( lib ); storage.mode( lib ) <- "double"; lib } )
  list( basis = used[[ 1 ]][ 1, , drop = FALSE ], af.spectra = do.call( rbind, used ) )
}

# Several samples' projections as one; `offsets` shift each one's af.idx
# into the stacked library of .sc.background().
.sc.concatenate <- function( projections, offsets = NULL ) {
  if ( !length( projections ) ) stop( "Nothing to concatenate.", call. = FALSE )
  if ( is.null( offsets ) ) offsets <- rep( 0L, length( projections ) )
  list(
    abundance = do.call( rbind, lapply( projections, `[[`, "abundance" ) ),
    residual  = do.call( rbind, lapply( projections, `[[`, "residual" ) ),
    af.scale  = unlist( lapply( projections, `[[`, "af.scale" ), use.names = FALSE ),
    af.idx    = unlist( Map( function( p, o ) ifelse( p$af.idx > 0L, p$af.idx + o, 0L ), projections, offsets ),
                        use.names = FALSE )
  )
}

# Each fluorophore's slope against the events' AF amount about its median,
# both held within their tail quantiles.
.sc.af.trend.slopes <- function( abundance, af.scale, tail = 0.01 ) {
  centre <- stats::median( af.scale )
  lim <- .sc.quantile( af.scale, c( tail, 1 - tail ) )
  x <- pmin( pmax( af.scale, lim[ 1 ] ), lim[ 2 ] ) - centre
  y <- apply( abundance, 2, function( v ) {
    q <- .sc.quantile( v, c( tail, 1 - tail ) )
    v <- pmin( pmax( v, q[ 1 ] ), q[ 2 ] )
    v - stats::median( v )
  } )
  spread <- sum( x * x )
  if ( !( spread > 0 ) ) return( list( slope = rep( 0, ncol( abundance ) ), centre = centre ) )
  list( slope = as.numeric( crossprod( y, x ) ) / spread, centre = centre )
}

# The n leading directions of an AF library (orthonormal rows x detectors).
.sc.af.directions <- function( af.spectra, n ) {
  if ( n <= 0 || !nrow( af.spectra ) ) return( matrix( 0, 0, ncol( af.spectra ) ) )
  unit <- af.spectra / pmax( sqrt( rowSums( af.spectra^2 ) ), .SC.EPS )
  t( svd( unit, nu = 0, nv = min( n, nrow( unit ), ncol( unit ) ) )$v )
}

# `row` with the part of its change from `current` along `directions` taken
# out, non-negative and peak-normalised.
.sc.without.directions <- function( row, current, directions ) {
  if ( !nrow( directions ) ) return( row )
  change <- row - current
  out <- pmax( current + change - as.numeric( crossprod( directions %*% change, directions ) ), 0 )
  peak <- max( out )
  if ( peak > 0 ) out / peak else row
}

.sc.cosine.between <- function( a, b ) {
  na <- sqrt( rowSums( a^2 ) )
  nb <- sqrt( rowSums( b^2 ) )
  tcrossprod( a, b ) / pmax( outer( na, nb ), .SC.EPS )
}

# Per coefficient, how many mutually unrelated sources share a trusted
# slope of the same sign into its channel; 1 where it is not shared.
.sc.shared.counts <- function( marker, trust, cand, cosine, s, aligned = NULL ) {
  counts <- matrix( 1, nrow( marker ), ncol( marker ) )
  groups <- list()
  for ( i in seq_along( cand$src ) ) {
    src <- cand$src[ i ]
    ch <- cand$ch[ i ]
    if ( !is.null( aligned ) && !aligned[ src, ch ] ) next
    if ( trust[ src, ch ] > 0 && abs( marker[ src, ch ] ) >= s$shared.min.slope ) {
      key <- paste( ch, marker[ src, ch ] > 0 )
      groups[[ key ]] <- c( groups[[ key ]], src )
    }
  }
  for ( key in names( groups ) ) {
    members <- groups[[ key ]]
    if ( length( members ) < 2L ) next
    ch <- as.integer( strsplit( key, " " )[[ 1 ]][ 1 ] )
    members <- members[ order( -abs( marker[ members, ch ] ) ) ]
    picked <- integer( 0 )
    for ( m in members ) if ( all( cosine[ m, picked ] < s$shared.cosine ) ) picked <- c( picked, m )
    if ( length( picked ) >= 2L ) counts[ members, ch ] <- length( picked )
  }
  counts
}


# ---------------------------------------------------------------------------
# Positivity boundaries
# ---------------------------------------------------------------------------

# A finite, non-negative, zero-diagonal n x n matrix.
.sc.align.spread <- function( spread, n ) {
  if ( is.null( spread ) ) return( matrix( 0, n, n ) )
  out <- unname( as.matrix( spread ) )
  out[ !is.finite( out ) ] <- 0
  out <- pmax( out, 0 )
  diag( out ) <- 0
  out
}

# Per-event boundaries: the flat threshold widened by
# kappa sqrt( u+ %*% spread + u+^2 %*% square ), up or down.
.sc.spread.thresholds <- function( unmixed, thresholds, spread, kappa, side = "upper", square = NULL ) {
  n <- nrow( unmixed )
  flat <- matrix( thresholds, n, length( thresholds ), byrow = TRUE )
  if ( is.null( spread ) || !( any( spread != 0 ) || ( !is.null( square ) && any( square != 0 ) ) ) ) return( flat )
  bright <- pmax( unmixed, 0 )
  added <- bright %*% spread
  if ( !is.null( square ) ) added <- added + ( bright * bright ) %*% square
  sign <- if ( side == "upper" ) 1 else -1
  flat + sign * kappa * sqrt( pmax( added, 0 ) )
}

.sc.dynamic.range <- function( unmixed, thresholds ) {
  pmax( apply( unmixed, 2, .sc.quantile, q = 0.999 ) - thresholds, .SC.EPS )
}

# Flat upper and lower boundaries from the unstained events.
.sc.thresholds <- function( u0, s ) {
  list( upper = s$unstained.margin * apply( u0, 2, .sc.quantile, q = s$unstained.threshold ),
        lower = s$unstained.margin * apply( u0, 2, .sc.quantile, q = 1 - s$lower.unstained.threshold ) )
}

# Clearly positive events of every source and the weight they earn.
# `priority` (one per event, or NULL) is the negative bound's stable
# subsampling.
.sc.source.evidence <- function( u, u0, thresholds, spread, s, n.events, square = NULL, priority = NULL ) {
  n.fluor <- ncol( u )
  tm <- .sc.spread.thresholds( u, thresholds, spread, s$spread.kappa, square = square )
  tm0 <- .sc.spread.thresholds( u0, thresholds, spread, s$spread.kappa, square = square )
  dyn <- .sc.dynamic.range( u, thresholds )
  bound <- vapply( seq_len( n.fluor ), function( f )
    .fix.negative.bound( u[ , f ], tm[ , f ], s$negative.tail, s$negative.bound.events,
                         priority = priority, key = .sc.stream.key( "evidence", f ) ), numeric( 1 ) )
  t.clear <- pmax( tm, matrix( bound, nrow( u ), n.fluor, byrow = TRUE ) )
  clear <- u > t.clear
  clear0 <- u0 > pmax( tm0, matrix( bound, nrow( u0 ), n.fluor, byrow = TRUE ) )
  dominant <- NULL
  if ( s$source.dominant ) {
    dominant <- .fix.dominance( u, tm, dyn )
    clear <- clear & outer( dominant, seq_len( n.fluor ), "==" )
    clear0 <- clear0 & outer( .fix.dominance( u0, tm0, dyn ), seq_len( n.fluor ), "==" )
  }
  n.clear <- colSums( clear )
  baseline <- colMeans( clear0 ) * n.events
  excess <- n.clear - baseline
  list( t.clear = t.clear, bound = bound, n.clear = n.clear, baseline = baseline, excess = excess,
        weight = .fix.smoothstep( excess, s$source.events.low, s$source.events.high ), dominant = dominant )
}


# ---------------------------------------------------------------------------
# Lines through a source's events
# ---------------------------------------------------------------------------

# The line through the origin a source's events lie on in one target
# channel (the half-sample mode of y / x), with the shares of the events
# within `band` noise SDs of it and of zero.
.sc.line.through <- function( x, y, sd, band ) {
  slope <- .fix.half.sample.mode( y / x )
  if ( !is.finite( slope ) ) return( c( NA_real_, 0, 0 ) )
  reach <- band * sd
  c( slope, mean( abs( y - slope * x ) <= reach ), mean( abs( y ) <= reach ) )
}

# The line most of a tandem's events lie on in its parent's channel, with
# a width read from the events (the SD of the parent over tandem ratio
# about the mode) and the share of the events on it.
.sc.majority.line <- function( x, y, sd, band ) {
  ratio <- sort( y / x )
  slope <- .fix.half.sample.mode( ratio )
  if ( !is.finite( slope ) || length( ratio ) < 4L ) return( c( NA_real_, NA_real_, 0 ) )
  n <- length( ratio )
  half <- ceiling( n / 2 )
  width <- min( ratio[ half:n ] - ratio[ 1:( n - half + 1L ) ] ) / ( 2 * stats::qnorm( 0.75 ) )
  reach <- band * pmax( sd, width * x )
  c( slope, width, mean( abs( y - slope * x ) <= reach ) )
}

# (weight, share) of events' values over their noise SDs: the share more
# than k SDs below zero against its reference, in binomial standard errors.
.sc.tail.weight <- function( z, start, k, low, high, floor ) {
  if ( !length( z ) ) return( c( 1, 0 ) )
  share <- mean( z < -k )
  reference <- max( start, min( 1, 2 * mean( z < 0 ) ) * stats::pnorm( -k ) )
  unit <- max( sqrt( max( reference * ( 1 - reference ), 1 / length( z ) ) / length( z ) ), floor )
  c( 1 - .fix.smoothstep( ( share - reference ) / unit, low, high ), share )
}

# Noise SD expected in a target channel for events of a source at
# brightness x.
.sc.pair.sd <- function( x, floor, line, square ) {
  x <- pmax( x, 0 )
  sqrt( pmax( floor + line * x + square * x * x, .SC.EPS ) )
}


# ---------------------------------------------------------------------------
# Pair slopes of one source
# ---------------------------------------------------------------------------

# Type 7 quantile of the masked values; NA under min.count.
.sc.masked.quantile <- function( values, q, min.count ) {
  if ( length( values ) < max( min.count, 1L ) ) return( NA_real_ )
  .sc.quantile( values, q )
}

.sc.kernel <- function( fun ) {
  requireNamespace( "AutoSpectralRcpp", quietly = TRUE ) &&
    fun %in% getNamespaceExports( "AutoSpectralRcpp" )
}

#' @title Pair Slopes of One Source With Their Diagnostics
#'
#' @description
#' Residual spillover of source `src` into the channels `chans`: the anchored
#' Huber slopes, the share of the source's brightest third that stays
#' negative (`coverage`), and the binned envelope and median lines whose
#' disagreement reports co-expression. Events another fluorophore dominates
#' are dropped first (`source.mask`). Runs in AutoSpectralRcpp when it has
#' `fix_envelope_source_rcpp()` and `use.kernel` is set, else in R, with the
#' same numbers.
#'
#' With `priority` (one per event) the bulk and the bright events are
#' subsampled in that fixed order, turned by `key` (`.sc.stable.subsample()`).
#'
#' @return A list of per-channel vectors, or NULL when too few events
#'   remain.
#'
#' @noRd
.sc.envelope.slopes <- function( u, tm, ntm, t.clear, src, chans, spread.var, neg.var, source.mask, start, s,
                                 priority = NULL, key = 0L ) {
  m <- length( chans )
  x <- u[ , src ]
  t.source <- t.clear[ , src ]
  keep <- if ( is.null( source.mask ) ) seq_along( x ) else which( source.mask | x <= t.source )
  x <- x[ keep ]
  t.source <- t.source[ keep ]
  if ( !is.null( priority ) ) priority <- priority[ keep ]
  n <- length( x )
  if ( n < s$min.negative.events ) return( NULL )

  seed <- sample.int( .Machine$integer.max, 1L )
  floor.n <- max( as.integer( s$min.bin.negative ), 3L )
  pos <- x > t.source
  bright <- which( pos )
  bulk <- which( !pos )
  if ( m == 0L || length( bright ) < floor.n || length( bulk ) < floor.n ) {
    bright <- bulk <- integer( 0 )
  } else if ( !is.null( priority ) ) {
    bulk <- .sc.stable.subsample( bulk, s$max.truncated.events, priority, key )
    bright <- .sc.stable.subsample( bright, s$max.truncated.events, priority, key )
  } else {
    picked <- .sc.with.seed( seed, list( bulk = .sc.draw( bulk, s$max.truncated.events ),
                                         bright = .sc.draw( bright, s$max.truncated.events ) ) )
    bulk <- picked$bulk
    bright <- picked$bright
  }

  n.pos <- sum( pos )
  top <- integer( 0 )
  if ( n.pos >= s$min.bin.negative ) {
    pos.local <- which( pos )
    top <- pos.local[ x[ pos.local ] >= .sc.quantile( x[ pos.local ], 2 / 3 ) ]
    if ( length( top ) < s$min.bin.negative ) top <- integer( 0 )
  }

  groups <- list()
  centre <- NULL
  binned <- !( n.pos < s$min.negative.events || sum( !pos ) < s$min.bin.negative )
  if ( binned ) {
    brk <- unique( .sc.quantile( x[ pos ], seq( 0, 1, length.out = s$n.levels.pair + 1L ) ) )
    binned <- length( brk ) >= 4L
  }
  if ( binned ) {
    pos.idx <- which( pos )
    bin.of <- .sc.cut.bins( x[ pos.idx ], brk )
    bins <- sort( unique( bin.of ) )
    binned <- length( bins ) >= 5L
  }
  if ( binned ) {
    groups <- lapply( bins, function( b ) pos.idx[ bin.of == b ] )
    centre <- vapply( groups, function( g ) stats::median( x[ g ] ), numeric( 1 ) )
  }
  corrected <- s$disagreement.reference == "envelope_corrected"
  n.bins <- length( groups )

  if ( isTRUE( s$use.kernel ) && .sc.kernel( "fix_envelope_source_rcpp" ) ) {
    ev <- function( local ) as.integer( keep[ local ] - 1L )
    k <- AutoSpectralRcpp::fix_envelope_source_rcpp(
      u = u, tm = tm, ntm = ntm, src = as.integer( src - 1L ), chans = as.integer( chans - 1L ),
      bright = ev( bright ), bulk = ev( bulk ), start_slope = as.numeric( start ),
      max_coefficient = s$max.coefficient, max_mask_passes = as.integer( s$max.mask.passes ),
      mask_tolerance = s$mask.tolerance, min_count = floor.n, k = s$huber.k,
      max_iter = as.integer( s$huber.max.iter ), tol = s$huber.tol, top = ev( top ),
      bin_events = ev( unlist( groups ) ), bin_offsets = as.integer( c( 0L, cumsum( lengths( groups ) ) ) ),
      compare_q = s$compare.quantile, envelope_q = s$envelope.quantile, scale_q = s$envelope.scale.quantile,
      want_scale = corrected, min_bin_negative = as.integer( s$min.bin.negative ),
      span_events = if ( binned ) integer( 0 ) else ev( seq_len( n ) ),
      n_threads = as.integer( max( s$n.threads, 1L ) ) )
    slope.t <- k$slope
    out <- list( slope.anchored = slope.t, n = k$n, se.fit = k$se, coverage = k$coverage, span = k$span )
    neg.n <- k$neg_n
    med.val <- k$med
    env.val <- k$env
    scale.val <- if ( corrected ) k$scale else NULL
  } else {
    Y <- u[ keep, chans, drop = FALSE ]
    Tt <- tm[ keep, chans, drop = FALSE ]
    if ( length( bright ) ) {
      a <- .fix.anchored.r( x[ bright ], Y[ bright, , drop = FALSE ], Tt[ bright, , drop = FALSE ],
                            if ( is.null( ntm ) ) NULL else ntm[ keep[ bright ], chans, drop = FALSE ],
                            x[ bulk ], Y[ bulk, , drop = FALSE ], Tt[ bulk, , drop = FALSE ], as.numeric( start ),
                            floor.n, s$max.coefficient, s$max.mask.passes, s$mask.tolerance,
                            k = s$huber.k, max.iter = s$huber.max.iter, tol = s$huber.tol )
    } else {
      a <- list( slope = rep( NA_real_, m ), n = integer( m ), se = rep( NA_real_, m ) )
    }
    slope.t <- a$slope
    slope.mask <- ifelse( is.finite( slope.t ) & abs( slope.t ) <= s$max.coefficient, slope.t, 0 )
    neg <- ( Y - outer( x, slope.mask ) ) < Tt
    coverage <- if ( length( top ) ) colMeans( neg[ top, , drop = FALSE ] ) else rep( 1, m )
    span <- rep( 0, m )
    if ( !binned ) span <- vapply( seq_len( m ), function( j ) {
      sel <- x[ neg[ , j ] ]
      if ( length( sel ) > 1L ) diff( range( sel ) ) else 0 }, numeric( 1 ) )
    out <- list( slope.anchored = slope.t, n = a$n, se.fit = a$se, coverage = coverage, span = span )
    neg.n <- med.val <- env.val <- matrix( NA_real_, n.bins, m )
    scale.val <- if ( corrected ) matrix( NA_real_, n.bins, m ) else NULL
    for ( b in seq_len( n.bins ) ) {
      g <- groups[[ b ]]
      for ( j in seq_len( m ) ) {
        yg <- Y[ g, j ]
        ng <- yg[ neg[ g, j ] ]
        neg.n[ b, j ] <- length( ng )
        med.val[ b, j ] <- .sc.quantile( yg, s$compare.quantile )
        env.val[ b, j ] <- .sc.masked.quantile( ng, s$envelope.quantile, s$min.bin.negative )
        if ( corrected ) scale.val[ b, j ] <- .sc.masked.quantile( ng, s$envelope.scale.quantile, s$min.bin.negative )
      }
    }
  }
  out <- c( out, list( slope = rep( NA_real_, m ), se = rep( NA_real_, m ), slope.alt = rep( NA_real_, m ),
                       disagreement = rep( NA_real_, m ), noise = sqrt( pmax( neg.var, 0 ) ), n.positive = n.pos ) )
  if ( !binned ) return( out )
  .sc.envelope.lines( out, centre, lengths( groups ), neg.n, med.val, env.val, scale.val, spread.var, neg.var,
                      slope.t, s )
}

# The binned lines from the per-bin values (bins x targets): the envelope
# line (slope, se), the median line (slope.alt), their disagreement and the
# span of the bin centres.
.sc.envelope.lines <- function( out, centre, bin.n, neg.n, med.val, env.val, scale.val, spread.var, neg.var,
                                slope.t, s ) {
  m <- ncol( neg.n )
  usable <- neg.n >= s$min.bin.negative
  sd.bin <- sqrt( pmax( outer( pmax( centre, 0 ), spread.var ) + matrix( neg.var, length( centre ), m, byrow = TRUE ),
                        0 ) )
  z <- if ( s$spread.addback ) -stats::qnorm( c( s$envelope.quantile, s$compare.quantile ) ) else c( 0, 0 )
  var.floor <- pmax( sd.bin^2, .SC.EPS )
  w.env <- neg.n / var.floor
  w.cmp <- bin.n / var.floor
  fit <- function( value, weight ) {
    res <- vapply( seq_len( m ), function( j ) {
      ok <- usable[ , j ] & is.finite( value[ , j ] )
      if ( sum( ok ) < 4L ) return( c( NA_real_, NA_real_ ) )
      .sc.weighted.line( centre[ ok ], value[ ok, j ], weight[ ok, j ] )
    }, numeric( 2 ) )
    list( slope = res[ 1, ], se = res[ 2, ] )
  }
  env <- fit( env.val + z[ 1 ] * sd.bin, w.env )
  cmp <- fit( med.val + z[ 2 ] * sd.bin, w.cmp )
  out$slope <- env$slope
  out$se <- env$se
  out$slope.alt <- cmp$slope
  ref <- switch( s$disagreement.reference,
    envelope = env$slope,
    anchored = ifelse( is.finite( slope.t ) & abs( slope.t ) <= s$max.coefficient, slope.t, NA_real_ ),
    envelope_corrected = {
      zz <- -stats::qnorm( c( s$envelope.quantile, s$envelope.scale.quantile ) )
      fit( env.val + zz[ 1 ] * ( scale.val - env.val ) / ( zz[ 1 ] - zz[ 2 ] ), w.env )$slope
    } )
  out$disagreement <- abs( ref - cmp$slope ) / ( abs( ref ) + abs( cmp$slope ) + .SC.EPS )
  out$span <- rep( max( centre ) - min( centre ), m )
  out
}


# ---------------------------------------------------------------------------
# Joint lasso
# ---------------------------------------------------------------------------

# Coefficients (sources x penalties) of the lasso path on the Gram matrix
# `gram` (Z'Z) and `xy` (Z'y) of standardised sources, by cyclic coordinate
# descent warm-started down the penalties `alphas` (lambda times the number
# of events). Each penalty is solved until its duality gap falls under `tol`
# times `y.norm2` (the centred target's sum of squares), the gap being read
# once a sweep changes no coefficient by more than `tol` of the largest:
# scikit-learn's objective and stopping rule. Runs in AutoSpectralRcpp when
# it has fix_lasso_gap_path_rcpp(), with the same numbers.
.sc.lasso.cd <- function( gram, xy, alphas, y.norm2, tol, max.iter = 10000L ) {
  if ( .sc.kernel( "fix_lasso_gap_path_rcpp" ) )
    return( AutoSpectralRcpp::fix_lasso_gap_path_rcpp( gram, as.numeric( xy ), as.numeric( alphas ), y.norm2, tol,
                                                       as.integer( max.iter ) ) )
  p <- length( xy )
  path <- matrix( 0, p, length( alphas ) )
  w <- h <- numeric( p )   # h: gram %*% w
  gap.tol <- tol * y.norm2
  for ( l in seq_along( alphas ) ) {
    alpha <- alphas[ l ]
    for ( sweep in seq_len( max.iter ) ) {
      w.max <- d.w.max <- 0
      for ( a in seq_len( p ) ) {
        diag.a <- gram[ a, a ]
        if ( diag.a == 0 ) next
        before <- w[ a ]
        if ( before != 0 ) h <- h - before * gram[ , a ]
        pull <- xy[ a ] - h[ a ]
        size <- abs( pull ) - alpha
        now <- if ( size > 0 ) sign( pull ) * size / diag.a else 0
        w[ a ] <- now
        if ( now != 0 ) h <- h + now * gram[ , a ]
        d.w.max <- max( d.w.max, abs( now - before ) )
        w.max <- max( w.max, abs( now ) )
      }
      if ( w.max == 0 || d.w.max / w.max <= tol || sweep == max.iter ) {
        q.dot.w <- sum( w * xy )
        r.norm2 <- y.norm2 + sum( w * h ) - 2 * q.dot.w
        dual <- max( abs( xy - h ) )
        shrink <- 1
        gap <- r.norm2
        if ( dual > alpha ) {
          shrink <- alpha / dual
          gap <- 0.5 * ( r.norm2 + r.norm2 * shrink * shrink )
        }
        gap <- gap + alpha * sum( abs( w ) ) - shrink * y.norm2 + shrink * q.dot.w
        if ( gap < gap.tol ) break
      }
    }
    path[ , l ] <- w
  }
  path
}

# Lasso path of y on X with centred, standardised predictors and an
# unpenalised intercept: minimises ||y - a - Z b||^2 / 2n + lambda |b|_1.
# `lambdas` NULL builds the path from lambda.max down. `tol` is the duality
# gap each penalty is solved to, as a share of the sum of squares of y.
.sc.lasso.path <- function( X, y, lambdas, n.lambda, lambda.min.ratio, tol = 1e-4 ) {
  n <- nrow( X )
  p <- ncol( X )
  x.centre <- colMeans( X )
  y.mean <- mean( y )
  xc <- sweep( X, 2, x.centre, "-" )
  yc <- y - y.mean
  x.scale <- sqrt( colMeans( xc * xc ) )
  x.scale[ !( x.scale > 0 ) ] <- 1
  z <- sweep( xc, 2, x.scale, "/" )
  xy <- as.numeric( crossprod( z, yc ) )
  built <- is.null( lambdas )
  if ( built ) {
    lambda.max <- max( abs( xy ) ) / n
    if ( !is.finite( lambda.max ) || lambda.max <= 0 )
      return( list( lambda = rep( 0, n.lambda ), beta = matrix( 0, p, n.lambda ), intercept = rep( y.mean, n.lambda ) ) )
    lambdas <- lambda.max * lambda.min.ratio^seq( 0, 1, length.out = n.lambda )
  }
  beta <- .sc.lasso.cd( crossprod( z ), xy, lambdas * n, sum( yc * yc ), tol ) / x.scale
  # at the largest penalty no source enters: zero by definition, not left to rounding
  if ( built ) beta[ , 1 ] <- 0
  list( lambda = lambdas, beta = beta, intercept = y.mean - as.numeric( x.centre %*% beta ) )
}

# One row of the residual spillover matrix by neighbourhood-selection lasso:
# the largest lambda giving up no more than glasso.margin.frac of the
# split-half holdout's error reduction, refitted by least squares on its
# selection (glasso.refit). `half` (0 or 1 per event) names the two halves;
# by default every other event.
#
# With `with.share` the result is list( beta, share ): for every source, the
# share of the fits that keep it, over the fit on all events and on each
# half, at the chosen lambda and its two neighbours on the grid. A source
# kept by some of those fits but not by the chosen one gets its coefficient
# from least squares (centred, no intercept column) on every source any of
# them keeps, so its size can be compared with the pair slope.
.sc.glasso.row <- function( X, y, s, half = NULL, with.share = FALSE ) {
  full <- .sc.lasso.path( X, y, NULL, s$glasso.n.lambda, s$glasso.lambda.min.ratio, s$glasso.tol )
  grid <- full$lambda
  if ( !any( grid > 0 ) ) {
    if ( with.share ) return( list( beta = rep( 0, ncol( X ) ), share = rep( 0, ncol( X ) ) ) )
    return( rep( 0, ncol( X ) ) )
  }
  if ( is.null( half ) ) half <- ( seq_along( y ) - 1L ) %% 2L
  half.paths <- list()
  holdout <- function( train, test ) {
    fit <- .sc.lasso.path( X[ train, , drop = FALSE ], y[ train ], grid, s$glasso.n.lambda, s$glasso.lambda.min.ratio,
                           s$glasso.tol )
    half.paths[[ length( half.paths ) + 1L ]] <<- fit$beta
    pred <- X[ test, , drop = FALSE ] %*% fit$beta + matrix( fit$intercept, sum( test ), length( grid ), byrow = TRUE )
    colMeans( ( y[ test ] - pred )^2 )
  }
  total <- holdout( half == 0L, half == 1L ) + holdout( half == 1L, half == 0L )
  best <- which.min( total )
  reduction <- total[ 1 ] - total[ best ]
  tolerated <- if ( !( is.finite( reduction ) && reduction > 0 ) ) rep( TRUE, length( total ) ) else
    total <= total[ best ] + s$glasso.margin.frac * reduction
  li <- which( tolerated )[ which.max( grid[ tolerated ] ) ]
  beta <- full$beta[ , li ]
  support <- which( beta != 0 )
  if ( s$glasso.refit && length( support ) ) {
    coef <- qr.coef( qr( cbind( 1, X[ , support, drop = FALSE ] ) ), y )[ -1L ]
    coef[ !is.finite( coef ) ] <- 0
    beta[ support ] <- coef
  }
  if ( !with.share ) return( beta )
  near <- intersect( li + -1:1, seq_along( grid ) )
  paths <- c( list( full$beta ), half.paths )
  kept <- do.call( cbind, lapply( paths, function( path ) path[ , near, drop = FALSE ] != 0 ) )
  share <- rowMeans( kept )
  some <- which( share > 0 )
  extra <- !some %in% support
  if ( any( extra ) ) {
    centred <- sweep( X[ , some, drop = FALSE ], 2, colMeans( X[ , some, drop = FALSE ] ), "-" )
    fitted <- qr.coef( qr( crossprod( centred ) ), crossprod( centred, y - mean( y ) ) )
    fitted[ !is.finite( fitted ) ] <- 0
    beta[ some[ extra ] ] <- fitted[ extra ]
  }
  list( beta = beta, share = share )
}

# .sc.glasso.matrix() for every target in AutoSpectralRcpp's
# fix_glasso_targets_rcpp(), for the events' fixed random order with the
# share of the fits. Returns list( beta, share ) (source x target) and
# `left`, the targets the kernel could not solve, for the caller to fit.
#
# The kernel reads the events in place and makes every fit of a target from
# one pass over its subsample: the sums and cross-products of the
# fluorophores over the events of even and of odd index give the path on
# all events, the path on each half and each half's error on the other
# half's path. The path is .sc.lasso.cd()'s, solved to glasso.tol. Solved
# tightly (glasso.tol of 1e-10 or less) the path has one solution and the
# kernel's coefficients and shares are R's to about 1e-13 (the refits solve
# the normal equations). At 1e-4 a path is stopped while sources at the
# edge of the fit are still entering and leaving, so the two can differ on
# some targets by a source kept in one more or one fewer of the fits.
.sc.glasso.kernel <- function( u, tm, lifted, thresholds, neg.var, s, priority ) {
  n.fluor <- ncol( u )
  k <- AutoSpectralRcpp::fix_glasso_targets_rcpp(
    u = u, tm = tm, lifted = lifted, priority = as.numeric( priority ),
    min_negative = as.integer( s$min.negative.events ), max_events = as.integer( s$max.truncated.events ),
    max_passes = as.integer( s$max.mask.passes ), mask_tolerance = s$mask.tolerance,
    n_lambda = as.integer( s$glasso.n.lambda ), lambda_min_ratio = s$glasso.lambda.min.ratio,
    margin_frac = s$glasso.margin.frac, refit = isTRUE( s$glasso.refit ), tolerance = s$glasso.tolerance,
    max_coefficient = s$max.coefficient, cd_tol = s$glasso.tol, cd_max_iter = 10000L,
    key_base = .SC.STREAM[[ "lasso" ]] * 1000, order_turn = .SC.ORDER.TURN,
    n_threads = as.integer( max( s$n.threads, 1L ) ) )
  beta <- k$beta
  kept.in <- k$share
  for ( t in which( k$status != 2L ) ) {
    noise <- sqrt( max( neg.var[ t ], 0 ) )
    for ( src in which( beta[ , t ] != 0 ) ) {
      span <- k$span[ src, t ]
      span.cut <- s$min.span * abs( thresholds[ src ] )
      rise.cut <- s$min.rise * noise
      if ( s$eligibility.ramp ) {
        kept.in[ src, t ] <- kept.in[ src, t ] *
          .sc.cut.ramp( span, span.cut, s$eligibility.low, s$eligibility.high ) *
          .sc.cut.ramp( abs( beta[ src, t ] ) * span, rise.cut, s$eligibility.low, s$eligibility.high )
        if ( kept.in[ src, t ] <= 0 ) beta[ src, t ] <- 0
      } else if ( !( span > span.cut && abs( beta[ src, t ] ) * span >= rise.cut ) ) {
        beta[ src, t ] <- 0
      }
    }
  }
  kept.in[ beta == 0 ] <- 0
  left <- which( k$status == 2L )
  beta[ , left ] <- 0
  kept.in[ , left ] <- 0
  list( beta = beta, share = kept.in, left = left )
}

# Residual spillover matrix (source x target) by the joint lasso of each
# target's negative events on every other fluorophore; `warm` (source x
# target slopes) is removed from the first negativity mask.
#
# With `priority` (one per event) the target-negative events are subsampled
# in that fixed order and the lasso's two halves are the events of even and
# of odd index. With `with.share` the matrix carries attribute "share"
# (source x target): the share of the lasso's fits that keep each pair
# (.sc.glasso.row()). The negativity mask then removes each coefficient
# times its share, and with eligibility.ramp the span and rise tests scale
# the share along their ramps where otherwise they zero the coefficient.
# With both, lasso.kernel and use.kernel the targets are fitted in
# AutoSpectralRcpp when it has the kernel (.sc.glasso.kernel()).
.sc.glasso.matrix <- function( u, tm, thresholds, neg.var, s, warm = NULL, priority = NULL, with.share = FALSE ) {
  n.fluor <- ncol( u )
  out <- matrix( 0, n.fluor, n.fluor )
  share.out <- if ( with.share ) matrix( 0, n.fluor, n.fluor ) else NULL
  lifted.all <- NULL
  if ( !is.null( warm ) ) {
    warm.off <- warm
    diag( warm.off ) <- 0
    lifted.all <- u %*% warm.off
  }
  targets <- seq_len( n.fluor )
  if ( isTRUE( s$use.kernel ) && isTRUE( s$lasso.kernel ) && !is.null( priority ) && with.share &&
       .sc.kernel( "fix_glasso_targets_rcpp" ) ) {
    fitted <- .sc.glasso.kernel( u, tm, lifted.all, thresholds, neg.var, s, priority )
    out <- fitted$beta
    share.out <- fitted$share
    targets <- fitted$left
  }
  for ( t in targets ) {
    sources <- setdiff( seq_len( n.fluor ), t )
    lifted <- if ( is.null( lifted.all ) ) 0 else lifted.all[ , t ]
    neg.mask <- u[ , t ] - lifted <= tm[ , t ]
    neg <- which( neg.mask )
    if ( length( neg ) < s$min.negative.events ) next
    beta <- kept.in <- NULL
    for ( p in seq_len( max( as.integer( s$max.mask.passes ), 1L ) ) ) {
      idx <- if ( is.null( priority ) ) .sc.draw( neg, s$max.truncated.events ) else
        .sc.stable.subsample( neg, s$max.truncated.events, priority, .sc.stream.key( "lasso", t ) )
      fit <- .sc.glasso.row( u[ idx, sources, drop = FALSE ], u[ idx, t ], s,
                             half = if ( is.null( priority ) ) NULL else ( idx - 1L ) %% 2L, with.share = with.share )
      b <- if ( with.share ) fit$beta else fit
      b[ !is.finite( b ) | abs( b ) < s$glasso.tolerance | abs( b ) > s$max.coefficient ] <- 0
      beta <- b
      b.mask <- b
      if ( with.share ) {
        kept.in <- ifelse( b != 0, fit$share, 0 )
        b.mask <- b * kept.in
      }
      nxt.mask <- u[ , t ] - as.numeric( u[ , sources, drop = FALSE ] %*% b.mask ) <= tm[ , t ]
      if ( sum( nxt.mask ) < s$min.negative.events ) break
      settled <- sum( xor( neg.mask, nxt.mask ) ) / max( length( neg ), 1L ) <= s$mask.tolerance
      neg.mask <- nxt.mask
      neg <- which( nxt.mask )
      if ( settled ) break
    }
    noise <- sqrt( max( neg.var[ t ], 0 ) )
    for ( k in which( beta != 0 ) ) {
      span <- if ( length( neg ) > 1L ) diff( range( u[ neg, sources[ k ] ] ) ) else 0
      span.cut <- s$min.span * abs( thresholds[ sources[ k ] ] )
      rise.cut <- s$min.rise * noise
      if ( !is.null( kept.in ) && s$eligibility.ramp ) {
        kept.in[ k ] <- kept.in[ k ] *
          .sc.cut.ramp( span, span.cut, s$eligibility.low, s$eligibility.high ) *
          .sc.cut.ramp( abs( beta[ k ] ) * span, rise.cut, s$eligibility.low, s$eligibility.high )
        if ( kept.in[ k ] <= 0 ) beta[ k ] <- 0
      } else if ( !( span > span.cut && abs( beta[ k ] ) * span >= rise.cut ) ) {
        beta[ k ] <- 0
      }
    }
    out[ sources, t ] <- beta
    if ( with.share ) share.out[ sources, t ] <- ifelse( beta != 0, kept.in, 0 )
  }
  if ( with.share ) attr( out, "share" ) <- share.out
  out
}


# ---------------------------------------------------------------------------
# Phase two gates
# ---------------------------------------------------------------------------

# Relative change of the OLS residual sum of squares of `raw` when the design
# changes; NA without events or residual. Subsampled as .fix.leakage().
.sc.residual.change <- function( raw, design, design.trial, seed, max.events = 20000L, priority = NULL, key = 0L ) {
  if ( !nrow( raw ) ) return( NA_real_ )
  if ( nrow( raw ) > max.events ) {
    rows <- if ( is.null( priority ) ) .sc.with.seed( seed, sample.int( nrow( raw ), max.events ) ) else
      .sc.stable.subsample( seq_len( nrow( raw ) ), max.events, priority, key )
    raw <- raw[ rows, , drop = FALSE ]
  }
  rss <- function( d ) { r <- raw - .sc.unmix.ols( raw, d ) %*% d; sum( r * r ) }
  before <- rss( design )
  if ( !( before > 0 ) ) return( NA_real_ )
  rss( design.trial ) / before - 1
}

# First acceptance gate a re-measured row fails, or NA. The fit and the
# offset are refused past `reach` times their cuts (`gate.ramp`, which scales
# the row's step between the two; 1 otherwise).
.sc.reject.reason <- function( st, threshold, s, reach = 1 ) {
  if ( st$x.span <= s$min.span * abs( threshold ) ) return( "span" )
  et <- st$explained.total
  if ( !is.finite( et ) || et < s$min.explained || et > s$max.explained ) return( "explained" )
  if ( st$resid.rel > reach * s$max.resid ) return( "fit" )
  if ( st$intercept.rel > reach * s$max.intercept ) return( "offset" )
  if ( is.finite( st$bg.align ) && st$bg.align < s$min.bg.align ) return( "background.confound" )
  if ( st$clamp.frac > s$max.clamp.frac ) return( "negative.mass" )
  if ( st$deg.change > s$max.angle ) return( "angle" )
  if ( is.finite( st$anchor.rel ) && st$anchor.rel > s$max.anchor ) return( "background" )
  if ( st$vif.target > s$max.vif ) return( "collinear" )
  if ( st$peak.new != st$peak.curr && st$peak.new.rel < s$peak.shift.min.rel ) return( "peak.shift" )
  NA_character_
}

# A data frame from a list of rows (named lists with the same keys).
.sc.log.frame <- function( rows ) {
  rows <- Filter( Negate( is.null ), rows )
  if ( !length( rows ) ) return( data.frame() )
  keys <- names( rows[[ 1 ]] )
  cols <- lapply( keys, function( k ) unlist( lapply( rows, function( r ) {
    v <- r[[ k ]]
    if ( is.null( v ) || !length( v ) ) NA else v[ 1 ] } ) ) )
  names( cols ) <- keys
  as.data.frame( cols, stringsAsFactors = FALSE, optional = TRUE )
}


# ---------------------------------------------------------------------------
# One run
# ---------------------------------------------------------------------------

#' @title One Spectral Correction Run on Projected Events
#'
#' @description
#' Corrects in-span reference error from fully stained events already
#' unmixed by per-cell AF (see the file header for the method).
#'
#' @param spectra Fluorophores x detectors, no AF row, named.
#' @param unstained,stained Projections: `abundance` (events x
#'   fluorophores, uncompensated), `residual` (raw less each event's AF),
#'   `af.idx` (1-based into the background's AF spectra, 0 for none) and
#'   `af.scale`.
#' @param background From `.sc.background()`.
#' @param s Settings from `.sc.settings()`.
#' @param spread Source x target spread or NULL.
#' @param pair.noise Optional list( line, square ) of the controls' spread
#'   in two terms (source x target).
#' @param tandems Named character vector, tandem -> parent.
#' @param reference Rows the plausibility bounds are measured from.
#' @param majority.taken Tandems whose majority line has been taken.
#' @param variants Optional spectral variants for the leakage prior.
#' @param true.spectra Optional ground truth, diagnostic only.
#' @param box.ramp Above 1, the plausibility box holds a detector back along
#'   a ramp from its bound to this multiple of it
#'   (`.fix.clip.to.plausible()`) and refuses no row; `.sc.smooth()` passes
#'   `plausibility.ramp` in the rounds whose gates are lifted.
#'
#' @return A list of class `autospectral.fix` (see `fix.my.unmix()`).
#'
#' @noRd
.sc.fix <- function( spectra, unstained, stained, background, s, spread = NULL, pair.noise = NULL,
                     tandems = NULL, reference = NULL, majority.taken = character( 0 ), variants = NULL,
                     true.spectra = NULL, progress = NULL, box.ramp = 0 ) {

  say <- if ( is.null( progress ) ) function( text ) NULL else progress
  fnames <- rownames( spectra )
  n.fluor <- length( fnames )
  if ( n.fluor < 2L ) stop( "At least two panel fluorophores are required.", call. = FALSE )
  det.names <- colnames( spectra )
  spectra.fluor <- unname( spectra )
  fixed.names <- as.character( s$fixed.fluorophores )
  unknown <- setdiff( fixed.names, fnames )
  if ( length( unknown ) )
    warning( "Fluorophores to keep fixed not in the panel, ignored: ", paste( unknown, collapse = ", " ), call. = FALSE )
  fixed <- fnames %in% fixed.names
  excluded <- if ( s$exclude.fixed.targets ) fixed else rep( FALSE, n.fluor )
  kept <- which( !excluded )
  for ( fit in list( stained, unstained ) ) {
    if ( ncol( fit$residual ) != ncol( spectra ) )
      stop( "The spectra and the spectral channels of the data do not match.", call. = FALSE )
    if ( ncol( fit$abundance ) != n.fluor )
      stop( "The events were not unmixed with the panel's fluorophores.", call. = FALSE )
  }
  if ( !nrow( stained$abundance ) || nrow( unstained$abundance ) < 3L )
    stop( "Spectral correction needs fully stained and unstained events.", call. = FALSE )
  if ( s$multivariate && s$update.spectra && s$n.levels < n.fluor + 3L )
    stop( "The joint signature fit needs at least ", n.fluor + 3L, " abundance bins for ", n.fluor,
          " fluorophores; raise n.levels.", call. = FALSE )

  had.seed <- exists( ".Random.seed", envir = globalenv(), inherits = FALSE )
  old.seed <- if ( had.seed ) get( ".Random.seed", envir = globalenv(), inherits = FALSE ) else NULL
  on.exit( if ( had.seed ) assign( ".Random.seed", old.seed, envir = globalenv() ), add = TRUE )
  set.seed( s$seed )

  spread.fl <- if ( is.null( spread ) ) NULL else .sc.align.spread( spread, n.fluor )
  noise.line <- .sc.align.spread( if ( is.null( pair.noise ) ) spread.fl else pair.noise$line, n.fluor )
  noise.square <- .sc.align.spread( if ( is.null( pair.noise ) ) NULL else pair.noise$square, n.fluor )
  bound.line <- spread.fl
  bound.square <- NULL
  if ( s$fitted.boundaries && !is.null( pair.noise ) ) {
    bound.line <- noise.line
    bound.square <- noise.square
  }

  bg <- background
  if ( ncol( bg$basis ) != ncol( spectra ) )
    stop( "The AF background and the spectra have different detectors.", call. = FALSE )
  design <- rbind( bg$basis, spectra.fluor )
  if ( nrow( design ) > ncol( design ) )
    stop( "The AF mean plus the panel exceeds the detector count.", call. = FALSE )
  k.bg <- nrow( bg$basis )

  reference <- if ( is.null( reference ) ) spectra.fluor else unname( as.matrix( reference ) )
  if ( !identical( dim( reference ), dim( spectra.fluor ) ) )
    stop( "The reference spectra must match the panel spectra.", call. = FALSE )
  reference <- reference / pmax( apply( reference, 1, max ), .SC.EPS )
  plausible <- s$plausibility.ratio > 0
  box.trial <- plausible && ( !( box.ramp > 1 ) || "trial" %in% s$plausibility.ramp.parts )
  allow <- if ( plausible ) .fix.plausible.change( reference, s$plausibility.ratio, s$plausibility.floor ) else NULL
  ref.cosine <- if ( s$shared.direction ) .sc.cosine.similarity( reference ) else NULL
  af.out <- .sc.af.directions( bg$af.spectra, s$af.exclude )
  dye.af <- if ( s$af.penalty ) vapply( seq_len( n.fluor ), function( i )
    .fix.af.likeness( reference[ i, ], bg$af.spectra ), numeric( 1 ) ) else NULL

  prior <- NULL
  if ( s$leakage.prior && !is.null( variants ) )
    prior <- tryCatch( get.variant.leakage.prior( spectra, variants, extra.rows = bg$basis, af.name = .SC.AF.NAME,
                                                  span.fraction = s$span.fraction, verbose = FALSE ),
                       error = function( e ) NULL )

  # the joint lasso over the channels that are not excluded (zero rows and
  # columns for those), with glasso.share the share of the lasso's fits
  # that keep each pair (else NULL)
  joint.lasso <- function( u, tm, thresholds, neg.var, warm = NULL ) {
    if ( !any( excluded ) ) {
      out <- .sc.glasso.matrix( u, tm, thresholds, neg.var, s, warm, draw.order, s$glasso.share )
      return( list( joint = out[ , , drop = FALSE ], share = attr( out, "share" ) ) )
    }
    out <- matrix( 0, n.fluor, n.fluor )
    share <- if ( s$glasso.share ) matrix( 0, n.fluor, n.fluor ) else NULL
    if ( length( kept ) < 2L ) return( list( joint = out, share = share ) )
    fit <- .sc.glasso.matrix( u[ , kept, drop = FALSE ], tm[ , kept, drop = FALSE ], thresholds[ kept ],
                              neg.var[ kept ], s, if ( is.null( warm ) ) NULL else warm[ kept, kept ],
                              draw.order, s$glasso.share )
    out[ kept, kept ] <- fit
    if ( s$glasso.share ) share[ kept, kept ] <- attr( fit, "share" )
    list( joint = out, share = share )
  }

  stained.fit <- stained
  n.events <- nrow( stained$abundance )
  if ( s$downsample > 0 && s$downsample < n.events ) {
    thr.rough <- s$unstained.margin * apply( unstained$abundance, 2, .sc.quantile, q = s$unstained.threshold )
    tm.rough <- .sc.spread.thresholds( stained$abundance, thr.rough, bound.line, s$spread.kappa, square = bound.square )
    keep <- .fix.stratified.sample( stained$abundance, thr.rough, tm.rough, as.integer( s$downsample ),
                                    s$downsample.background.frac, s$downsample.min.stratum )
    stained.fit <- list( abundance = stained$abundance[ keep, , drop = FALSE ],
                         residual = stained$residual[ keep, , drop = FALSE ], af.idx = stained$af.idx[ keep ],
                         af.scale = stained$af.scale[ keep ] )
  }
  # stable.draws: one uniform number per event, drawn once, that every
  # subsample and split of the events is read from
  draw.order <- if ( s$stable.draws )
    .sc.with.seed( .sc.seed( s$seed, .SC.STREAM[[ "order" ]] ), stats::runif( nrow( stained.fit$abundance ) ) ) else NULL

  parent.of <- rep( NA_integer_, n.fluor )
  for ( tandem in names( tandems ) ) {
    i <- match( tandem, fnames )
    j <- match( tandems[[ tandem ]], fnames )
    if ( !is.na( i ) && !is.na( j ) && i != j ) parent.of[ i ] <- j
  }
  free <- if ( s$tandem.parent.free ) parent.of else NULL

  # ---- phase one ----------------------------------------------------------
  eye <- diag( n.fluor )
  off.diag <- eye == 0
  spill <- eye
  trust <- eye
  slope.warm <- matrix( 0, n.fluor, n.fluor )
  tail.base <- matrix( NA_real_, n.fluor, n.fluor )
  convergence <- list()
  history <- if ( s$keep.history ) list() else NULL
  delta.history <- c( NA_real_, NA_real_, NA_real_ )
  delta.best <- Inf
  since.best <- 0L
  below.run <- 0L
  pair.log <- list()
  source.log <- list()
  stop.reason <- "iteration limit"
  af.scale.u <- stained.fit$af.scale

  for ( it in seq_len( s$max.iter ) ) {
    comp <- tryCatch( solve.default( spill ), error = function( e ) NULL )
    if ( is.null( comp ) ) {
      stop.reason <- "singular spillover"
      warning( "Spectral correction: the spillover matrix became singular; stopping.", call. = FALSE )
      break
    }
    say( paste( "Phase one: iteration", it ) )
    u <- stained.fit$abundance %*% comp
    u0 <- unstained$abundance %*% comp
    af.slope <- NULL
    if ( s$af.trend && any( unstained$af.scale > 0 ) ) {
      tr <- .sc.af.trend.slopes( u0, unstained$af.scale )
      af.slope <- tr$slope
      u <- u - outer( af.scale.u - tr$centre, af.slope )
      u0 <- u0 - outer( unstained$af.scale - tr$centre, af.slope )
    }
    thr <- .sc.thresholds( u0, s )
    thresholds <- thr$upper
    neg.var <- .sc.col.mad( u0 )^2
    tm <- .sc.spread.thresholds( u, thresholds, bound.line, s$spread.kappa, square = bound.square )
    ntm <- .sc.spread.thresholds( u, thr$lower, bound.line, s$spread.kappa, side = "lower", square = bound.square )
    evidence <- .sc.source.evidence( u, u0, thresholds, bound.line, s, n.events, square = bound.square,
                                     priority = draw.order )
    t.clear <- evidence$t.clear
    dominant <- evidence$dominant

    marker <- eye
    trust <- eye
    taken.part <- matrix( 1, n.fluor, n.fluor )   # hypernegative.graded: the part of each coefficient that passes
    pair.log <- list()
    source.log <- list()
    rows.of <- vector( "list", n.fluor )
    cand <- list( src = integer( 0 ), ch = integer( 0 ), r = integer( 0 ) )
    joint <- joint.share <- NULL
    anchored <- matrix( 0, n.fluor, n.fluor )
    if ( s$glasso.check && !s$glasso.warm ) {
      say( paste( "Phase one: iteration", it, "joint lasso" ) )
      jl <- joint.lasso( u, tm, thresholds, neg.var )
      joint <- jl$joint
      joint.share <- jl$share
    }

    for ( src in seq_len( n.fluor ) ) {
      chans <- setdiff( which( !excluded ), src )
      w.src <- if ( fixed[ src ] ) 0 else evidence$weight[ src ]
      sl <- list( source = fnames[ src ], negative.bound = evidence$bound[ src ], clear.events = evidence$n.clear[ src ],
                  baseline.events = evidence$baseline[ src ], excess.events = evidence$excess[ src ],
                  source.weight = w.src, af.likeness = NA_real_, af.penalty = NA_real_, plausible.project = 0,
                  af.gated = FALSE, fixed = fixed[ src ], af.trend = NA_real_, af.lean = NA_real_ )
      if ( !is.null( af.slope ) ) {
        sl$af.trend <- af.slope[ src ]
        own <- u[ , src ] > t.clear[ , src ]
        if ( sum( own ) >= s$min.negative.events ) {
          brightness <- u[ own, src ] - mean( u[ own, src ] )
          amount <- af.scale.u[ own ]
          sl$af.lean <- sum( brightness * ( amount - mean( amount ) ) ) / max( sum( brightness^2 ), .SC.EPS )
        }
      }
      source.log[[ src ]] <- sl

      src.mask <- if ( is.null( dominant ) ) NULL else dominant == src
      est <- NULL
      spread.var <- if ( is.null( spread.fl ) ) rep( 0, length( chans ) ) else spread.fl[ src, chans ]
      if ( w.src > 0 )
        est <- .sc.envelope.slopes( u, tm, ntm, t.clear, src, chans, spread.var, neg.var[ chans ], src.mask,
                                    slope.warm[ src, chans ], s, draw.order, .sc.stream.key( "slopes", src ) )

      own.bulk <- function() {
        own <- u[ , src ] > t.clear[ , src ]
        if ( !is.null( dominant ) ) own <- own & dominant == src
        bulk <- which( u[ , src ] <= t.clear[ , src ] )
        if ( sum( own ) < s$min.negative.events || length( bulk ) < s$min.bin.negative ) return( NULL )
        bulk <- if ( is.null( draw.order ) )
          bulk[ seq( 1L, length( bulk ), by = max( 1L, length( bulk ) %/% as.integer( s$max.truncated.events ) ) ) ] else
          .sc.stable.subsample( bulk, s$max.truncated.events, draw.order, .sc.stream.key( "line", src ) )
        x.own <- u[ own, src ] - stats::median( u[ bulk, src ] )
        if ( !all( x.own > 0 ) ) return( NULL )
        list( own = own, bulk = bulk, x = x.own )
      }

      line.of <- list()
      if ( !is.null( est ) && s$line.start == "refused" ) {
        refused <- which( !is.finite( est$slope.anchored ) | !( est$coverage >= s$min.negative.frac ) )
        ob <- if ( length( refused ) ) own.bulk() else NULL
        if ( !is.null( ob ) ) {
          for ( ci in refused ) {
            ch <- chans[ ci ]
            sd <- .sc.pair.sd( ob$x, neg.var[ ch ], noise.line[ src, ch ], noise.square[ src, ch ] )
            line.of[[ as.character( ci ) ]] <- c( .sc.line.through(
              ob$x, u[ ob$own, ch ] - .fix.half.sample.mode( u[ ob$bulk, ch ] ), sd, s$line.band ), 0 )
          }
        }
        started <- sort( as.integer( names( Filter( function( l )
          is.finite( l[ 1 ] ) && abs( l[ 1 ] ) >= s$line.min.slope && abs( l[ 1 ] ) <= s$max.coefficient &&
            l[ 2 ] >= s$line.min.share && l[ 3 ] <= s$line.zero.ratio * l[ 2 ], line.of ) ) ) )
        if ( length( started ) ) {
          sub <- chans[ started ]
          again <- .sc.with.seed( .sc.seed( s$seed, 6L, src, it ), .sc.envelope.slopes(
            u, tm, ntm, t.clear, src, sub, spread.var[ started ], neg.var[ sub ], src.mask,
            vapply( as.character( started ), function( ci ) line.of[[ ci ]][ 1 ], numeric( 1 ) ), s,
            draw.order, .sc.stream.key( "slopes", src ) ) )
          if ( !is.null( again ) ) {
            for ( key in c( "slope", "slope.anchored", "se", "slope.alt", "disagreement", "coverage", "n", "span",
                            "noise", "se.fit" ) )
              est[[ key ]][ started ] <- again[[ key ]]
            for ( ci in started ) line.of[[ as.character( ci ) ]][ 4 ] <- 1
          }
        }
      }

      majority <- NULL
      if ( !is.null( est ) && s$tandem.majority > 0 && !is.na( parent.of[ src ] ) && parent.of[ src ] %in% chans ) {
        ob <- own.bulk()
        if ( !is.null( ob ) ) {
          ch <- parent.of[ src ]
          sd <- .sc.pair.sd( ob$x, neg.var[ ch ], noise.line[ src, ch ], noise.square[ src, ch ] )
          ml <- .sc.majority.line( ob$x, u[ ob$own, ch ] - .fix.half.sample.mode( u[ ob$bulk, ch ] ), sd, s$line.band )
          if ( ml[ 3 ] >= s$tandem.majority && is.finite( ml[ 2 ] ) && ml[ 2 ] <= s$tandem.majority.width )
            majority <- list( ci = match( ch, chans ), slope = ml[ 1 ], width = ml[ 2 ], share = ml[ 3 ] )
        }
      }

      for ( ci in seq_along( chans ) ) {
        ch <- chans[ ci ]
        w <- 0
        row <- list( source = fnames[ src ], channel = fnames[ ch ], slope.anchored = NA_real_, slope = NA_real_,
                     slope.median = NA_real_, se = NA_real_, se.fit = NA_real_, disagreement = NA_real_,
                     coverage = NA_real_, span = NA_real_, noise = NA_real_, not.eligible = "no.slope",
                     slope.glasso = if ( is.null( joint ) ) NA_real_ else joint[ src, ch ], glasso.agreement = NA_real_,
                     glasso.share = NA_real_, eligibility = NA_real_, source.weight = w.src, hypernegative.base = NA_real_, hypernegative.after = NA_real_,
                     hypernegative.new = NA_real_, shared.sources = 1L, shared.factor = 1, trust = 0,
                     line.slope = NA_real_, line.share = NA_real_, zero.share = NA_real_, line.start = FALSE,
                     line.part = 1, hypernegative.part = 1, proportion.share = NA_real_, majority = FALSE,
                     majority.slope = NA_real_, majority.width = NA_real_, majority.share = NA_real_ )
        lo <- line.of[[ as.character( ci ) ]]
        if ( !is.null( lo ) ) {
          row$line.slope <- lo[ 1 ]
          row$line.share <- lo[ 2 ]
          row$zero.share <- lo[ 3 ]
          row$line.start <- lo[ 4 ] > 0
        }
        slope.use <- NA_real_
        if ( !is.null( est ) ) {
          slope.use <- est$slope.anchored[ ci ]
          if ( is.finite( slope.use ) ) {
            slope.warm[ src, ch ] <- slope.use
            if ( abs( slope.use ) <= s$max.coefficient ) anchored[ src, ch ] <- slope.use
          }
          row[ c( "slope.anchored", "slope", "slope.median", "se", "se.fit", "disagreement", "coverage", "span",
                  "noise" ) ] <- list( slope.use, est$slope[ ci ], est$slope.alt[ ci ], est$se[ ci ], est$se.fit[ ci ],
                                       est$disagreement[ ci ], est$coverage[ ci ], est$span[ ci ], est$noise[ ci ] )
        }
        eligible <- 1
        if ( is.null( est ) || !is.finite( slope.use ) ) {
          not.eligible <- "no.slope"
        } else if ( s$eligibility.ramp ) {
          # each test scales the pair's trust along a ramp about its cut (the
          # size test stays a limit); the first test that leaves no trust is
          # the one named
          parts <- c(
            coverage = .sc.cut.ramp( est$coverage[ ci ], s$min.negative.frac, s$eligibility.low, s$eligibility.high ),
            size = as.numeric( abs( slope.use ) <= s$max.coefficient ),
            rise = .sc.cut.ramp( abs( slope.use ) * est$span[ ci ], s$min.rise * est$noise[ ci ], s$eligibility.low,
                                 s$eligibility.high ),
            span = .sc.cut.ramp( est$span[ ci ], s$min.span * abs( thresholds[ src ] ), s$eligibility.low,
                                 s$eligibility.high ) )
          not.eligible <- if ( any( parts <= 0 ) ) names( parts )[ which( parts <= 0 )[ 1 ] ] else ""
          eligible <- prod( parts )
          row$eligibility <- eligible
        } else {
          not.eligible <- if ( !isTRUE( est$coverage[ ci ] >= s$min.negative.frac ) ) "coverage" else
            if ( !( abs( slope.use ) <= s$max.coefficient ) ) "size" else
              if ( !isTRUE( abs( slope.use ) * est$span[ ci ] >= s$min.rise * est$noise[ ci ] ) ) "rise" else
                if ( !isTRUE( est$span[ ci ] > s$min.span * abs( thresholds[ src ] ) ) ) "span" else ""
        }
        row$not.eligible <- not.eligible
        clear <- FALSE
        if ( !is.null( majority ) && identical( majority$ci, ci ) ) {
          row[ c( "majority", "majority.slope", "majority.width", "majority.share" ) ] <-
            list( TRUE, majority$slope, majority$width, majority$share )
          clear <- abs( majority$slope ) >= s$line.min.slope && abs( majority$slope ) <= s$max.coefficient &&
            ( fnames[ src ] %in% majority.taken || abs( majority$slope ) >= s$tandem.majority.clear * majority$width )
        }
        if ( clear ) {
          w <- w.src
          marker[ src, ch ] <- anchored[ src, ch ] <- majority$slope
          majority.taken <- union( majority.taken, fnames[ src ] )
          row$slope.anchored <- majority$slope
          row$not.eligible <- ""
        } else if ( fnames[ src ] %in% majority.taken && identical( parent.of[ src ], ch ) ) {
          row$not.eligible <- "majority.settled"
        } else if ( !nzchar( not.eligible ) ) {
          prior.var <- if ( is.null( prior ) ) slope.use^2 else prior$variance[ src, ch ]
          if ( !is.finite( prior.var ) || prior.var <= 0 ) prior.var <- slope.use^2
          se <- est$se[ ci ]
          if ( !( is.finite( se ) && se > 0 ) ) se <- est$se.fit[ ci ]
          w <- if ( is.finite( se ) && se > 0 ) prior.var / ( prior.var + se^2 ) else 0
          w <- w * w.src * eligible
          dis <- est$disagreement[ ci ]
          if ( is.finite( dis ) && dis > s$max.disagreement ) w <- w * s$max.disagreement / dis
          if ( !is.null( joint ) ) {
            g <- joint[ src, ch ]
            agree <- if ( g == 0 ) 0 else max( 0, 1 - abs( slope.use - g ) / ( abs( slope.use ) + abs( g ) ) )
            if ( !is.null( joint.share ) ) {
              agree <- agree * joint.share[ src, ch ]
              row$glasso.share <- joint.share[ src, ch ]
            }
            row$glasso.agreement <- agree
            w <- w * agree
          }
          marker[ src, ch ] <- slope.use
          cand$src <- c( cand$src, src )
          cand$ch <- c( cand$ch, ch )
          cand$r <- c( cand$r, length( pair.log ) + 1L )
        }
        trust[ src, ch ] <- w
        row$trust <- w
        rows.of[[ src ]] <- c( rows.of[[ src ]], length( pair.log ) + 1L )
        pair.log[[ length( pair.log ) + 1L ]] <- row
      }
    }

    if ( s$glasso.check && s$glasso.warm ) {
      say( paste( "Phase one: iteration", it, "joint lasso" ) )
      jl <- joint.lasso( u, tm, thresholds, neg.var, anchored )
      joint <- jl$joint
      joint.share <- jl$share
      for ( i in seq_along( cand$src ) ) {
        src <- cand$src[ i ]; ch <- cand$ch[ i ]
        g <- joint[ src, ch ]
        agree <- if ( g == 0 ) 0 else max( 0, 1 - abs( marker[ src, ch ] - g ) / ( abs( marker[ src, ch ] ) + abs( g ) ) )
        if ( !is.null( joint.share ) ) {
          agree <- agree * joint.share[ src, ch ]
          pair.log[[ cand$r[ i ] ]]$glasso.share <- joint.share[ src, ch ]
        }
        trust[ src, ch ] <- trust[ src, ch ] * agree
        pair.log[[ cand$r[ i ] ]][ c( "slope.glasso", "glasso.agreement", "trust" ) ] <- list( g, agree, trust[ src, ch ] )
      }
    }

    # the share of the source's positive population a coefficient leaves
    # below the channel's negative boundary, read on the events' own noise
    upos <- if ( s$hypernegative.scope == "exclusive" ) pmax( u, 0 ) else NULL
    frac.range <- max( s$max.hypernegative.frac - s$min.hypernegative.frac, .SC.EPS )
    checked <- NULL
    if ( isTRUE( s$use.kernel ) && isTRUE( s$check.kernel ) && length( cand$src ) &&
         s$hypernegative.rule == "weight" && s$hypernegative.scope == "pair" && s$min.hypernegative.events >= 1 &&
         .sc.kernel( "fix_pair_checks_rcpp" ) ) {
      pairs <- cbind( cand$src, cand$ch )
      checked <- AutoSpectralRcpp::fix_pair_checks_rcpp(
        u = u, t_clear = t.clear,
        dominant = if ( s$hypernegative.dominant && !is.null( dominant ) ) as.integer( dominant ) else NULL,
        src = as.integer( cand$src - 1L ), ch = as.integer( cand$ch - 1L ), marker = marker[ pairs ],
        floor_var = as.numeric( neg.var[ cand$ch ] ), line = noise.line[ pairs ], square = noise.square[ pairs ],
        base_in = tail.base[ pairs ], proportion = isTRUE( s$proportion.check ), line_min_slope = s$line.min.slope,
        line_band = s$line.band, min_events = as.integer( s$min.hypernegative.events ), k = s$hypernegative.k,
        low = s$hypernegative.low, high = s$hypernegative.high, floor_share = s$hypernegative.floor,
        normal_tail = stats::pnorm( -s$hypernegative.k ), n_threads = as.integer( max( s$n.threads, 1L ) ) )
    }
    for ( i in seq_along( cand$src ) ) {
      src <- cand$src[ i ]; ch <- cand$ch[ i ]; r <- cand$r[ i ]
      if ( !is.null( checked ) ) {
        if ( is.finite( checked$on_line[ i ] ) ) {
          on.line <- checked$on_line[ i ]
          trust[ src, ch ] <- trust[ src, ch ] * .fix.smoothstep( on.line, 0.5 * s$line.min.share, s$line.min.share )
          pair.log[[ r ]][ c( "proportion.share", "trust" ) ] <- list( on.line, trust[ src, ch ] )
        }
        if ( checked$n[ i ] < s$min.hypernegative.events ) next
        if ( is.na( tail.base[ src, ch ] ) ) tail.base[ src, ch ] <- checked$base[ i ]
        base <- tail.base[ src, ch ]
        part <- 1
        share <- checked$weight[ i ]
        after <- checked$after[ i ]
        if ( share < 1 ) {
          part <- checked$part[ i ]
          after.part <- if ( part > 0 ) checked$after_part[ i ] else after
          if ( s$hypernegative.graded ) {
            share <- part
            after <- after.part
            taken.part[ src, ch ] <- part
          } else {
            share <- if ( part > 0 ) 1 else 0
            after <- after.part
            marker[ src, ch ] <- marker[ src, ch ] * part
          }
        }
        trust[ src, ch ] <- trust[ src, ch ] * share
        pair.log[[ r ]][ c( "hypernegative.base", "hypernegative.after", "hypernegative.new", "hypernegative.part",
                            "trust" ) ] <- list( base, after, max( after - base, 0 ), part, trust[ src, ch ] )
        next
      }
      source.pos <- u[ , src ] > t.clear[ , src ]
      if ( s$hypernegative.dominant && !is.null( dominant ) ) source.pos <- source.pos & dominant == src
      if ( s$proportion.check && abs( marker[ src, ch ] ) >= s$line.min.slope &&
           sum( source.pos ) >= s$min.hypernegative.events ) {
        x <- u[ source.pos, src ]
        off <- abs( u[ source.pos, ch ] - marker[ src, ch ] * x )
        on.line <- mean( off <= s$line.band * .sc.pair.sd( x, neg.var[ ch ], noise.line[ src, ch ], noise.square[ src, ch ] ) )
        trust[ src, ch ] <- trust[ src, ch ] * .fix.smoothstep( on.line, 0.5 * s$line.min.share, s$line.min.share )
        pair.log[[ r ]][ c( "proportion.share", "trust" ) ] <- list( on.line, trust[ src, ch ] )
      }
      if ( s$hypernegative.scope == "exclusive" ) {
        others <- cand$src[ cand$ch == ch & cand$src != src ]
        if ( length( others ) ) {
          shift <- upos[ , others, drop = FALSE ] %*% abs( trust[ others, ch ] * marker[ others, ch ] )
          source.pos <- source.pos & as.numeric( shift ) <= abs( thr$lower[ ch ] )
        }
      }
      if ( sum( source.pos ) < s$min.hypernegative.events ) next
      if ( s$hypernegative.rule == "weight" ) {
        x <- pmax( u[ source.pos, src ], 0 )
        sd <- .sc.pair.sd( x, neg.var[ ch ], noise.line[ src, ch ], noise.square[ src, ch ] )
        z <- u[ source.pos, ch ] / sd
        lean <- marker[ src, ch ] * x / sd
        if ( is.na( tail.base[ src, ch ] ) ) tail.base[ src, ch ] <- mean( z < -s$hypernegative.k )
        base <- tail.base[ src, ch ]
        weigh <- function( part ) .sc.tail.weight( z - part * lean, base, s$hypernegative.k, s$hypernegative.low,
                                                   s$hypernegative.high, s$hypernegative.floor )
        part <- 1
        res <- weigh( 1 )
        share <- res[ 1 ]
        after <- res[ 2 ]
        if ( share < 1 ) {
          part <- 0
          top <- 1
          for ( k in seq_len( 12L ) ) {
            middle <- 0.5 * ( part + top )
            if ( weigh( middle )[ 1 ] >= 1 ) part <- middle else top <- middle
          }
          if ( s$hypernegative.graded ) {
            # the coefficient stays whole and its trust is the part that
            # passes, so a pair of which almost nothing passes has almost no
            # trust
            share <- part
            if ( part > 0 ) after <- weigh( part )[ 2 ]
            taken.part[ src, ch ] <- part
          } else {
            if ( part > 0 ) {
              share <- 1
              after <- weigh( part )[ 2 ]
            } else share <- 0
            marker[ src, ch ] <- marker[ src, ch ] * part
          }
        }
        trust[ src, ch ] <- trust[ src, ch ] * share
        pair.log[[ r ]][ c( "hypernegative.base", "hypernegative.after", "hypernegative.new", "hypernegative.part",
                            "trust" ) ] <- list( base, after, max( after - base, 0 ), part, trust[ src, ch ] )
        next
      }
      boundary <- ntm[ source.pos, ch ]
      values <- u[ source.pos, ch ]
      base <- mean( values < boundary )
      after <- mean( values - marker[ src, ch ] * u[ source.pos, src ] < boundary )
      judged <- if ( s$hypernegative.rule == "after" ) after else max( after - base, 0 )
      share <- 1 - min( max( judged - s$min.hypernegative.frac, 0 ) / frac.range, 1 )
      if ( share <= 0 && isTRUE( pair.log[[ r ]]$line.start ) ) {
        for ( part in s$line.backoff ) {
          after.part <- mean( values - part * marker[ src, ch ] * u[ source.pos, src ] < boundary )
          judged <- if ( s$hypernegative.rule == "after" ) after.part else max( after.part - base, 0 )
          share.part <- 1 - min( max( judged - s$min.hypernegative.frac, 0 ) / frac.range, 1 )
          if ( share.part > 0 ) {
            marker[ src, ch ] <- marker[ src, ch ] * part
            after <- after.part
            share <- share.part
            pair.log[[ r ]][ c( "line.part", "slope.anchored" ) ] <- list( part, marker[ src, ch ] )
            break
          }
        }
      }
      trust[ src, ch ] <- trust[ src, ch ] * share
      pair.log[[ r ]][ c( "hypernegative.base", "hypernegative.after", "hypernegative.new", "trust" ) ] <-
        list( base, after, max( after - base, 0 ), trust[ src, ch ] )
    }

    slope.error <- marker - eye
    step.error <- slope.error
    if ( s$shared.direction ) {
      whole <- ( spill - eye ) + slope.error
      aligned <- NULL
      if ( s$shared.alignment > 0 ) {
        change <- ( whole * off.diag ) %*% spectra.fluor
        aligned <- .sc.cosine.between( change, spectra.fluor ) >= s$shared.alignment
      }
      shared <- .sc.shared.counts( whole, trust, cand, ref.cosine, s, aligned )
      factor <- ifelse( shared > 1, shared^-s$shared.power, 1 )
      step.error <- ifelse( factor < 1, factor * whole - ( spill - eye ), slope.error )
      for ( i in seq_along( cand$src ) ) {
        src <- cand$src[ i ]; ch <- cand$ch[ i ]
        if ( shared[ src, ch ] > 1 )
          pair.log[[ cand$r[ i ] ]][ c( "shared.sources", "shared.factor" ) ] <- list( shared[ src, ch ], factor[ src, ch ] )
      }
    }

    row.change <- ( ( trust * step.error ) * off.diag ) %*% ( spill %*% spectra.fluor )
    for ( src in seq_len( n.fluor ) ) {
      like <- .fix.af.likeness( row.change[ src, ], bg$af.spectra )
      source.log[[ src ]]$af.likeness <- like
      if ( s$af.penalty && like > 0 ) {
        low <- dye.af[ src ] + s$af.penalty.margin
        keep <- 1 - .fix.smoothstep( like, low, low + s$af.penalty.width )
        source.log[[ src ]]$af.penalty <- keep
        if ( keep < 1 ) {
          trust[ src, off.diag[ src, ] ] <- trust[ src, off.diag[ src, ] ] * keep
          for ( r in rows.of[[ src ]] ) pair.log[[ r ]]$trust <- trust[ src, match( pair.log[[ r ]]$channel, fnames ) ]
        }
      }
      if ( s$af.gate && like > s$af.gate.max ) {
        trust[ src, off.diag[ src, ] ] <- 0
        source.log[[ src ]]$af.gated <- TRUE
        for ( r in rows.of[[ src ]] ) pair.log[[ r ]]$trust <- 0
      }
    }

    slope.warm <- slope.warm * ( 1 - trust )

    # with hypernegative.graded a coefficient's error counts by the part of
    # it that can be taken
    reach.error <- slope.error * taken.part
    judged.error <- switch( s$stop.rule,
      all = reach.error,
      applied = trust * slope.error,
      trusted = ifelse( trust > 0, reach.error, 0 ),
      settled = ifelse( trust >= s$stop.trust, reach.error, 0 ) )
    off <- abs( judged.error[ off.diag ] )
    delta <- stats::sd( as.vector( judged.error ) )
    delta.q <- .sc.quantile( off, s$convergence.quantile )
    delta.max <- max( off )
    n.fitted <- sum( trust > 0 ) - n.fluor
    convergence[[ it ]] <- list( iter = it, delta = delta, delta.quantile = delta.q, delta.max = delta.max,
                                 n.fitted = n.fitted )

    nxt <- spill + ( trust * step.error ) %*% spill
    decay <- 1 - s$coefficient.decay * ( 1 - trust )
    diag( decay ) <- 1
    nxt <- nxt * decay
    if ( !is.null( history ) )
      history[[ it ]] <- list( marker.spillover = marker, trust = trust, spillover.next = nxt,
                               coefficient.log = pair.log, source.log = source.log )
    dg <- diag( nxt )
    if ( !all( is.finite( dg ) ) || any( dg <= 0 ) ) {
      stop.reason <- "diagonal left the positive range"
      warning( "Spectral correction: the spillover diagonal left the positive range; stopping.", call. = FALSE )
      break
    }
    nxt <- nxt / dg
    if ( plausible && ( !( box.ramp > 1 ) || "projection" %in% s$plausibility.ramp.parts ) ) {
      pp <- .fix.plausible.project( nxt, spectra.fluor, reference, allow, rows = !fixed, basis = !excluded, free = free,
                                    ramp = box.ramp )
      nxt <- pp$spillover
      for ( src in which( pp$share > 0 ) ) source.log[[ src ]]$plausible.project <- pp$share[ src ]
    }
    spill <- nxt
    below.run <- if ( delta.q < s$convergence.threshold ) below.run + 1L else 0L
    if ( below.run >= ( if ( s$stop.rule == "settled" ) s$stop.confirm else 1L ) ) {
      stop.reason <- "converged"
      break
    }
    delta.history <- c( delta.history[ -1L ], delta )
    if ( delta < delta.best ) {
      delta.best <- delta
      since.best <- 0L
    } else since.best <- since.best + 1L
    stalled <- if ( s$stall.rule == "patience" ) since.best >= s$stall.patience else
      all( is.finite( delta.history ) ) && mean( diff( delta.history ) ) >= 0
    if ( stalled ) {
      stop.reason <- "stalled"
      break
    }
  }

  comp <- solve.default( spill )
  u0.final <- unstained$abundance %*% comp
  thr.final <- .sc.thresholds( u0.final, s )
  thresholds.final <- thr.final$upper
  u.full <- stained$abundance %*% comp
  tm.full <- .sc.spread.thresholds( u.full, thresholds.final, bound.line, s$spread.kappa, square = bound.square )
  dom.full <- .fix.dominance( u.full, tm.full, .sc.dynamic.range( u.full, thresholds.final ) )
  dominant.counts <- tabulate( dom.full + 1L, nbins = n.fluor + 1L )
  names( dominant.counts ) <- c( "none", fnames )

  backsolved <- spill %*% spectra.fluor
  row.max <- apply( backsolved, 1, max )
  row.max <- ifelse( is.finite( row.max ) & row.max > 0, row.max, 1 )
  backsolved <- backsolved / row.max

  # ---- phase two ----------------------------------------------------------
  spectra.new <- spectra.fluor
  dimnames( spectra.new ) <- dimnames( spectra )
  signature.log <- list()
  if ( s$update.spectra ) {
    u <- stained.fit$abundance %*% comp
    colnames( u ) <- fnames
    residual <- stained.fit$residual
    colnames( residual ) <- det.names
    tm <- .sc.spread.thresholds( u, thresholds.final, bound.line, s$spread.kappa, square = bound.square )
    neg.var.final <- .sc.col.mad( u0.final )^2
    dominant <- .fix.dominance( u, tm, .sc.dynamic.range( u, thresholds.final ) )
    background.idx <- which( dominant == 0L )
    background.raw <- if ( length( background.idx ) ) residual[ background.idx, , drop = FALSE ] else NULL
    cond.curr <- .sc.condition.number( design )
    panel.rows <- k.bg + which( !excluded )
    flagged <- apply( abs( spill - eye ), 1, max ) >= s$convergence.threshold
    ground <- if ( k.bg == 0L ) matrix( colMeans( unstained$residual ), 1L ) else bg$basis

    for ( f in seq_len( n.fluor ) ) {
      say( paste( "Phase two:", fnames[ f ] ) )
      idx <- which( dominant == f )
      reject <- if ( s$phase.two.rows == "flagged" && !flagged[ f ] ) "not.flagged" else NA_character_
      if ( fixed[ f ] ) reject <- "fixed"
      cand.sig <- NULL
      active <- NULL
      if ( is.na( reject ) ) {
        if ( s$phase.two.active == "present" && length( idx ) ) {
          u.pop <- u[ idx, , drop = FALSE ]
          tm.pop <- tm[ idx, , drop = FALSE ]
          frac <- colMeans( u.pop > tm.pop )
          corr <- suppressWarnings( stats::cor( u.pop[ , f ], u.pop ) )[ 1, ]
          corr <- ifelse( is.finite( corr ), abs( corr ), 0 )
          mean.abs <- colMeans( abs( u.pop ) ) / pmax( colMeans( tm.pop ), .SC.EPS )
          present <- ( frac >= s$phase.two.present.frac | corr >= s$phase.two.present.corr |
                         mean.abs >= s$phase.two.present.mean ) & !excluded
          present[ f ] <- TRUE
          active <- fnames[ c( f, setdiff( which( present ), f ) ) ]
        }
        cand.sig <- .sc.signature( residual[ idx, , drop = FALSE ], spectra.new, u[ idx, , drop = FALSE ], fnames[ f ],
                                   active, background.raw, s )
        if ( is.null( cand.sig ) ) reject <- "no.fit"
      }
      # gate: the share of the row's step it allows (gate.ramp)
      graded <- s$gate.ramp > 1
      gate.parts <- numeric( 0 )
      if ( is.na( reject ) )
        reject <- .sc.reject.reason( cand.sig$stats, thresholds.final[ f ], s, if ( graded ) s$gate.ramp else 1 )
      if ( is.na( reject ) && graded ) {
        # a fit or an offset past its cut and short of gate.ramp times it leaves the row a part of its step
        gate.parts <- c( fit = 1 - .sc.cut.ramp( cand.sig$stats$resid.rel, s$max.resid, 1, s$gate.ramp ),
                         offset = 1 - .sc.cut.ramp( cand.sig$stats$intercept.rel, s$max.intercept, 1, s$gate.ramp ) )
        closed <- names( gate.parts )[ !( gate.parts > 0 ) ]
        if ( length( closed ) ) reject <- closed[ 1 ]
      }
      not.joint <- !is.null( cand.sig ) && s$multivariate && n.fluor > 1L && !isTRUE( cand.sig$stats$joint )
      if ( is.na( reject ) && not.joint && s$phase.two.fallback == "reject" ) reject <- "not.joint"

      leak.rows <- panel.rows
      if ( s$leakage.channels == "negative" && length( idx ) ) {
        share <- colMeans( u[ idx, , drop = FALSE ] > tm[ idx, , drop = FALSE ] )
        leak.rows <- k.bg + which( !excluded & ( seq_len( n.fluor ) == f | share < 0.5 ) )
      }
      leak.seed <- s$seed + f * 1009L

      remeasured.on <- function( events, taken.out ) {
        part <- .sc.signature( residual[ events, , drop = FALSE ], spectra.new, u[ events, , drop = FALSE ], fnames[ f ],
                               active, background.raw, s )
        if ( is.null( part ) ) return( NULL )
        stepped <- pmax( spectra.new[ f, ] + s$step * ( part$signature - spectra.new[ f, ] ), 0 )
        if ( max( stepped ) <= 0 ) return( NULL )
        row <- .sc.without.directions( stepped / max( stepped ), spectra.new[ f, ], af.out )
        if ( length( taken.out ) ) {
          amounts <- .sc.row.amounts( reference, row - reference[ f, ] )
          row <- pmax( row - as.numeric( amounts[ taken.out ] %*% reference[ taken.out, , drop = FALSE ] ), 0 )
          row <- if ( max( row ) > 0 ) row / max( row ) else spectra.new[ f, ]
        }
        if ( box.trial ) .fix.clip.to.plausible( row, reference[ f, ], allow[ f, ], s$plausibility.reset, box.ramp )$row else
          row
      }

      held.out.change <- function( row.for, with.candidate, taken.out ) {
        if ( length( idx ) < 2L * s$min.negative.events ) return( c( NA_real_, NA_real_ ) )
        present <- ( u[ idx, , drop = FALSE ] > tm[ idx, , drop = FALSE ] ) &
          ( .sc.unmix.ols( residual[ idx, , drop = FALSE ], with.candidate )[ , k.bg + seq_len( n.fluor ), drop = FALSE ] >
              tm[ idx, , drop = FALSE ] )
        present[ , f ] <- FALSE
        present[ , excluded ] <- FALSE
        key <- apply( present, 1, function( p ) paste( which( p ), collapse = "," ) )
        squared.residual <- function( places, row ) {
          out <- numeric( length( places ) )
          k.of <- key[ places ]
          for ( k in unique( k.of ) ) {
            mine <- which( k.of == k )
            dyes <- if ( nzchar( k ) ) as.integer( strsplit( k, "," )[[ 1 ]] ) else integer( 0 )
            rows <- rbind( ground, row, spectra.new[ dyes, , drop = FALSE ] )
            raw <- residual[ idx[ places[ mine ] ], , drop = FALSE ]
            left <- raw - .sc.unmix.ols( raw, rows ) %*% rows
            out[ mine ] <- rowSums( left * left )
          }
          out
        }
        places <- seq_along( idx )
        folds <- if ( !is.function( row.for ) ) list( places ) else if ( is.null( draw.order ) ) {
          perm <- .sc.with.seed( s$seed + f * 2003L, places[ sample.int( length( places ) ) ] )
          k <- as.integer( s$restricted.folds )
          sizes <- rep( length( perm ) %/% k, k ) + c( rep( 1L, length( perm ) %% k ), rep( 0L, k - length( perm ) %% k ) )
          split( perm, rep( seq_len( k ), sizes ) )
        } else {
          k <- as.integer( s$restricted.folds )
          fold.of <- .sc.stable.parts( draw.order[ idx ], k, .sc.stream.key( "folds", f ) )
          lapply( seq_len( k ), function( j ) places[ fold.of == j ] )
        }
        was <- change <- list()
        for ( k in seq_along( folds ) ) {
          row <- if ( is.function( row.for ) ) row.for( idx[ sort( unlist( folds[ -k ] ) ) ], taken.out ) else row.for
          if ( is.null( row ) ) return( c( NA_real_, NA_real_ ) )
          was[[ k ]] <- squared.residual( folds[[ k ]], spectra.new[ f, ] )
          change[[ k ]] <- squared.residual( folds[[ k ]], row ) - was[[ k ]]
        }
        was <- unlist( was )
        change <- unlist( change )
        spread <- stats::sd( change )
        if ( !( sum( was ) > 0 && isTRUE( spread > 0 ) ) ) return( c( NA_real_, NA_real_ ) )
        c( sum( change ) / sum( was ), mean( change ) / ( spread / sqrt( length( change ) ) ) )
      }

      # `graded`: a gate the row misses by less than its ramp scales the row's
      # step in the place of refusing it (gate.ramp)
      judge <- function( target, box = TRUE, row.for = NULL, graded = FALSE ) {
        res <- list( reject = NA_character_, trial = NULL, like = NA_real_, implausible = NA_real_,
                     cond.after = NA_real_, leak.before = NA_real_, leak.after = NA_real_, resid.change = NA_real_,
                     restricted.change = NA_real_, restricted.z = NA_real_, residual.step = NA_real_,
                     gate.share = NA_real_, gate.shares = "", taken.out = integer( 0 ), gate.read = list() )
        shares <- if ( graded ) gate.parts else numeric( 0 )
        stepped <- pmax( spectra.new[ f, ] + s$step * ( target - spectra.new[ f, ] ), 0 )
        if ( max( stepped ) <= 0 ) { res$reject <- "no.fit"; return( res ) }
        trial <- spectra.new
        trial[ f, ] <- .sc.without.directions( stepped / max( stepped ), spectra.new[ f, ], af.out )
        if ( s$coexpression.gate && length( idx ) >= s$min.negative.events ) {
          now <- .sc.unmix.ols( residual[ idx, , drop = FALSE ], design )[ , k.bg + seq_len( n.fluor ), drop = FALSE ]
          x.own <- pmax( now[ , f ], 0 )
          amounts <- .sc.row.amounts( reference, trial[ f, ] - reference[ f, ] )
          bright <- x.own > 0
          for ( g in which( abs( amounts ) >= s$coexpression.min.amount ) ) {
            if ( g == f || excluded[ g ] || sum( bright ) < s$min.negative.events ||
                 mean( now[ , g ] > tm[ idx, g ] ) < s$phase.two.present.frac ) next
            sd.g <- .sc.pair.sd( x.own[ bright ], neg.var.final[ g ], noise.line[ f, g ], noise.square[ f, g ] )
            if ( fnames[ f ] %in% majority.taken && identical( parent.of[ f ], g ) ) {
              on.line <- .sc.majority.line( x.own[ bright ], now[ bright, g ], sd.g, s$line.band )[ 3 ]
              passed <- TRUE
            } else {
              on.line <- .sc.line.through( x.own[ bright ], now[ bright, g ], sd.g, s$line.band )[ 2 ]
              passed <- on.line >= s$line.min.share
            }
            res$gate.read[[ length( res$gate.read ) + 1L ]] <- c( g, amounts[ g ], on.line )
            if ( !passed ) res$taken.out <- c( res$taken.out, g )
          }
          if ( length( res$taken.out ) ) {
            left <- pmax( trial[ f, ] - as.numeric( amounts[ res$taken.out ] %*% reference[ res$taken.out, , drop = FALSE ] ), 0 )
            trial[ f, ] <- if ( max( left ) > 0 ) left / max( left ) else spectra.new[ f, ]
          }
        }
        if ( box.trial && box ) {
          clipped <- .fix.clip.to.plausible( trial[ f, ], reference[ f, ], allow[ f, ], s$plausibility.reset, box.ramp )
          trial[ f, ] <- clipped$row
          res$implausible <- clipped$frac
          if ( clipped$frac > s$plausibility.reject && !( box.ramp > 1 ) ) {
            share <- if ( graded ) 1 - .sc.cut.ramp( clipped$frac, s$plausibility.reject, 1, s$gate.ramp ) else 0
            shares[ "implausible" ] <- share
            if ( !( share > 0 ) ) res$reject <- "implausible"
          }
        }
        res$trial <- trial
        res$like <- .fix.af.likeness( trial[ f, ] - spectra.new[ f, ], bg$af.spectra )
        if ( is.na( res$reject ) && box && s$af.gate && res$like > s$af.gate.max ) res$reject <- "af.like"
        if ( !is.na( res$reject ) ) return( res )
        design.trial <- rbind( bg$basis, unname( trial ) )
        res$cond.after <- .sc.condition.number( design.trial )
        raw.f <- residual[ idx, , drop = FALSE ]
        leak.order <- if ( is.null( draw.order ) ) NULL else draw.order[ idx ]
        leak.key <- .sc.stream.key( "leakage", f )
        res$leak.before <- .sc.with.seed( leak.seed, .fix.leakage( raw.f, design, k.bg + f, leak.rows,
                                                                   priority = leak.order, key = leak.key ) )
        res$leak.after <- .sc.with.seed( leak.seed, .fix.leakage( raw.f, design.trial, k.bg + f, leak.rows,
                                                                  priority = leak.order, key = leak.key ) )
        positive <- which( u[ , f ] > tm[ , f ] )
        res$resid.change <- .sc.residual.change( residual[ positive, , drop = FALSE ], design, design.trial, leak.seed + 1L,
                                                 priority = if ( is.null( draw.order ) ) NULL else draw.order[ positive ],
                                                 key = leak.key )
        ramp <- s$residual.ramp && s$residual.gate != "restricted"
        if ( s$residual.gate == "restricted" || ramp ) {
          hc <- held.out.change( if ( is.null( row.for ) ) trial[ f, ] else row.for, design.trial, res$taken.out )
          res$restricted.change <- hc[ 1 ]
          res$restricted.z <- hc[ 2 ]
        }
        if ( ramp && is.finite( res$restricted.z ) ) {
          # the row goes the share of the way to the candidate that its held-out residual supports
          res$residual.step <- .fix.smoothstep( -res$restricted.z, 0, s$restricted.min.z )
          if ( res$residual.step < 1 ) {
            part <- spectra.new[ f, ] + res$residual.step * ( trial[ f, ] - spectra.new[ f, ] )
            trial[ f, ] <- part / max( part )
            res$trial <- trial
            res$cond.after <- .sc.condition.number( rbind( bg$basis, unname( trial ) ) )
          }
        }
        leak.cut <- ( 1 + s$leakage.margin ) * res$leak.before
        leak.refused <- is.finite( res$leak.before ) && is.finite( res$leak.after ) && res$leak.after >= leak.cut
        if ( graded ) {
          if ( leak.refused && res$leak.after < res$leak.before ) {
            # leakage that falls, by less than the margin asks for
            shares[ "leakage" ] <- 1 - .fix.smoothstep( res$leak.after, leak.cut, res$leak.before )
            leak.refused <- FALSE
          }
          res$gate.share <- prod( shares )
          partial <- shares[ shares < 1 ]
          res$gate.shares <- paste( sprintf( "%s %.3f", names( partial ), partial ), collapse = " | " )
          if ( res$gate.share < 1 ) {
            # the row goes the share of the way to the candidate that its gates allow
            part <- spectra.new[ f, ] + res$gate.share * ( trial[ f, ] - spectra.new[ f, ] )
            trial[ f, ] <- part / max( part )
            res$trial <- trial
            res$cond.after <- .sc.condition.number( rbind( bg$basis, unname( trial ) ) )
          }
        }
        res$reject <- if ( res$cond.after > s$max.condition.increase * cond.curr ) "conditioning" else
          if ( leak.refused ) "leakage" else
            if ( ramp && isTRUE( res$residual.step <= 0 ) ) "residual" else
              if ( s$residual.gate == "restricted" && is.finite( res$restricted.z ) &&
                   res$restricted.z > -s$restricted.min.z ) "residual" else
                if ( is.finite( res$resid.change ) &&
                     ( ( s$residual.gate == "no_increase" && res$resid.change > s$residual.margin ) ||
                       ( s$residual.gate == "decrease" && res$resid.change > -s$residual.margin ) ) ) "residual" else
                  NA_character_
        res
      }

      tandem.coef <- if ( !is.na( parent.of[ f ] ) ) spill[ f, parent.of[ f ] ] else NA_real_
      parent.open <- s$tandem.candidate && !is.na( parent.of[ f ] ) && !fixed[ f ] && flagged[ f ] &&
        isTRUE( abs( tandem.coef ) >= s$tandem.min.coefficient )
      parent.first <- parent.open && s$tandem.majority.parent.first && fnames[ f ] %in% majority.taken

      parent.fraction <- function() {
        target <- spectra.fluor[ f, ] + tandem.coef * spectra.fluor[ parent.of[ f ], ]
        if ( max( target ) > 0 && .sc.row.angle( spectra.new[ f, ], target ) <= s$max.angle )
          return( judge( target / max( target ), box = FALSE ) )
        NULL
      }
      outside.span <- function( row ) {
        change <- row / max( row ) - spectra.new[ f, ]
        qr.resid( qr( t( design ) ), change )
      }
      # `weight` given is used as it is
      combined.on <- function( events, weight = NULL ) {
        part <- .sc.signature( residual[ events, , drop = FALSE ], spectra.new, u[ events, , drop = FALSE ], fnames[ f ],
                               active, background.raw, s )
        if ( is.null( part ) ) return( list( row = backsolved[ f, ], weight = 0 ) )
        added <- outside.span( part$signature )
        if ( !is.null( weight ) ) return( list( row = backsolved[ f, ] + weight * added, weight = weight ) )
        weight <- 1
        if ( s$combined.part == "replicated" ) {
          sides <- if ( is.null( draw.order ) ) {
            order <- .sc.with.seed( s$seed + f * 3001L, sample.int( length( events ) ) )
            half <- length( order ) %/% 2L
            list( order[ seq_len( half ) ], order[ -seq_len( half ) ] )
          } else {
            side <- .sc.stable.parts( draw.order[ events ], 2L, .sc.stream.key( "halves", f ) )
            list( which( side == 1L ), which( side == 2L ) )
          }
          halves <- lapply( sides, function( chosen ) {
            ev <- events[ sort( chosen ) ]
            h <- .sc.signature( residual[ ev, , drop = FALSE ], spectra.new, u[ ev, , drop = FALSE ], fnames[ f ], active,
                                background.raw, s )
            if ( is.null( h ) ) NULL else outside.span( h$signature )
          } )
          weight <- 0
          if ( !is.null( halves[[ 1 ]] ) && !is.null( halves[[ 2 ]] ) ) {
            size <- sqrt( sum( halves[[ 1 ]]^2 ) ) * sqrt( sum( halves[[ 2 ]]^2 ) )
            weight <- if ( size > 0 ) min( max( sum( halves[[ 1 ]] * halves[[ 2 ]] ) / size, 0 ), 1 ) else 0
          }
        }
        list( row = backsolved[ f, ] + weight * added, weight = weight )
      }

      outcome <- list( reject = reject, trial = NULL, like = NA_real_, implausible = NA_real_, cond.after = NA_real_,
                       leak.before = NA_real_, leak.after = NA_real_, resid.change = NA_real_,
                       restricted.change = NA_real_, restricted.z = NA_real_, residual.step = NA_real_,
                       gate.share = NA_real_, gate.shares = "",
                       taken.out = integer( 0 ), gate.read = list() )
      tandem.reason <- ""
      rescued <- NA_character_
      candidate <- "remeasured"
      outside.weight <- outside.size <- NA_real_
      parent.taken <- FALSE
      if ( parent.first ) {
        judged <- parent.fraction()
        if ( !is.null( judged ) ) {
          tandem.reason <- if ( is.na( judged$reject ) ) "accepted" else judged$reject
          if ( is.na( judged$reject ) ) {
            parent.taken <- TRUE
            rescued <- reject
            candidate <- "parent"
            outcome <- judged
          }
        }
      }
      if ( is.na( outcome$reject ) && !parent.taken ) {
        use.backsolved <- s$phase.two.adopt == "backsolved" || ( not.joint && s$phase.two.fallback == "backsolved" )
        target <- if ( use.backsolved ) backsolved[ f, ] else cand.sig$signature
        if ( s$phase.two.adopt == "combined" && !use.backsolved ) {
          cb <- combined.on( idx )
          target <- cb$row
          outside.weight <- cb$weight
          outside.size <- sqrt( sum( ( target - backsolved[ f, ] )^2 ) )
          candidate <- "combined"
        }
        # the combined row of f with its out-of-span part measured on a part of
        # its events, stepped as the candidate is (the folds of the restricted
        # residual under residual.ramp)
        combined.row.on <- function( events, taken.out ) {
          stepped <- pmax( spectra.new[ f, ] + s$step * ( combined.on( events, outside.weight )$row - spectra.new[ f, ] ),
                           0 )
          if ( max( stepped ) > 0 ) stepped / max( stepped ) else NULL
        }
        row.for <- if ( use.backsolved ) NULL else if ( s$phase.two.adopt == "combined" ) {
          if ( s$residual.ramp && s$residual.gate != "restricted" ) combined.row.on else NULL
        } else remeasured.on
        outcome <- judge( target, row.for = row.for, graded = graded )
      }
      if ( !is.na( outcome$reject ) && s$phase.two.rescue == "backsolved" && outcome$reject %in% s$rescue.reasons &&
           flagged[ f ] && !fixed[ f ] && source.log[[ f ]]$source.weight >= s$rescue.min.weight &&
           .sc.row.angle( spectra.new[ f, ], backsolved[ f, ] ) <= s$max.angle ) {
        judged <- judge( backsolved[ f, ] )
        if ( is.na( judged$reject ) ) {
          rescued <- outcome$reject
          candidate <- "backsolved"
          outcome <- judged
        }
      }
      if ( !is.na( outcome$reject ) && parent.open && !parent.first ) {
        judged <- parent.fraction()
        if ( !is.null( judged ) ) {
          tandem.reason <- if ( is.na( judged$reject ) ) "accepted" else judged$reject
          if ( is.na( judged$reject ) ) {
            rescued <- outcome$reject
            candidate <- "parent"
            outcome <- judged
          }
        }
      }
      if ( is.na( outcome$reject ) ) {
        spectra.new <- outcome$trial
        design <- rbind( bg$basis, unname( outcome$trial ) )
        cond.curr <- outcome$cond.after
      }
      st <- if ( is.null( cand.sig ) ) NULL else cand.sig$stats
      pick <- function( key ) if ( is.null( st ) || is.null( st[[ key ]] ) ) NA else st[[ key ]]
      entry <- list( index = f, fluorophore = fnames[ f ], n.events = length( idx ), rescued.from = rescued,
                     candidate = if ( is.na( outcome$reject ) ) candidate else "",
                     tandem.parent = if ( is.na( parent.of[ f ] ) ) "" else fnames[ parent.of[ f ] ],
                     tandem.coefficient = tandem.coef, tandem.reason = tandem.reason )
      for ( key in c( "n.bins", "n.active", "joint", "x.span", "explained", "explained.total", "resid.rel",
                      "intercept.rel", "bg.align", "clamp.frac", "anchor.rel", "vif.target", "vif.max", "deg.change",
                      "peak.curr", "peak.new", "peak.new.rel" ) ) entry[[ key ]] <- pick( key )
      entry$vif.partner <- if ( is.null( st ) || is.na( st$vif.partner ) ) "" else st$vif.partner
      entry <- c( entry, list(
        af.likeness = outcome$like, implausible.frac = outcome$implausible, leak.before = outcome$leak.before,
        leak.after = outcome$leak.after, condition.after = outcome$cond.after, resid.change = outcome$resid.change,
        restricted.change = outcome$restricted.change, restricted.z = outcome$restricted.z,
        residual.step = outcome$residual.step, gate.share = outcome$gate.share, gate.shares = outcome$gate.shares,
        outside.weight = outside.weight, outside.size = outside.size,
        coexpressed = paste( fnames[ outcome$taken.out ], collapse = " | " ),
        coexpression.read = paste( vapply( outcome$gate.read, function( g )
          sprintf( "%s %+.4f %.3f", fnames[ g[ 1 ] ], g[ 2 ], g[ 3 ] ), character( 1 ) ), collapse = " | " ),
        accepted = is.na( outcome$reject ),
        reason = if ( is.na( outcome$reject ) ) "accepted" else outcome$reject ) )
      signature.log[[ f ]] <- entry
    }
  }

  recovery <- NULL
  if ( !is.null( true.spectra ) ) {
    truth <- as.matrix( true.spectra )[ fnames, det.names, drop = FALSE ]
    deg.start <- .sc.row.angle( spectra.fluor, truth )
    deg.phase1 <- .sc.row.angle( backsolved, truth )
    deg.after <- .sc.row.angle( spectra.new, truth )
    accepted.f <- vapply( seq_len( n.fluor ), function( f )
      length( signature.log ) >= f && isTRUE( signature.log[[ f ]]$accepted ), logical( 1 ) )
    recovery <- data.frame( fluorophore = fnames, deg.start = deg.start, deg.phase1 = deg.phase1, deg.after = deg.after,
                            recovered = ifelse( deg.start < s$min.deg.start, 0, ( deg.start - deg.after ) / deg.start ),
                            accepted = accepted.f, stringsAsFactors = FALSE )
  }

  af.idx <- stained.fit$af.idx
  counts <- tabulate( af.idx[ af.idx > 0L ], nbins = nrow( bg$af.spectra ) )
  ord <- order( -counts )
  ord <- ord[ counts[ ord ] > 0 ]
  af.assignment <- data.frame( af.row = ord, n.events = counts[ ord ],
                               mean.abundance = vapply( ord, function( j ) mean( stained.fit$af.scale[ af.idx == j ] ),
                                                        numeric( 1 ) ) )

  dimnames( backsolved ) <- dimnames( spectra )
  dimnames( spill ) <- dimnames( comp ) <- dimnames( trust ) <- list( fnames, fnames )
  sig <- .sc.log.frame( signature.log )
  accepted <- stats::setNames( rep( FALSE, n.fluor ), fnames )
  if ( nrow( sig ) ) accepted[ sig$index ] <- sig$accepted
  out <- list(
    fluorophores = fnames, detectors = det.names, spectra.start = spectra, spectra = spectra.new,
    spectra.backsolved = backsolved, spillover = spill, compensation = comp, trust = trust,
    coefficient.log = .sc.log.frame( pair.log ), source.log = .sc.log.frame( source.log ), signature.log = sig,
    convergence.log = .sc.log.frame( convergence ), spillover.history = history,
    thresholds = stats::setNames( thresholds.final, fnames ), neg.thresholds = stats::setNames( thr.final$lower, fnames ),
    dominant.counts = dominant.counts, af.assignment = af.assignment, recovery = recovery,
    n.events = n.events, n.events.fit = nrow( stained.fit$abundance ), accepted = accepted,
    majority.taken = majority.taken,
    settings = c( s, list( stop.reason = stop.reason,
                           kernel = if ( isTRUE( s$use.kernel ) && .sc.kernel( "fix_envelope_source_rcpp" ) ) "compiled" else "R" ) ),
    smooth.log = NULL
  )
  class( out ) <- "autospectral.fix"
  out
}

# One fluorophore's signature re-measured from its population
# (extract.raw.signature()), or NULL.
.sc.signature <- function( raw, spectra, abundance, target, active, background.raw, s ) {
  if ( is.null( active ) ) active <- rownames( spectra )
  extract.raw.signature(
    raw.data = raw, spectra = spectra, abundance = abundance, target = target, active = active,
    intercept = s$intercept, multivariate = s$multivariate, ridge = s$ridge, n.levels = s$n.levels,
    min.bin.events = s$min.bin.events, min.events = s$min.negative.events, background.raw = background.raw )
}


# ---------------------------------------------------------------------------
# Smooth updates
# ---------------------------------------------------------------------------

# Trust in each row's averaged correction from how well the rounds that made
# it agree: size / (size + scale * error), `size` the squared length of
# `change` (fluorophores x detectors) and `error` the squared standard error
# of the mean of the `n` rows the rounds returned, whose sum is `row.sum` and
# whose summed squared lengths are `row.squares`. 1 for a row with fewer than
# two rounds or with no change.
.sc.shrink.trust <- function( change, row.sum, row.squares, n, scale = 1 ) {
  mean.row <- row.sum / pmax( n, 1 )
  varied <- pmax( row.squares - n * rowSums( mean.row^2 ), 0 )
  error <- varied / pmax( n * ( n - 1 ), 1 )
  size <- rowSums( change^2 )
  trust <- size / pmax( size + scale * error, 1e-12 )
  ifelse( n >= 2 & size > 0, trust, 1 )
}

#' @title Spectral Correction in Rounds
#'
#' @description
#' `rounds` runs, each on a fresh random `fraction` of the stained events
#' re-unmixed with the current spectra (`project( spectra, keep )`, which
#' returns `unstained`, `stained` and `background`), each moving the
#' spectra a step toward its result: 1 / (round + 1), or with
#' `smooth.step = "row"` 1 / (steps the row has taken + 1). From round
#' `relax.from` the settings in `relax.settings` apply (phase two's gates
#' lifted). With `row.shrink.trust` above 0 each round starts from, and the
#' result holds, every row at its start plus a trust times the correction the
#' rounds have averaged (`.sc.shrink.trust()`). With
#' `smooth.mode = "consensus"` every round runs from the start and a row is
#' adopted as the mean of the rounds that accepted it when they agree.
#'
#' @return The last round's result with `spectra` the averaged spectra,
#'   `spectra.start` the input, `smooth.log` the rounds and the signature
#'   log's rows the rounds moved marked accepted.
#'
#' @noRd
.sc.smooth <- function( spectra, project, n.stained, s, progress = NULL, true.spectra = NULL, ... ) {
  say <- if ( is.null( progress ) ) function( text ) NULL else progress
  rounds <- as.integer( s$smooth.rounds )
  fraction <- s$smooth.fraction
  start <- spectra
  args <- list( ... )
  ref.rows <- if ( is.null( args$reference ) ) start else args$reference
  reference <- .sc.normalise.rows( ref.rows )
  args$reference <- NULL
  allow <- if ( s$plausibility.ratio > 0 ) .fix.plausible.change( reference, s$plausibility.ratio, s$plausibility.floor ) else NULL
  n.keep <- max( 1L, as.integer( round( fraction * n.stained ) ) )
  consensus <- s$smooth.mode == "consensus"
  current <- start
  log <- list()
  round.rows <- list()
  round.accepted <- list()
  unbounded <- integer( 0 )
  majority.taken <- character( 0 )
  steps.taken <- integer( nrow( start ) )
  # `current` is the correction the rounds have averaged; `given`, what a round
  # starts from and the result, holds each row at its start plus its trust
  # times that correction
  shrinking <- s$row.shrink.trust > 0 && !consensus
  given <- start
  row.trust <- rep( 1, nrow( start ) )
  returned.sum <- 0 * start
  returned.squares <- numeric( nrow( start ) )
  whole.rows <- integer( 0 )
  result <- NULL
  seed.base <- .sc.seed( s$seed, 5L )
  for ( r in seq_len( rounds ) ) {
    say( sprintf( "Round %d of %d", r, rounds ) )
    keep <- if ( n.keep >= n.stained ) seq_len( n.stained ) else
      .sc.with.seed( .sc.seed( seed.base, r ), sort( sample.int( n.stained, n.keep ) ) )
    proj <- project( if ( consensus ) start else given, keep )
    s.round <- s
    s.round$seed <- s$seed + r - 1L
    box.ramp <- 0
    if ( s$relax.from > 0 && r >= s$relax.from ) {
      s.round[ names( s$relax.settings ) ] <- s$relax.settings
      if ( s$plausibility.ramp > 1 && s$plausibility.ratio > 0 && !( s.round$plausibility.ratio > 0 ) ) {
        # the box these settings lift stays as a ramp
        s.round$plausibility.ratio <- s$plausibility.ratio
        box.ramp <- s$plausibility.ramp
      }
    }
    result <- do.call( .sc.fix, c( list( spectra = if ( consensus ) start else given, unstained = proj$unstained,
                                         stained = proj$stained, background = proj$background, s = s.round,
                                         reference = ref.rows, majority.taken = majority.taken, box.ramp = box.ramp,
                                         progress = function( text ) say( sprintf( "Round %d: %s", r, text ) ) ),
                                   args ) )
    majority.taken <- union( majority.taken, result$majority.taken )
    moved <- .sc.row.angle( given, result$spectra )
    if ( consensus ) {
      round.rows[[ r ]] <- result$spectra
      round.accepted[[ r ]] <- result$accepted
    } else {
      step <- which( rowSums( result$spectra != given ) > 0 )
      if ( length( step ) ) {
        size <- if ( s$smooth.step == "row" ) 1 / ( steps.taken[ step ] + 1 ) else 1 / r
        current[ step, ] <- .sc.normalise.rows( current[ step, , drop = FALSE ] +
                                                  ( result$spectra[ step, , drop = FALSE ] - current[ step, , drop = FALSE ] ) * size )
        steps.taken[ step ] <- steps.taken[ step ] + 1L
      }
      sig <- result$signature.log
      if ( nrow( sig ) ) {
        unbounded <- union( unbounded, sig$index[ sig$candidate %in% "parent" ] )
        whole <- sig$index[ sig$candidate %in% "parent" & sig$fluorophore %in% majority.taken & sig$index %in% step ]
        if ( length( whole ) ) current[ whole, ] <- .sc.normalise.rows( result$spectra[ whole, , drop = FALSE ] )
        whole.rows <- union( whole.rows, whole )
      }
      if ( !is.null( allow ) && s.round$plausibility.ratio > 0 &&
           ( !( box.ramp > 1 ) || "step" %in% s$plausibility.ramp.parts ) )
        for ( f in setdiff( step, unbounded ) )
          current[ f, ] <- .fix.clip.to.plausible( current[ f, ], reference[ f, ], allow[ f, ], s$plausibility.reset,
                                                   box.ramp )$row
      given <- current
      if ( shrinking ) {
        returned.sum[ step, ] <- returned.sum[ step, ] + result$spectra[ step, ]
        returned.squares[ step ] <- returned.squares[ step ] + rowSums( result$spectra[ step, , drop = FALSE ]^2 )
        row.trust <- .sc.shrink.trust( current - start, returned.sum, returned.squares, steps.taken, s$row.shrink.trust )
        row.trust[ whole.rows ] <- 1                        # a tandem's majority line is taken whole
        taken <- which( steps.taken > 0 )
        given[ taken, ] <- .sc.normalise.rows( start[ taken, , drop = FALSE ] +
                                                 row.trust[ taken ] * ( current - start )[ taken, , drop = FALSE ] )
      }
    }
    log[[ r ]] <- data.frame( round = r, n.events = length( keep ), stop.reason = result$settings$stop.reason,
                              iterations = nrow( result$convergence.log ),
                              accepted = paste( result$fluorophores[ result$accepted ], collapse = " | " ),
                              max.deg.round = if ( length( moved ) ) max( moved ) else 0, stringsAsFactors = FALSE )
  }
  agreement <- list()
  if ( consensus ) {
    acc <- do.call( rbind, round.accepted )
    for ( f in seq_len( nrow( start ) ) ) {
      k <- sum( acc[ , f ] )
      if ( k < s$consensus.min.rounds * length( round.rows ) ) next
      chosen <- do.call( rbind, lapply( which( acc[ , f ] ), function( r ) round.rows[[ r ]][ f, ] ) )
      mean.row <- .sc.normalise.rows( matrix( colMeans( chosen ), 1L ) )
      spread <- mean( .sc.row.angle( chosen, mean.row[ rep( 1L, nrow( chosen ) ), , drop = FALSE ] ) )
      move <- .sc.row.angle( start[ f, ], mean.row )
      agreement[[ as.character( f ) ]] <- c( spread, move )
      if ( move > 0 && spread <= s$consensus.max.spread * move ) {
        current[ f, ] <- mean.row[ 1, ]
        if ( !is.null( allow ) )
          current[ f, ] <- .fix.clip.to.plausible( current[ f, ], reference[ f, ], allow[ f, ], s$plausibility.reset )$row
      }
    }
  }
  log <- do.call( rbind, log )
  moved <- rowSums( current != start ) > 0
  sig <- result$signature.log
  if ( nrow( sig ) ) {
    sig$rounds.accepted <- vapply( sig$fluorophore, function( nm )
      sum( vapply( strsplit( log$accepted, " | ", fixed = TRUE ), function( a ) nm %in% a, logical( 1 ) ) ), numeric( 1 ) )
    if ( shrinking ) sig$shrink.trust <- ifelse( steps.taken[ sig$index ] > 0, row.trust[ sig$index ], NA_real_ )
    sig$consensus.spread <- sig$consensus.move <- NA_real_
    for ( key in names( agreement ) ) {
      i <- match( as.integer( key ), sig$index )
      sig$consensus.spread[ i ] <- agreement[[ key ]][ 1 ]
      sig$consensus.move[ i ] <- agreement[[ key ]][ 2 ]
    }
    for ( i in seq_len( nrow( sig ) ) ) {
      f <- sig$index[ i ]
      if ( moved[ f ] ) {
        sig$accepted[ i ] <- TRUE
        sig$reason[ i ] <- if ( sig$rounds.accepted[ i ] == nrow( log ) ) "accepted" else
          sprintf( "accepted in %d of %d rounds", sig$rounds.accepted[ i ], nrow( log ) )
      } else if ( as.character( f ) %in% names( agreement ) ) {
        sig$accepted[ i ] <- FALSE
        sig$reason[ i ] <- "rounds.disagree"
      }
    }
  }
  result$signature.log <- sig
  result$accepted[] <- FALSE
  if ( nrow( sig ) ) result$accepted[ sig$index ] <- sig$accepted
  if ( !consensus ) current <- given
  result$spectra.start <- start
  result$spectra <- current
  result$smooth.log <- log
  result$majority.taken <- majority.taken
  result$settings$smooth.rounds <- rounds
  result$settings$smooth.fraction <- fraction
  result$settings$seed <- s$seed
  if ( !is.null( true.spectra ) ) {
    truth <- as.matrix( true.spectra )[ rownames( start ), colnames( start ), drop = FALSE ]
    deg.start <- .sc.row.angle( start, truth )
    deg.after <- .sc.row.angle( current, truth )
    result$recovery <- data.frame( fluorophore = rownames( start ), deg.start = deg.start, deg.phase1 = NA_real_,
                                   deg.after = deg.after,
                                   recovered = ifelse( deg.start < s$min.deg.start, 0, ( deg.start - deg.after ) / deg.start ),
                                   accepted = .sc.row.angle( start, current ) > 0, stringsAsFactors = FALSE )
  }
  result
}
