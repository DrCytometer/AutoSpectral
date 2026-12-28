# spectral_correction.R
#
# Spectral Correction on an experiment's fully stained samples, ported from
# Honeychrome's spectral_correction.py, and its use by the noise pipeline.
#
# Groups. Files with the same `correction.group` in the model's sample table
# are corrected together and each is unmixed with its group's corrected
# spectra. Bead files take no part. Each group's events are drawn as an equal
# share of `max.events` from each of its files.
#
# Unstained sample of a group. Given per group in `unstained`, else the
# unstained sample behind the AF profile most of the group's events are
# unmixed with (the file its negative envelope was measured on), else the
# noise model's unstained sample.
#
# Background. Every event is unmixed by per-cell AF with its own file's AF
# profile (the positivity-weighted choice with the profile's envelope,
# saturated detectors refitted, the AF abundance clamped), on the spectra of
# the round; bead files by least squares. A cell file or unstained sample
# without an AF profile is refused.
#
# Storage. The model's `corrections` part holds, per group, the corrected
# rows with an `active` flag each (set.correction.active()), the spread
# measured again on the controls under the group's corrected spectra, and the
# run's tables. The base spectra are never changed. When a file of a group
# is unmixed, the model is used with the group's active rows in place of the
# base rows (.corrected.model()).
#
# Events. The fully stained samples, the unstained sample and the controls
# are read in the event gating of the model's spillover spread (by default
# get.spectra.automated()'s cleaning: scatter maxima removed and the
# Area/Height singlet gate), as Honeychrome reads its base gate (Singlets).
#
# Simplifications of this version:
#   * a group's unstained sample is not matched by scatter, as Honeychrome's
#     Auto (scatter) does; it follows the group's AF profiles;
#   * with corrected spectra, the noise model, the settled spread, the AF
#     shape bends and the variant terms are used as they were learnt on the
#     base spectra, as in Honeychrome; the AF envelopes are measured again
#     from each profile's stored unstained events and the AF priors are
#     fitted again per file.

.SC.MAX.EVENTS <- 400000L
.SC.SEED <- 42L
.SC.MIN.EVENTS <- 200L
.SC.ALL.GROUP <- "All samples"
.SC.CONTROL.EVENTS <- 20000L
.SC.CONTROL.MIN <- 400L


#' @title Spectral Correction of Reference Spectra From Fully Stained Samples
#'
#' @description
#' Corrects reference spectra that are slightly wrong in a way single-stained
#' controls cannot show, using fully stained samples. A port of Honeychrome's
#' Spectral Correction; this replaces the 1.x `fix.my.unmix()`, whose
#' arguments are gone.
#'
#' **In plain terms.** Cells negative for a marker must read zero in that
#' marker's channel, whatever else they carry. When a dye's reference
#' spectrum is a little off (a bead control that does not match the cells, a
#' tandem that broke down differently in the sample), the dye's bright cells
#' lean away from zero in other dyes' channels in proportion to their
#' brightness. Single-stained controls cannot show this, because a control
#' is only compared with itself. The correction measures those leans, accepts
#' only those that pass checks built to tell spectral error from a second
#' marker on the same cells, from autofluorescence and from noise, and then
#' measures the dyes' spectra again from the stained cells themselves. With
#' smooth updates (the default) it runs in rounds on fresh halves of the
#' events, and the spectra move part of the way toward each round's result,
#' so the noise of one draw is averaged out; from round 6 phase two's gates
#' are lifted so that corrections the gates held back are taken once the
#' rows they accepted have settled.
#'
#' **The two phases.** Phase one builds a residual spillover matrix pair by
#' pair (source dye into target channel): a robust (Huber) line through the
#' centre of the events negative for the source, fitted on the source's
#' clearly positive events that are negative for the target. Each slope
#' earns a trust weight from its standard error, from how many clearly
#' positive events the source has beyond what the unstained sample gives,
#' from the agreement of a binned envelope line with a median line
#' (co-expression), from a joint lasso of the channel over every other dye,
#' from the share of the source's cells that lie on the lean (proportion
#' check), and from the share of its cells it would push below zero, judged
#' on each cell's own noise (hypernegative weight). The step taken is the
#' trusted part; phase one stops when every trusted coefficient has settled.
#' Phase two takes each changed dye's spectrum again from the raw events it
#' dominates (`extract.raw.signature()`, fitted jointly with the dyes present
#' on those events) and adopts it only when it passes its gates: a
#' plausible size (a detector may at most double, or gain 0.3% of the peak),
#' no autofluorescence-like change, no worse conditioning, less leakage into
#' the channels its cells are negative for, no second marker taken into the
#' row (co-expression gate), and a lower residual on its own events held out
#' from the fit (restricted residual gate). Phase one's own row, and for a
#' tandem its row with only the parent fraction changed, are tried when the
#' re-measured row fails a gate that says nothing against the row itself.
#' A row that misses some of the gates by a small margin is moved part of
#' the way instead of being refused (`gate.ramp`, see Details).
#'
#' **The maths** (u: compensated abundances; T: per-event boundaries):
#' T = margin x q(unstained) + kappa sqrt( u+ line + u+^2 square ), with the
#' line and square terms of each control's spread fitted on the controls
#' (`fitted.noise`); trust = prior / (prior + se^2) x weights; the step
#' S <- S + (trust x E) S, rows rescaled to a unit diagonal and their
#' back-solved rows held in the plausibility box; the noise SD of an event
#' in a target channel is sqrt( var_t + line_st x + square_st x^2 ).
#'
#' The events are read from the files in `gating` (an equal share of
#' `max.events` from each, seeded), and every event is unmixed by per-cell AF with its own
#' file's AF profile from the model's sample table (beads by least squares).
#' A cell file, or a cell unstained sample, without an AF profile stops the
#' run: autofluorescence left in its events would be read as spectral error.
#'
#' @param model An `autospectral.model` with the spectra, the spillover
#'   spread and the AF profiles of the files (see `prepare.unmixing()`).
#' @param fully.stained.sample Character, one or more fully stained FCS
#'   files, corrected together.
#' @param unstained.sample Character, the unstained FCS file whose events
#'   set the positivity thresholds. Default `NULL`: the unstained sample of
#'   the AF profile most of the events are unmixed with.
#' @param asp The AutoSpectral parameter list.
#' @param control.dir,control.def.file Optional, the single-stained controls.
#'   With them (and `fitted.noise`, on by default), each control's spread is
#'   fitted in two terms, per unit of brightness and per unit of brightness
#'   squared, to give each event's noise; without them the first-pass spread
#'   is used alone.
#' @param max.events Integer, the most events read from the unstained sample,
#'   and in total from the fully stained samples. Default `400000`.
#' @param seed Integer. Default `42`.
#' @param smooth.updates Logical, run in rounds (see above). Default `TRUE`.
#' @param fixed.fluorophores Character, fluorophores never corrected (for
#'   example FlowCode tags). They still count as target channels.
#' @param gating,singlet.quantiles,remove.doublets Which events of the fully
#'   stained samples, the unstained sample and the controls are read, as in
#'   `get.spillover.spread()`: `"automated"` (default), the cleaning
#'   `get.spectra.automated()` applies (scatter maxima removed and the
#'   Area/Height singlet gate), as Honeychrome reads its Singlets gate; a
#'   `flow.control` from `define.flow.control()`; or `"none"`, every event.
#' @param settings Named list of further settings (see Details). The ones
#'   worth changing: `spread.kappa` (2 to 4, default 3), `unstained.threshold`
#'   (0.95 to 0.99, default 0.95), `unstained.margin` (1.3 to 2, default
#'   1.3), `plausibility.floor` (0.003 to 0.01, default 0.003),
#'   `shared.direction` (shrink coefficients unrelated dyes share, default
#'   `FALSE`), `gate.ramp` (1.5 to 3, default 2, 0 for off; higher takes more
#'   of a row that misses a gate), `row.shrink.trust` (0 to 16, default 5; higher keeps rows
#'   nearer their controls), `smooth.rounds` (default 10), `smooth.mode`
#'   (`"damped"`, or `"consensus"` to keep only the corrections the rounds
#'   agree on).
#' @param true.spectra Optional known spectra, for testing: the result
#'   reports how far each row moved toward them.
#' @param use.rcpp Logical, use AutoSpectralRcpp's kernels when installed.
#'   Default `TRUE`.
#' @param threads Integer, threads. Default `asp$worker.process.n`.
#' @param verbose Logical. Default `TRUE`.
#'
#' @details
#' Every setting of Honeychrome's Spectral Correction is available through
#' `settings`, under its name with dots (for example `max.angle`,
#' `hypernegative.rule`); the defaults are Honeychrome's.
#'
#' Four settings, on by default, put a graded answer in the place of a yes
#' or no, so that a change in the ninth decimal of the starting spectra no
#' longer changes the result. `stable.draws`: every subsample and split of
#' the events follows one fixed random order of the events, so a set that
#' gains or loses an event keeps the rest of its subsample. `glasso.share`:
#' a pair's agreement with the joint lasso is scaled by the share of the
#' lasso's fits (on all events and on each half, at the chosen penalty and
#' its two neighbours) that keep the pair. `eligibility.ramp`: a pair's
#' coverage, rise and span tests scale its trust along a ramp from
#' `eligibility.low` (default 0.5) to `eligibility.high` (default 2) times
#' each cut, where otherwise a pair below a cut is refused.
#' `hypernegative.graded`: where the hypernegative weight lets only part of
#' a coefficient through, the coefficient stays whole and its trust is
#' multiplied by that part.
#'
#' `plausibility.ramp` (default 2, 0 for off) acts in the later rounds of
#' smooth updates, where the gates are lifted (`relax.from`). Under the
#' gates a detector may change by no more than its plausibility bound.
#' With the ramp, those later rounds keep the bound in a graded form: a
#' change up to the bound is kept whole, beyond it the change is brought
#' toward the bound along an S-curve in the logarithm of its size, and from
#' `plausibility.ramp` times the bound it is the bound. No row is refused
#' for the share of its change out of bounds. A second marker on a dye's
#' cells adds signal where the dye had none, which is the change the ramp
#' holds back, so less of a co-expressed dye is taken into a corrected
#' spectrum. `plausibility.ramp.parts` names where those rounds apply the
#' ramp: `"projection"` (phase one's back-solved rows), `"trial"` (phase
#' two's candidate rows) and `"step"` (the row after its step). The default
#' is `c( "trial", "step" )`: with the projection the result is not
#' reproducible from a start changed in its ninth decimal.
#'
#' `residual.ramp` (default `FALSE`): in those later rounds the held-out
#' residual of a row's own events, which the gates use as a yes or no,
#' scales the row's step instead: no step where the residual does not fall
#' with the candidate row, the whole step from a fall of `restricted.min.z`
#' standard errors, an S-curve between.
#'
#' `gate.ramp` (default 2, 0 for off) grades four of phase two's gates in the
#' rounds that apply them. Without it a row that misses a gate by any margin
#' is refused, and one that passes them all is moved the whole step to its
#' candidate, so a row close to a cut is corrected in one run and not in the
#' next. With it the gates scale the step. The fit (`max.resid`), the offset
#' (`max.intercept`) and the share of the change outside the plausibility
#' box (`plausibility.reject`) each allow the whole step at their cut and
#' none at `gate.ramp` times it, where the row is refused, with an S-curve in
#' the logarithm between: with t = log( value / cut ) / log( `gate.ramp` ),
#' share = 1 - t^2 ( 3 - 2 t ). The leakage gate allows the whole step where
#' the row's leakage falls to 1 + `leakage.margin` (0.9) of what it was and
#' none where it does not fall. The row moves the product of the four shares
#' of the way to its candidate. The remaining gates still refuse, and the
#' candidates tried after a refusal are judged without the ramp. The columns
#' `gate.share` and `gate.shares` of `signature.log` hold the share and the
#' gates that lowered it.
#'
#' `row.shrink.trust` (default 5, 0 for off) decides how much of a row's
#' correction is kept from how well the rounds of smooth updates agree on it.
#' Every round that moves a row measures it on its own draw of the events, so
#' the spectra the rounds returned show how uncertain their average is. The row
#' is held at its control spectrum plus a trust times the averaged correction,
#' trust = size / (size + `row.shrink.trust` x error), where `size` is the
#' squared length of the averaged correction and `error` the squared standard
#' error of the rounds' mean, both summed over the detectors. A correction many
#' times larger than its uncertainty is kept almost whole, and one the rounds
#' do not agree on stays near the control. The rounds of one run share events
#' and each starts from the last, so they understate how far two runs with
#' different seeds differ; the multiple of 5 makes up for that. A row moved by
#' fewer than two rounds, or taken whole from a tandem's majority line, is not
#' shrunk. The trust of each row is in the `shrink.trust` column of
#' `signature.log`.
#'
#' With `use.rcpp` and AutoSpectralRcpp installed, two further parts of
#' phase one run in compiled code: the proportion check and hypernegative
#' weight of every candidate coefficient (`check.kernel`, the same numbers
#' as in R) and the joint lasso (`lasso.kernel`, the same to about 1e-13).
#' `glasso.tol` (default 1e-12) is the duality gap the lasso path is solved
#' to, as a share of the target's sum of squares: solved this tightly the
#' path has one solution, so R and the compiled code agree.
#'
#' @return A list of class `autospectral.fix`: `spectra` (the panel's rows
#'   after correction), `spectra.corrected` (the model's spectra with the
#'   accepted rows), `accepted` (per fluorophore), `table` (one row per
#'   fluorophore phase one changed or phase two accepted: `fluorophore`,
#'   `angle` adopted, `phase.one.angle`, `result`, `accepted`, `n.events`),
#'   `spillover`, `trust`, the logs (`coefficient.log`, `source.log`,
#'   `signature.log`, `convergence.log`, `smooth.log`), `samples`, `events`,
#'   `unstained`, `pair.noise` and `settings`.
#'
#' @seealso [set.model.corrections()], [unmix.corrected()]
#'
#' @importFrom stats mad median qnorm quantile sd setNames lm.wfit
#' @export

fix.my.unmix <- function(
    model,
    fully.stained.sample,
    unstained.sample   = NULL,
    asp,
    control.dir        = NULL,
    control.def.file   = NULL,
    max.events         = .SC.MAX.EVENTS,
    seed               = .SC.SEED,
    smooth.updates     = TRUE,
    fixed.fluorophores = NULL,
    gating             = "automated",
    singlet.quantiles  = .GATING.SINGLET.QUANTILES,
    remove.doublets    = TRUE,
    settings           = list(),
    true.spectra       = NULL,
    use.rcpp           = TRUE,
    threads            = NULL,
    verbose            = TRUE
) {

  .check.model.class( model )
  if ( is.null( model$spread ) )
    stop( "The model holds no spillover spread. Run get.spillover.spread() first (see prepare.unmixing()).",
          call. = FALSE )
  files <- as.character( fully.stained.sample )
  missing <- files[ !file.exists( files ) ]
  if ( length( missing ) ) stop( "Fully stained sample(s) not found: ", paste( missing, collapse = ", " ), call. = FALSE )
  if ( is.null( threads ) ) threads <- asp$worker.process.n
  if ( is.null( threads ) || !is.finite( threads ) || threads == 0 ) threads <- parallelly::availableCores()
  threads <- as.integer( max( threads, 1L ) )
  gating <- .event.gating( gating, singlet.quantiles, remove.doublets )

  s <- .sc.settings( c( settings, list( seed = as.integer( seed ), smooth.updates = isTRUE( smooth.updates ),
                                        n.threads = threads, use.kernel = isTRUE( use.rcpp ),
                                        fixed.fluorophores = as.character( fixed.fluorophores ) ) ) )
  fast <- .per.cell.af.engine( use.rcpp, threads, asp )
  spectra <- model$spectra
  profiles <- vapply( files, function( f ) .sc.file.profile( model, f ), character( 1 ) )
  share <- max( 1L, as.integer( ceiling( max.events / length( files ) ) ) )

  if ( is.null( unstained.sample ) ) unstained.sample <- .sc.default.unstained( model, files, profiles )
  if ( is.na( unstained.sample ) || !file.exists( unstained.sample ) )
    stop( "No unstained sample for the correction: give `unstained.sample`.", call. = FALSE )
  u.profile <- .sc.unstained.profile( model, unstained.sample )
  .sc.check.af( model, c( files, unstained.sample ), c( profiles, u.profile ) )

  if ( verbose ) message( "\033[32m", "Spectral correction: reading the unstained sample ", basename( unstained.sample ), "\033[0m" )
  u.raw <- .sc.read.events( unstained.sample, model, max.events, seed, gating, asp )
  if ( nrow( u.raw ) < .SC.MIN.EVENTS )
    stop( "Only ", nrow( u.raw ), " unstained events in ", basename( unstained.sample ), ".", call. = FALSE )
  raws <- list()
  counts <- stats::setNames( integer( length( files ) ), basename( files ) )
  for ( i in seq_along( files ) ) {
    if ( verbose ) message( "\033[32m", sprintf( "Spectral correction: reading %s (%d/%d)", basename( files[ i ] ), i, length( files ) ), "\033[0m" )
    raws[[ i ]] <- .sc.read.events( files[ i ], model, share, seed, gating, asp )
    counts[ i ] <- nrow( raws[[ i ]] )
  }
  if ( sum( counts ) < .SC.MIN.EVENTS )
    stop( "Only ", sum( counts ), " fully stained events.", call. = FALSE )

  # AF libraries in order of events (the first gives the background row), then the unstained sample's
  ev.by.profile <- tapply( counts, profiles, sum )
  lib.keys <- names( sort( ev.by.profile[ !is.na( names( ev.by.profile ) ) ], decreasing = TRUE ) )
  lib.keys <- setdiff( lib.keys, NA_character_ )
  if ( !is.na( u.profile ) && !u.profile %in% lib.keys ) lib.keys <- c( lib.keys, u.profile )
  lib.spectra <- lapply( lib.keys, function( k ) .sc.library.spectra( model, k, colnames( spectra ) ) )
  offsets <- stats::setNames( c( 0L, cumsum( vapply( lib.spectra, nrow, integer( 1 ) ) ) )[ seq_along( lib.keys ) ],
                              lib.keys )
  background <- .sc.background( lib.spectra, ncol( spectra ) )
  base.spread <- .align.spread( model$spread$spillover.spread, rownames( spectra ) )

  libraries.for <- function( sp ) stats::setNames( lapply( lib.keys, function( k )
    .sc.library( model, k, sp, base.spread, asp ) ), lib.keys )
  base.libs <- libraries.for( spectra )

  pair.noise <- NULL
  if ( s$fitted.noise ) {
    if ( is.null( control.dir ) || is.null( control.def.file ) ) {
      if ( verbose ) message( "\033[32m", "Spectral correction: no controls given, so each event's noise comes from the first-pass ",
                              "spread alone.", "\033[0m" )
    } else {
      if ( verbose ) message( "\033[32m", "Spectral correction: fitting the noise of each control", "\033[0m" )
      pair.noise <- .sc.pair.noise( model, control.dir, control.def.file, asp,
                                    if ( is.na( u.profile ) ) NULL else base.libs[[ u.profile ]], fast, seed, verbose,
                                    gating )
    }
  }

  project.with <- function( sp, libs, keep = NULL ) {
    unstained <- .sc.concatenate( list( .sc.project( u.raw, sp, if ( is.na( u.profile ) ) NULL else libs[[ u.profile ]], fast ) ),
                                  list( if ( is.na( u.profile ) ) 0L else offsets[[ u.profile ]] ) )
    sizes <- vapply( raws, nrow, integer( 1 ) )
    starts <- c( 0L, cumsum( sizes ) )
    parts <- list()
    offs <- list()
    for ( i in seq_along( raws ) ) {
      rows <- if ( is.null( keep ) ) seq_len( sizes[ i ] ) else keep[ keep > starts[ i ] & keep <= starts[ i + 1L ] ] - starts[ i ]
      if ( !length( rows ) ) next
      lib <- if ( is.na( profiles[ i ] ) ) NULL else libs[[ profiles[ i ] ]]
      parts[[ length( parts ) + 1L ]] <- .sc.project( raws[[ i ]][ rows, , drop = FALSE ], sp, lib, fast )
      offs[[ length( offs ) + 1L ]] <- if ( is.na( profiles[ i ] ) ) 0L else offsets[[ profiles[ i ] ]]
    }
    list( unstained = unstained, stained = .sc.concatenate( parts, offs ), background = background )
  }

  tandems <- .fix.tandem.pairs( rownames( spectra ) )
  smooth <- s$smooth.updates && s$smooth.rounds > 1L
  t0 <- Sys.time()
  say <- if ( verbose ) function( text ) message( "\033[32m", "Spectral correction: ", text, "\033[0m" ) else NULL
  result <- if ( smooth ) {
    project <- function( sp, keep ) {
      libs <- if ( all( sp == spectra ) ) base.libs else libraries.for( sp )
      project.with( sp, libs, keep )
    }
    .sc.smooth( spectra, project, sum( counts ), s, progress = say, true.spectra = true.spectra, spread = base.spread,
                pair.noise = pair.noise, tandems = tandems )
  } else {
    proj <- project.with( spectra, base.libs )
    .sc.fix( spectra, proj$unstained, proj$stained, proj$background, s, spread = base.spread, pair.noise = pair.noise,
             tandems = tandems, true.spectra = true.spectra, progress = say )
  }
  if ( verbose ) message( "\033[32m", sprintf( "Spectral correction: %d events, %.1f s, %d row(s) corrected.", sum( counts ),
                                   as.numeric( difftime( Sys.time(), t0, units = "secs" ) ), sum( result$accepted ) ), "\033[0m" )

  corrected <- spectra
  corrected[ result$accepted, ] <- result$spectra[ result$accepted, , drop = FALSE ]
  result$spectra.corrected <- corrected
  result$table <- .sc.result.table( result )
  result$samples <- files
  result$events <- counts
  result$unstained <- unstained.sample
  result$n.unstained <- nrow( u.raw )
  result$pair.noise <- pair.noise
  result$af.profiles <- stats::setNames( profiles, basename( files ) )
  result$gating <- .gating.description( gating )
  result
}


#' @export
print.autospectral.fix <- function( x, ... ) {
  cat( sprintf( "Spectral correction: %d fluorophores, %d row(s) corrected, %s\n", length( x$fluorophores ),
                sum( x$accepted ), x$settings$stop.reason ) )
  if ( !is.null( x$table ) && nrow( x$table ) ) print( x$table, row.names = FALSE )
  invisible( x )
}


# ---------------------------------------------------------------------------
# Events and projections
# ---------------------------------------------------------------------------

# At most `cap` events of a file's detectors in the gating, a seeded random
# subsample (the seed depends on the file name, so each file draws its own
# rows). Without gating only the drawn rows are read.
.sc.read.events <- function( path, model, cap, seed, gating = NULL, asp = NULL ) {
  key <- sum( utf8ToInt( basename( path ) ) * seq_along( utf8ToInt( basename( path ) ) ) )
  if ( is.null( gating ) || identical( gating$type, "none" ) ) {
    total <- as.numeric( readFCSheader( path, keyword = "$TOT" )[[ 1 ]] )
    rows <- .sc.with.seed( seed, .subsample.idx( total, cap, .sc.seed( seed, key ) ) )
    raw <- if ( length( rows ) == total ) readFCS( path, columns = model$detectors ) else
      readFCS( path, columns = model$detectors, rows = rows )
    return( .model.raw( raw, model ) )
  }
  raw <- .read.gated.events( path, model$detectors, gating, asp )
  rows <- .sc.with.seed( seed, .subsample.idx( nrow( raw ), cap, .sc.seed( seed, key ) ) )
  .model.raw( raw[ rows, , drop = FALSE ], model )
}

# The AF library of one of the model's profiles, or of several combined
# (named together, separated by ";"), on the given spectra: each profile's
# envelope measured again from its stored unstained events when the spectra
# differ from the ones it was measured with, carrying the first-pass spread.
.sc.library <- function( model, profile, spectra, spread, asp ) {
  names <- .af.profile.names( profile )
  afs <- lapply( names, function( p ) .refresh.af.envelope( model$af.profiles[[ p ]], spectra ) )
  ceiling <- if ( is.null( asp$expr.data.max ) ) Inf else asp$expr.data.max
  env <- .combine.af.envelopes( lapply( afs, .runtime.af.envelope, spectra = spectra, spread = spread,
                                        ceiling = ceiling ), vapply( afs, nrow, integer( 1 ) ) )
  af <- do.call( rbind, lapply( afs, function( a ) unclass( as.matrix( a ) )[ , colnames( spectra ), drop = FALSE ] ) )
  lib <- .af.library( spectra, af, env )
  lib$profile.name <- profile
  lib
}

# The stacked AF spectra of a library key (one profile, or several separated
# by ";") on the given detectors.
.sc.library.spectra <- function( model, key, detectors ) {
  do.call( rbind, lapply( .af.profile.names( key ), function( p )
    unclass( as.matrix( model$af.profiles[[ p ]] ) )[ , detectors, drop = FALSE ] ) )
}

# Events unmixed by per-cell AF with a library (by least squares without
# one): abundance (uncompensated), residual (raw less each event's AF),
# af.idx (1-based row of the library, 0 for none) and af.scale.
.sc.project <- function( raw, spectra, lib, fast ) {
  n <- nrow( raw )
  if ( is.null( lib ) )
    return( list( abundance = .sc.unmix.ols( raw, spectra ), residual = raw, af.idx = integer( n ),
                  af.scale = numeric( n ) ) )
  out <- .per.cell.af( raw, lib, fast = fast )
  af.rows <- lib$af[ out$af.index, , drop = FALSE ]
  list( abundance = unname( out$fluorophores ), residual = raw - out$af * af.rows,
        af.idx = as.integer( out$af.index ), af.scale = as.numeric( out$af ) )
}

# A file's AF profile in the model: its row of the sample table, else none
# for bead files, else the model's only profile.
.sc.file.profile <- function( model, file ) {
  row <- .sample.row( model, file )
  particle <- if ( !is.null( row ) ) row$particle else .sample.particle( model, file )
  if ( identical( particle, "beads" ) ) return( NA_character_ )
  profile <- .default.af.profile( model, row, particle )
  if ( identical( profile, "auto" ) )
    stop( basename( file ), " has AF profile \"auto\": name its profile in the model's sample table ",
          "(set.model.samples()).", call. = FALSE )
  if ( is.na( profile ) ) return( profile )
  unknown <- setdiff( .af.profile.names( profile ), names( model$af.profiles ) )
  if ( length( unknown ) )
    stop( "The model holds no AF profile called ", paste( unknown, collapse = ", " ), ".", call. = FALSE )
  paste( .af.profile.names( profile ), collapse = ";" )
}

# The unstained sample behind the AF profile most of the events use, else
# the noise model's unstained sample.
.sc.default.unstained <- function( model, files, profiles ) {
  used <- profiles[ !is.na( profiles ) ]
  if ( length( used ) ) {
    top <- names( sort( table( used ), decreasing = TRUE ) )[ 1 ]
    path <- .af.reference.path( model, .af.profile.names( top ) )
    if ( !is.na( path ) ) return( path )
  }
  u <- model$noise.model$unstained
  if ( !is.null( u ) && !is.na( u ) && file.exists( u ) ) return( u )
  NA_character_
}

# The unstained sample's AF profiles, as Honeychrome takes them: those its
# row of the sample table names, else every profile measured on it, else the
# model's only profile. NA for beads and where none of these holds.
.sc.unstained.profile <- function( model, unstained ) {
  row <- .sample.row( model, unstained )
  assigned <- if ( is.null( row ) ) character( 0 ) else
    intersect( .af.profile.names( row$af.profile ), names( model$af.profiles ) )
  if ( length( assigned ) ) return( paste( assigned, collapse = ";" ) )
  measured <- Filter( function( nm ) {
    env <- attr( model$af.profiles[[ nm ]], "af.envelope" )
    !is.null( env ) && identical( tolower( basename( as.character( env$unstained.file ) ) ), tolower( basename( unstained ) ) )
  }, names( model$af.profiles ) )
  if ( length( measured ) ) return( paste( measured, collapse = ";" ) )
  if ( is.null( row ) && length( model$af.profiles ) == 1L &&
       !identical( .sample.particle( model, unstained ), "beads" ) ) return( names( model$af.profiles ) )
  NA_character_
}

# Stops where a cell file has no AF profile: its autofluorescence would be
# read as spectral error. Beads are unmixed without AF and are not checked.
.sc.check.af <- function( model, files, profiles ) {
  bare <- vapply( files, function( f ) !identical( .sample.particle( model, f ), "beads" ), logical( 1 ) ) &
    is.na( profiles )
  if ( any( bare ) )
    stop( "Spectral Correction needs an AF profile for every cell sample. No AF profile assigned: ",
          paste( unique( basename( files[ bare ] ) ), collapse = ", " ),
          ". Name each file's profile in the model's sample table (set.model.samples()).", call. = FALSE )
  invisible( TRUE )
}

# Each control's spread in two terms (source x target over the panel): read
# on the control's events unmixed as the samples are (cell controls with
# per-cell AF from `lib`, beads by least squares), through its bright events
# (own abundance above 2% of its 99th percentile, at most 20,000).
.sc.pair.noise <- function( model, control.dir, control.def.file, asp, lib, fast, seed, verbose,
                            gating = NULL ) {
  fluors <- rownames( model$spectra )
  controls <- tryCatch( .control.file.controls( model, control.dir, control.def.file, asp, FALSE, "fix.my.unmix()" ),
                        error = function( e ) {
                          warning( "Spectral correction: the controls could not be read (", conditionMessage( e ),
                                   "); each event's noise comes from the first-pass spread.", call. = FALSE )
                          NULL } )
  if ( is.null( controls ) ) return( NULL )
  n <- length( fluors )
  line <- square <- matrix( 0, n, n, dimnames = list( fluors, fluors ) )
  fitted <- 0L
  for ( k in seq_len( nrow( controls ) ) ) {
    i <- controls$fluor.idx[ k ]
    path <- file.path( control.dir, controls$file[ k ] )
    raw <- tryCatch( .model.raw( .read.gated.events( path, model$detectors, gating, asp ), model ),
                     error = function( e ) {
      warning( "Spectral correction: control ", controls$file[ k ], " not read for its noise (", conditionMessage( e ),
               ").", call. = FALSE )
      NULL } )
    if ( is.null( raw ) || nrow( raw ) < .SC.CONTROL.MIN ) next
    use.lib <- controls$particle[ k ] == "cells" && !is.null( lib )
    unmixed <- if ( use.lib ) .per.cell.af( raw, lib, fast = fast )$fluorophores else .sc.unmix.ols( raw, model$spectra )
    own <- unmixed[ , i ]
    bright <- which( own > 0.02 * .sc.quantile( own, 0.99 ) )
    bright <- .sc.with.seed( .sc.seed( seed, 7L, i ), .sc.draw( bright, .SC.CONTROL.EVENTS ) )
    if ( length( bright ) < .SC.CONTROL.MIN ) next
    terms <- .variance.growth( own[ bright ], unmixed[ bright, , drop = FALSE ], square = TRUE )
    line[ i, ] <- terms$per.unit
    square[ i, ] <- terms$per.square
    line[ i, i ] <- square[ i, i ] <- 0
    fitted <- fitted + 1L
  }
  if ( verbose ) message( "\033[32m", "Spectral correction: noise fitted for ", fitted, " control(s).", "\033[0m" )
  if ( fitted ) list( line = line, square = square ) else NULL
}

# One row per fluorophore phase one changed or phase two accepted.
.sc.result.table <- function( result ) {
  implied <- .sc.row.angle( result$spectra.start, result$spectra.backsolved )
  adopted <- .sc.row.angle( result$spectra.start, result$spectra )
  flagged <- apply( abs( result$spillover - diag( length( result$fluorophores ) ) ), 1, max ) >=
    result$settings$convergence.threshold
  sig <- result$signature.log
  empty <- data.frame( fluorophore = character( 0 ), angle = numeric( 0 ), phase.one.angle = numeric( 0 ),
                       result = character( 0 ), accepted = logical( 0 ), n.events = integer( 0 ) )
  if ( !nrow( sig ) ) return( empty )
  keep <- sig$accepted | flagged[ sig$index ]
  if ( !any( keep ) ) return( empty )
  sig <- sig[ keep, , drop = FALSE ]
  out <- data.frame( fluorophore = result$fluorophores[ sig$index ],
                     angle = ifelse( sig$accepted, adopted[ sig$index ], 0 ),
                     phase.one.angle = implied[ sig$index ], result = sig$reason, accepted = sig$accepted,
                     n.events = as.integer( sig$n.events ), stringsAsFactors = FALSE )
  out <- out[ order( -out$accepted, -out$angle, -out$phase.one.angle ), , drop = FALSE ]
  rownames( out ) <- NULL
  out
}


# ---------------------------------------------------------------------------
# Corrections in the model
# ---------------------------------------------------------------------------

#' @title Run Spectral Correction for the Groups of a Model and Store It
#'
#' @description
#' Runs `fix.my.unmix()` for each correction group of the model's sample
#' table (or of `groups`), measures the spillover spread again on the
#' controls under each group's corrected spectra, and stores the result in
#' the model's `corrections` part. From then on `unmix.fcs()` and
#' `unmix.folder()` (`pipeline = "noise"`, `use.corrections = TRUE`) unmix
#' each file of a group with the group's active corrected rows in place of
#' the base rows. The base spectra are not changed; untick a row with
#' `set.correction.active()`.
#'
#' Bead files take no part. The events are read in the gating the model's
#' spread was measured in (`gating` of `get.spillover.spread()`). A group
#' whose files, unstained sample, settings and model are unchanged since it
#' was stored is kept unless `refit`.
#'
#' @param model An `autospectral.model` (see `prepare.unmixing()`) whose
#'   sample table gives each file's AF profile and correction group.
#' @param asp The AutoSpectral parameter list.
#' @param control.dir,control.def.file The single-stained controls: each
#'   control's noise (see `fix.my.unmix()`) and the spread under the
#'   corrected spectra. Without them, neither is measured.
#' @param groups Optional named list, group name to fully stained files.
#'   Default `NULL`: the sample table's `correction.group` column (cell files
#'   only).
#' @param unstained Optional named character vector, group name to unstained
#'   FCS file. Groups not named take the default of `fix.my.unmix()`.
#' @param max.events,seed,smooth.updates,fixed.fluorophores,settings As in
#'   `fix.my.unmix()`.
#' @param output.dir Optional folder for each group's tables (corrections,
#'   phase one's coefficients, the sources) and spectra figure.
#' @param refit Logical, run every group again. Default `FALSE`.
#' @param use.rcpp,threads,verbose As in `fix.my.unmix()`.
#'
#' @return The model with its `corrections` part set.
#'
#' @seealso [fix.my.unmix()], [set.correction.active()], [unmix.corrected()]
#'
#' @export

set.model.corrections <- function(
    model,
    asp,
    control.dir        = NULL,
    control.def.file   = NULL,
    groups             = NULL,
    unstained          = NULL,
    max.events         = .SC.MAX.EVENTS,
    seed               = .SC.SEED,
    smooth.updates     = TRUE,
    fixed.fluorophores = NULL,
    settings           = list(),
    output.dir         = NULL,
    refit              = FALSE,
    use.rcpp           = TRUE,
    threads            = NULL,
    verbose            = TRUE
) {

  .check.model.class( model )
  groups <- if ( is.null( groups ) ) .correction.groups( model ) else lapply( groups, as.character )
  if ( !length( groups ) )
    stop( "No correction group: set `correction.group` in the model's sample table (set.model.samples()) or give ",
          "`groups`.", call. = FALSE )
  stored <- model$corrections
  base.fp <- model$fingerprint$spectra
  gating.args <- suppressWarnings( .spread.gating.args( model$spread ) )
  out.groups <- list()
  for ( g in names( groups ) ) {
    files <- groups[[ g ]]
    u.file <- if ( !is.null( unstained ) && !is.null( unstained[ g ] ) && !is.na( unstained[ g ] ) ) unstained[[ g ]] else NULL
    inputs <- .sc.group.inputs( model, files, u.file, control.def.file, max.events, seed, smooth.updates,
                                fixed.fluorophores, settings, gating.args )
    old <- if ( is.null( stored ) ) NULL else stored$groups[[ g ]]
    if ( !refit && !is.null( old ) && identical( old$inputs, inputs ) ) {
      if ( verbose ) message( "\033[32m", "Spectral correction, ", g, ": inputs unchanged, kept.", "\033[0m" )
      out.groups[[ g ]] <- old
      next
    }
    if ( verbose ) message( "\033[34m", "Spectral correction, group ", g, " (", length( files ), " file(s))", "\033[0m" )
    res <- do.call( fix.my.unmix, c(
      list( model, files, u.file, asp, control.dir = control.dir, control.def.file = control.def.file,
            max.events = max.events, seed = seed, smooth.updates = smooth.updates,
            fixed.fluorophores = fixed.fluorophores, settings = settings, use.rcpp = use.rcpp,
            threads = threads, verbose = verbose ), gating.args ) )
    rows <- res$table[ res$table$accepted, , drop = FALSE ]
    spread <- NULL
    if ( nrow( rows ) && !is.null( control.dir ) && !is.null( control.def.file ) ) {
      if ( verbose ) message( "\033[32m", "Spectral correction, ", g, ": spillover spread under the corrected spectra", "\033[0m" )
      spread <- tryCatch( do.call( get.spillover.spread, c(
                            list( control.dir, control.def.file, asp, spectra = res$spectra.corrected,
                                  figures = FALSE, output.dir = tempdir(), verbose = FALSE ),
                            gating.args ) ),
                          error = function( e ) {
                            warning( "Spectral correction, ", g, ": the spread under the corrected spectra could ",
                                     "not be measured (", conditionMessage( e ), "); the base spread is used.",
                                     call. = FALSE )
                            NULL } )
    }
    entry <- list(
      samples = res$samples, unstained = res$unstained, events = res$events, n.unstained = res$n.unstained,
      af.profiles = res$af.profiles, gating = res$gating,
      fluorophores = data.frame( fluorophore = rows$fluorophore, active = rep( TRUE, nrow( rows ) ),
                                 angle = rows$angle, stringsAsFactors = FALSE ),
      spectra = res$spectra.corrected, spread = spread,
      iterations = nrow( res$convergence.log ), smooth.rounds = if ( is.null( res$smooth.log ) ) 1L else nrow( res$smooth.log ),
      stop.reason = res$settings$stop.reason, n.coefficients = sum( res$trust > 0 & !diag( nrow( res$trust ) ) ),
      table = res$table, signature.log = res$signature.log, smooth.log = res$smooth.log,
      fitted = Sys.time(), inputs = inputs )
    if ( !is.null( output.dir ) ) .sc.write.outputs( output.dir, g, res, model$spectra )
    out.groups[[ g ]] <- entry
  }
  corrections <- list( base.fingerprint = base.fp, groups = out.groups )
  class( corrections ) <- "autospectral.corrections"
  attr( corrections, "built.from" ) <- .built.from(
    model$spectra, control.def.file, step = "set.model.corrections()",
    settings = list( max.events = max.events, seed = seed, smooth.updates = smooth.updates,
                     fixed.fluorophores = fixed.fluorophores, settings = settings ) )
  set.model.part( model, "corrections", corrections )
}


#' @export
print.autospectral.corrections <- function( x, ... ) {
  cat( sprintf( "Spectral corrections: %d group(s)\n", length( x$groups ) ) )
  for ( g in names( x$groups ) ) {
    e <- x$groups[[ g ]]
    fl <- e$fluorophores
    cat( sprintf( "  %s: %d file(s), %d row(s) corrected (%d active)%s\n", g, length( e$samples ), nrow( fl ),
                  sum( fl$active ), if ( nrow( fl ) ) paste0( ": ", paste( sprintf( "%s%s %.2f deg", fl$fluorophore,
                    ifelse( fl$active, "", " (inactive)" ), fl$angle ), collapse = ", " ) ) else "" ) )
  }
  invisible( x )
}


#' @title Tick or Untick a Corrected Row
#'
#' @description
#' Sets whether a corrected fluorophore of a correction group is used when
#' the group's files are unmixed. An inactive row keeps its base spectrum.
#'
#' @param model An `autospectral.model` holding corrections.
#' @param group Character, the correction group.
#' @param fluorophore Character, one or more corrected fluorophores.
#' @param active Logical. Default `TRUE`.
#'
#' @return The model.
#'
#' @export

set.correction.active <- function( model, group, fluorophore, active = TRUE ) {
  .check.model.class( model )
  g <- model$corrections$groups[[ group ]]
  if ( is.null( g ) ) stop( "The model holds no correction group called ", group, ".", call. = FALSE )
  hit <- match( fluorophore, g$fluorophores$fluorophore )
  if ( anyNA( hit ) )
    stop( "Not corrected in group ", group, ": ", paste( fluorophore[ is.na( hit ) ], collapse = ", " ), ".", call. = FALSE )
  model$corrections$groups[[ group ]]$fluorophores$active[ hit ] <- as.logical( active )
  model
}


#' @title Correct, Then Unmix
#'
#' @description
#' Runs Spectral Correction on the fully stained files of `fcs.dir` and
#' unmixes them with the corrected spectra: the files are entered in the
#' model's sample table, given correction groups (`groups`),
#' corrected (`set.model.corrections()`, which keeps groups whose inputs are
#' unchanged), and unmixed by `unmix.folder( pipeline = "noise" )`. The
#' correction tables and figures are saved in `output.dir` before any file
#' is unmixed.
#'
#' @param fcs.dir Character, the folder of the fully stained files.
#' @param model An `autospectral.model` (see `prepare.unmixing()`).
#' @param asp The AutoSpectral parameter list.
#' @param control.dir,control.def.file The single-stained controls (see
#'   `set.model.corrections()`).
#' @param groups `"table"` (default: the sample table's correction groups),
#'   `"all"` (one group of every cell file without one) or `"folder"` (one
#'   group per folder).
#' @param af.assignment As in `unmix.folder()`.
#' @param output.dir Character, folder of the unmixed files and the
#'   correction tables. Default `asp$unmixed.fcs.dir`.
#' @param correction.args Named list of further arguments to
#'   `set.model.corrections()`.
#' @param ... Further arguments to `unmix.folder()`.
#'
#' @return Invisibly, the model with its corrections and sample table.
#'
#' @export

unmix.corrected <- function( fcs.dir, model, asp, control.dir = NULL, control.def.file = NULL,
                             groups = c( "table", "all", "folder" ), af.assignment = NULL, output.dir = NULL,
                             correction.args = list(), ... ) {
  .check.model.class( model )
  groups <- match.arg( groups )
  if ( is.null( output.dir ) ) output.dir <- asp$unmixed.fcs.dir
  files <- list.files( fcs.dir, pattern = "\\.fcs$", ignore.case = TRUE, full.names = TRUE )
  if ( !length( files ) ) stop( "No FCS files in ", fcs.dir, ".", call. = FALSE )
  model <- .noise.folder.samples( model, files, af.assignment )
  model <- set.model.samples( model, .assign.correction.groups( model$samples, groups, files ) )
  model <- do.call( set.model.corrections, .with.args(
    list( model = model, asp = asp, control.dir = control.dir, control.def.file = control.def.file,
          output.dir = file.path( output.dir, "spectral_correction" ) ), correction.args ) )
  dots <- list( ... )
  invisible( do.call( unmix.folder, c( list( fcs.dir = fcs.dir, asp = asp, model = model, pipeline = "noise",
                                            output.dir = output.dir ), dots ) ) )
}


# The sample table with correction groups filled in for cell files without
# one (and not named in `exclude`): "all" one group, "folder" one per folder
# (`folders`, one per file of `files`, else each file's folder name);
# "table" leaves it.
.assign.correction.groups <- function( samples, groups, files = samples$file, folders = NULL,
                                       exclude = character( 0 ) ) {
  if ( groups == "table" ) return( samples )
  open <- samples$particle == "cells" & is.na( samples$correction.group ) &
    basename( samples$file ) %in% basename( files ) & !basename( samples$file ) %in% exclude
  if ( groups == "all" ) {
    samples$correction.group[ open ] <- .SC.ALL.GROUP
  } else {
    where <- if ( is.null( folders ) ) basename( dirname( samples$file ) ) else
      folders[ match( basename( samples$file ), basename( files ) ) ]
    samples$correction.group[ open ] <- where[ open ]
  }
  samples
}

# {group: files} from the model's sample table (cell files with a group).
.correction.groups <- function( model ) {
  s <- model$samples
  if ( is.null( s ) ) return( list() )
  s <- s[ s$particle == "cells" & !is.na( s$correction.group ) & nzchar( s$correction.group ), , drop = FALSE ]
  if ( !nrow( s ) ) return( list() )
  split( s$file, s$correction.group )
}

# What a group's correction is built from: the model's parts it reads, its
# files and unstained sample, and the settings with their defaults, so a
# correction stored under other defaults is run again.
.sc.group.inputs <- function( model, files, unstained, control.def.file, max.events, seed, smooth.updates,
                              fixed.fluorophores, settings, gating.args = NULL ) {
  profiles <- .af.profile.names( vapply( files, function( f ) .sc.file.profile( model, f ), character( 1 ) ) )
  .object.fingerprint( list(
    spectra = model$fingerprint$spectra,
    spread = .object.fingerprint( model$spread$spillover.spread ),
    profiles = vapply( profiles, function( p ) .af.profile.fingerprint( model$af.profiles[[ p ]] ), character( 1 ) ),
    files = .files.info( files ), unstained = if ( is.null( unstained ) ) NULL else .files.info( unstained ),
    controls = .file.fingerprint( control.def.file ),
    gating = if ( is.null( gating.args ) ) NULL else
      .gating.description( .event.gating( gating.args$gating, gating.args$singlet.quantiles,
                                          gating.args$remove.doublets ) ),
    settings = list( max.events = max.events, seed = seed, smooth.updates = smooth.updates,
                     fixed = fixed.fluorophores, settings = .sc.settings( settings ) ),
    version = as.character( utils::packageVersion( "AutoSpectral" ) ) ) )
}

# The group a file is unmixed with: its sample table's correction group when
# the model holds that group, else the group whose run used the file.
.correction.group.of <- function( model, fcs.file ) {
  groups <- model$corrections$groups
  if ( !length( groups ) ) return( NA_character_ )
  row <- .sample.row( model, fcs.file )
  if ( !is.null( row ) ) {
    if ( identical( row$particle, "beads" ) ) return( NA_character_ )
    g <- row$correction.group
    if ( !is.na( g ) && g %in% names( groups ) ) return( g )
  }
  for ( g in names( groups ) ) if ( basename( fcs.file ) %in% basename( groups[[ g ]]$samples ) ) return( g )
  NA_character_
}

# The model with a correction group's active rows in place of the base rows,
# and what follows the spectra derived for them: the group's spread (the base
# one when rows were unticked and it is nearer), AF envelopes measured again,
# AF shape bends, settled spread and variant terms carried over, AF priors
# dropped (fitted again per file).
.corrected.model <- function( model, group ) {
  g <- model$corrections$groups[[ group ]]
  rows <- g$fluorophores$fluorophore[ g$fluorophores$active ]
  if ( !length( rows ) ) return( model )
  base <- model$spectra
  spectra <- base
  spectra[ rows, ] <- g$spectra[ rows, , drop = FALSE ]
  fp <- .spectra.fingerprint( spectra )
  restamp <- function( x ) {
    if ( is.null( x ) ) return( x )
    st <- attr( x, "built.from" )
    if ( !is.null( st ) ) {
      st$spectra <- fp
      attr( x, "built.from" ) <- st
    }
    x
  }
  m <- model
  m$spectra <- spectra
  m$fingerprint$spectra <- fp
  spread <- model$spread
  if ( !is.null( g$spread ) ) {
    near <- function( sp ) max( .sc.row.angle( sp, spectra ) )
    if ( near( g$spectra ) <= near( base ) ) spread <- g$spread
  }
  m$spread <- restamp( spread )
  m$noise.model <- restamp( m$noise.model )
  m$corrections <- restamp( m$corrections )
  m$af.profiles <- lapply( m$af.profiles, .refresh.af.envelope, spectra = spectra )
  if ( length( m$af.bend ) ) {
    for ( p in names( m$af.bend ) ) {
      names.p <- .af.profile.names( p )
      if ( !length( names.p ) || !all( names.p %in% names( m$af.profiles ) ) || is.null( m$af.bend[[ p ]] ) ) next
      b <- restamp( m$af.bend[[ p ]] )
      b$profile.fingerprint <- .af.library.fingerprint( m$af.profiles[ names.p ] )
      m$af.bend[[ p ]] <- b
    }
    m$af.bend <- restamp( m$af.bend )
  }
  if ( !is.null( m$settled.spread ) ) {
    st <- restamp( m$settled.spread )
    st$inputs <- .settled.inputs( m, st$controls$af.profile )
    m$settled.spread <- st
  }
  if ( !is.null( m$variant.terms ) ) {
    vt <- restamp( m$variant.terms )
    vt$inputs <- .terms.inputs( m )
    m$variant.terms <- vt
  }
  m$af.priors <- list()
  attr( m, "correction.group" ) <- group
  m
}


# ---------------------------------------------------------------------------
# Outputs
# ---------------------------------------------------------------------------

# A group's tables and a figure of the corrected rows against their base
# rows, in output.dir.
.sc.write.outputs <- function( output.dir, group, res, base ) {
  dir.create( output.dir, recursive = TRUE, showWarnings = FALSE )
  stem <- file.path( output.dir, paste0( "spectral_correction_", gsub( "[^A-Za-z0-9._-]+", "_", group ) ) )
  utils::write.csv( res$table, paste0( stem, ".csv" ), row.names = FALSE )
  utils::write.csv( res$coefficient.log, paste0( stem, "_coefficients.csv" ), row.names = FALSE )
  utils::write.csv( res$source.log, paste0( stem, "_sources.csv" ), row.names = FALSE )
  utils::write.csv( res$signature.log, paste0( stem, "_signatures.csv" ), row.names = FALSE )
  utils::write.csv( res$spectra.corrected, paste0( stem, "_spectra.csv" ) )
  rows <- res$table$fluorophore[ res$table$accepted ]
  if ( !length( rows ) ) return( invisible( NULL ) )
  long <- do.call( rbind, lapply( rows, function( f ) rbind(
    data.frame( fluorophore = f, detector = colnames( base ), position = seq_len( ncol( base ) ),
                value = base[ f, ], spectrum = "Base", stringsAsFactors = FALSE ),
    data.frame( fluorophore = f, detector = colnames( base ), position = seq_len( ncol( base ) ),
                value = res$spectra.corrected[ f, ], spectrum = "Corrected", stringsAsFactors = FALSE ) ) ) )
  p <- ggplot2::ggplot( long, ggplot2::aes( x = position, y = value, colour = spectrum ) ) +
    ggplot2::geom_line( linewidth = 0.6 ) +
    ggplot2::facet_wrap( ~ fluorophore, ncol = 3 ) +
    ggplot2::scale_colour_manual( values = c( Base = "grey55", Corrected = "#d6604d" ), name = NULL ) +
    ggplot2::scale_x_continuous( breaks = seq_len( ncol( base ) ), labels = colnames( base ) ) +
    ggplot2::labs( x = "Detector", y = "Normalised signal", title = paste( "Spectral correction:", group ) ) +
    ggplot2::theme_classic( base_size = 9 ) +
    ggplot2::theme( axis.text.x = ggplot2::element_text( angle = 90, hjust = 1, vjust = 0.5, size = 5 ),
                    legend.position = "top" )
  ggplot2::ggsave( paste0( stem, "_spectra.png" ), p, width = 9,
                   height = 1.2 + 2.2 * ceiling( length( rows ) / 3 ), dpi = 150, limitsize = FALSE )
  invisible( NULL )
}
