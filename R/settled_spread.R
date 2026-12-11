# settled_spread.R
#
# The spillover spread measured again on the single-stained controls as the
# noise-model unmixing (M2pg) itself unmixes them, repeated until it stops
# changing. Ported from Honeychrome's spread_model.py (settle_spread,
# refit_spread, variance_terms).
#
# Simplifications of this version:
#   * Each control is read in the gating the spectra were isolated with
#     (`gating`: the cleaning of get.spectra.automated() or a
#     define.flow.control() flow.control), as get.spillover.spread() reads
#     it; Honeychrome reads the events inside its base gate (Singlets, else
#     Cells).
#   * Events are picked with R's random number generator, so the events read
#     from each control are not the ones Honeychrome reads.
#   * A cell control is unmixed with the AF profile extracted from its
#     universal negative (extracted when the model has none), else with the
#     model's only AF profile. A control left without a profile (several
#     profiles, none from its negative) keeps its first-pass row; Honeychrome
#     would match an unstained sample by scatter.
#   * Each cell control's AF prior is fitted once under the first-pass spread
#     and kept through the rounds, as Honeychrome's Model Noise does.
#   * The settled spread is used by M2pg with AF. Samples without AF and bead
#     samples keep the first-pass spread, as does the per-cell AF choice of
#     unmix.per.cell.af(); AF priors and AF shape bends are fitted under the
#     settled spread once the model holds it.

.SETTLE.MAX.ROUNDS      <- 8L
.SETTLE.CHANGE          <- 0.01
.SETTLE.MAX.EVENTS      <- 20000L
.SETTLE.MIN.EVENTS      <- 1000L
.SETTLE.BRIGHT.SHARE    <- 0.02
.SETTLE.N.BINS          <- 20L
.SETTLE.SEED            <- 0L
.SETTLE.MIN.MOVE        <- 0.002
.SETTLE.MIN.TARGETS     <- 5L


#' @title Settle the Spillover Spread on the Controls
#'
#' @description
#' Measures the spillover spread again on the single-stained controls as the
#' noise-model unmixing (`unmix.m2pg()`) unmixes them, and repeats until the
#' measurement stops changing.
#'
#' In plain terms: the first-pass spread (`get.spillover.spread()`) is
#' measured on a plain least-squares fit of each control, before any per-cell
#' AF or noise weighting. M2pg unmixes differently: it takes out each cell's
#' own AF and weighs the detectors by their noise, which leaves narrower
#' negatives beside most dyes. The spread also feeds back into M2pg (it sets
#' how wide each negative is for the AF choice and the pull towards zero), so
#' a spread read from M2pg's output changes that output when it is used.
#' This function unmixes every control with M2pg, measures how much each
#' dye widens every other fluorophore, puts that measurement in use, and
#' measures again, until what is read matches what was used. The settled
#' spread gives narrower negatives in cell samples, which makes small
#' unmixing errors easier to see.
#'
#' The maths. Round n unmixes each control with the spread of round n - 1
#' (round 1 with the first-pass spread). Each control file is read in the
#' event gating (`gating`), without saturated events, and at most 80,000 of
#' its events are kept (the same ones every round). For a control of dye f, the events bright for f
#' (own abundance above 2% of its 99th percentile, at most 20,000, picked by
#' a fixed random order) are cut into 20 quantile bins of that abundance x.
#' Per bin and target fluorophore g, the variance is the squared normalised
#' MAD; the line v_g = a_g + b_g x is fitted through the bins by
#' non-negative least squares, each bin weighted by the inverse of its
#' variance so dim and bright bins count alike. b_g is the spread of f into
#' g. The rounds stop when the median relative change of the fitted rows
#' falls below `settled`, or after `max.rounds`. A row that moves against
#' its previous direction in more than half of its targets
#' (`half.step = "reversing"`) goes half of the way from then on, which
#' brings a row swinging between two values to rest in the middle.
#'
#' Cell controls are unmixed with AF: the AF profile extracted from the
#' control's universal negative (extracted with `get.af.spectra()` when the
#' model has none and `extract.af` is `TRUE`), else the model's only AF
#' profile, each with the control's AF prior fitted once under the
#' first-pass spread. Bead controls are unmixed without AF, as bead samples
#' are, with the round's spread as their spread.
#'
#' @param model An `autospectral.model` with the spectra, the first-pass
#'   spread (`get.spillover.spread()`), the noise model and AF profiles with
#'   envelopes.
#' @param control.dir Character, folder of the control FCS files.
#' @param control.def.file Character, the control definition CSV.
#' @param asp The AutoSpectral parameter list.
#' @param max.rounds Integer, most rounds. Default `8`.
#' @param settled Numeric, median relative change of the rows below which
#'   the spread counts as settled. Default `0.01`.
#' @param half.step `"reversing"` (default), `"never"` or `"always"` (every
#'   row goes half of the way every round).
#' @param extract.af Logical, extract AF profiles for a cell control's
#'   universal negative when the model has none. Default `TRUE`.
#' @param prior.lambda Numeric, the positivity prior of `unmix.m2pg()`.
#'   Default `1`.
#' @param max.events Integer, bright events per control. Default `20000`;
#'   4 times as many events are kept from each file.
#' @param seed Integer, seed of each control's events. Default `0`.
#' @param use.rcpp,threads As in `unmix.m2pg()`.
#' @param gating,singlet.quantiles,remove.doublets Which events of each
#'   control are read, as in `learn.variant.terms()`. Default
#'   `"automated"`, the cleaning `get.spectra.automated()` applies.
#' @param verbose Logical. Default `TRUE`.
#'
#' @return A list of class `autospectral.settled.spread`: `spread` (source x
#'   target), `first.pass` (the matrix the rounds started from), `settled`
#'   (logical), `rounds` (data frame: `round`, `rows`, `half.stepped`,
#'   `change.q50`, `change.q95`, `seconds`), `controls` (data frame:
#'   `fluorophore`, `file`, `particle`, `af.profile`, `rule`, `events`),
#'   `extracted` (named list of AF profiles extracted on the way, to be
#'   added to the model; `set.model.settled.spread()` does this), `gating`
#'   (a description of the event gating), `inputs` and
#'   `controls.fingerprint`, with a `built.from` record. `NULL` with a
#'   warning when no control could be fitted.
#'
#' @seealso [set.model.settled.spread()], [get.spillover.spread()],
#'   [unmix.m2pg()]
#'
#' @export

settle.spillover.spread <- function(
    model,
    control.dir,
    control.def.file,
    asp,
    max.rounds   = .SETTLE.MAX.ROUNDS,
    settled      = .SETTLE.CHANGE,
    half.step    = c( "reversing", "never", "always" ),
    extract.af   = TRUE,
    prior.lambda = 1,
    max.events   = .SETTLE.MAX.EVENTS,
    seed         = .SETTLE.SEED,
    use.rcpp     = FALSE,
    threads      = NULL,
    gating       = "automated",
    singlet.quantiles = .GATING.SINGLET.QUANTILES,
    remove.doublets   = TRUE,
    verbose      = TRUE
) {

  .check.model.class( model )
  half.step <- match.arg( half.step )
  gating <- .event.gating( gating, singlet.quantiles, remove.doublets )
  if ( is.null( model$noise.model ) )
    stop( "The model holds no noise model. Run estimate.noise.model() first.", call. = FALSE )
  if ( is.null( model$spread ) )
    stop( "The model holds no first-pass spread. Run get.spillover.spread() first.", call. = FALSE )

  model[ "settled.spread" ] <- list( NULL )
  fluors <- rownames( model$spectra )
  first <- .align.spread( model$spread$spillover.spread, fluors )

  ctl <- .settle.controls( model, control.dir, control.def.file, asp, extract.af, verbose )
  model <- ctl$model
  usable <- ctl$controls[ ctl$controls$particle == "beads" | !is.na( ctl$controls$af.profile ), , drop = FALSE ]
  if ( !nrow( usable ) ) {
    warning( "No control can be unmixed for the settled spread.", call. = FALSE )
    return( NULL )
  }

  counts <- integer( nrow( usable ) )
  read <- function( i ) {
    ev <- .settle.read( usable[ i, ], control.dir, model, asp, max.events, seed, gating )
    counts[ i ] <<- nrow( ev$raw )
    ev
  }
  priors <- .settle.priors( usable, model, control.dir, asp )

  unmix <- function( i, ev, spread ) {
    m <- model
    m$spread$spillover.spread <- spread
    rec <- usable[ i, ]
    if ( rec$particle == "beads" )
      return( unmix.m2pg( ev$raw, m, asp, particle = "beads", use.af = FALSE, prior.lambda = prior.lambda,
                          use.rcpp = use.rcpp, threads = threads )[ , fluors, drop = FALSE ] )
    unmix.m2pg( ev$raw, m, asp, af.profile = rec$af.profile, af.prior = priors[[ i ]], log.ssc = ev$log.ssc,
                particle = "cells", use.af = TRUE, prior.lambda = prior.lambda, use.rcpp = use.rcpp,
                threads = threads )[ , fluors, drop = FALSE ]
  }

  res <- .settle.rounds( usable$fluor.idx, read, unmix, first, max.rounds, settled, half.step, max.events,
                         verbose )
  if ( is.null( res ) ) {
    warning( "No control gave enough bright events for the settled spread.", call. = FALSE )
    return( NULL )
  }
  dimnames( res$spread ) <- list( fluors, fluors )
  dimnames( first ) <- list( fluors, fluors )

  controls <- ctl$controls[ , c( "fluorophore", "file", "particle", "af.profile", "rule" ) ]
  controls$events <- 0L
  controls$events[ match( usable$fluorophore, controls$fluorophore ) ] <- counts

  gating.desc <- .gating.description( gating )
  out <- list( spread = res$spread, first.pass = first, settled = res$settled, rounds = res$rounds,
               controls = controls, extracted = ctl$extracted, gating = gating.desc,
               inputs = .settled.inputs( model, controls$af.profile ),
               controls.fingerprint = .settle.control.fingerprint( control.def.file ) )
  class( out ) <- "autospectral.settled.spread"
  attr( out, "built.from" ) <- .built.from(
    model$spectra, control.def.file, step = "set.model.settled.spread()",
    settings = list( max.rounds = max.rounds, settled = settled, half.step = half.step,
                     prior.lambda = prior.lambda, max.events = max.events, seed = seed,
                     gating = gating.desc ) )
  if ( verbose )
    message( "\033[32m", sprintf( "Settled spread: %d control(s), %d round(s), %s (median change %.4f).",
                      nrow( usable ), nrow( res$rounds ), if ( res$settled ) "settled" else "not settled",
                      res$rounds$change.q50[ nrow( res$rounds ) ] ), "\033[0m" )
  out
}


#' @export
print.autospectral.settled.spread <- function( x, ... ) {
  cat( sprintf( "Settled spillover spread: %d fluorophores, %d round(s), %s\n", nrow( x$spread ),
                nrow( x$rounds ), if ( x$settled ) "settled" else "not settled" ) )
  print( x$rounds, row.names = FALSE )
  invisible( x )
}


#' @title Settle the Spillover Spread and Store It in a Model
#'
#' @description
#' Runs `settle.spillover.spread()` and stores the result in the model's
#' `settled.spread` part, with any AF profiles it extracted for the
#' controls' universal negatives added to the model's AF profiles. From
#' then on, `unmix.m2pg()` uses the settled spread for samples with AF, and
#' AF priors and AF shape bends are fitted under it (`set.model.af.priors()`
#' and `set.model.af.bend()` then fit them again).
#'
#' A stored settled spread is kept while the noise model, the first-pass
#' spread, the AF profiles its cell controls were unmixed with and the
#' control file are unchanged; AF profiles added for samples do not affect
#' it. When one of them changes, the model stops using it (with a warning)
#' until this function is run again. A spread settled with another event
#' gating is settled again.
#'
#' @inheritParams settle.spillover.spread
#' @param refit Logical, settle again even when the stored spread is
#'   current. Default `FALSE`.
#' @param ... Further arguments to `settle.spillover.spread()`.
#'
#' @return The model with its `settled.spread` part set (and any extracted
#'   AF profiles added). Unchanged, with a warning, when nothing could be
#'   fitted.
#'
#' @seealso [settle.spillover.spread()]
#'
#' @export

set.model.settled.spread <- function( model, control.dir, control.def.file, asp, refit = FALSE,
                                      gating = "automated", singlet.quantiles = .GATING.SINGLET.QUANTILES,
                                      remove.doublets = TRUE, verbose = TRUE, ... ) {

  .check.model.class( model )
  stored <- model$settled.spread
  wanted <- .gating.description( .event.gating( gating, singlet.quantiles, remove.doublets ) )
  if ( !refit && !is.null( stored ) &&
       identical( stored$inputs, .settled.inputs( model, stored$controls$af.profile ) ) &&
       identical( stored$controls.fingerprint, .settle.control.fingerprint( control.def.file ) ) &&
       identical( stored$gating, wanted ) ) {
    if ( verbose ) message( "\033[32m", "The stored settled spread is current.", "\033[0m" )
    return( model )
  }
  res <- settle.spillover.spread( model, control.dir, control.def.file, asp, gating = gating,
                                  singlet.quantiles = singlet.quantiles, remove.doublets = remove.doublets,
                                  verbose = verbose, ... )
  if ( is.null( res ) ) return( model )
  for ( nm in names( res$extracted ) )
    model <- set.model.part( model, "af.profiles", res$extracted[[ nm ]], name = nm )
  res$extracted <- list()
  set.model.part( model, "settled.spread", res )
}


# ---------------------------------------------------------------------------
# Use
# ---------------------------------------------------------------------------

# The model's settled spread when it is current, else NULL (with a warning
# when one is stored but stale).
.model.settled.spread <- function( model ) {
  s <- model$settled.spread
  if ( is.null( s ) ) return( NULL )
  if ( !identical( s$inputs, .settled.inputs( model, s$controls$af.profile ) ) ) {
    warning( "The settled spread was fitted with another noise model, first-pass spread or AF profiles; ",
             "the first-pass spread is used. Run set.model.settled.spread() again.", call. = FALSE )
    return( NULL )
  }
  s$spread
}

# What a settled spread depends on in the model: the noise model, the
# first-pass spread and the AF profiles the cell controls were unmixed with
# (a profile no longer in the model fingerprints as NA).
.settled.inputs <- function( model, profiles ) {
  profiles <- sort( unique( stats::na.omit( as.character( profiles ) ) ) )
  .object.fingerprint( list(
    noise    = .noise.model.fingerprint( model ),
    spread   = if ( is.null( model$spread ) ) NULL else .object.fingerprint( model$spread$spillover.spread ),
    profiles = if ( length( profiles ) )
      vapply( profiles, function( p ) {
        a <- model$af.profiles[[ p ]]
        if ( is.null( a ) ) NA_character_ else .af.profile.fingerprint( a )
      }, character( 1 ) ) else NULL ) )
}

# What a settled spread depends on in the controls: the control file.
.settle.control.fingerprint <- function( control.def.file ) .file.fingerprint( control.def.file )

# A spread matrix on the given fluorophores (source x target): finite,
# non-negative, zero on the diagonal; fluorophores without a row get zeros.
.align.spread <- function( spread, fluors ) {
  out <- matrix( 0, length( fluors ), length( fluors ), dimnames = list( fluors, fluors ) )
  if ( is.null( spread ) ) return( out )
  src <- intersect( rownames( spread ), fluors )
  tgt <- intersect( colnames( spread ), fluors )
  out[ src, tgt ] <- spread[ src, tgt, drop = FALSE ]
  out[ !is.finite( out ) | out < 0 ] <- 0
  diag( out ) <- 0
  out
}


# ---------------------------------------------------------------------------
# Controls, events and priors
# ---------------------------------------------------------------------------

# One control per fluorophore of the model from the control file: its file,
# particle class and universal negative (file name, NA without one).
.control.file.controls <- function( model, control.dir, control.def.file, asp, verbose, caller ) {
  fluors <- rownames( model$spectra )
  unstained <- model$noise.model$unstained
  if ( !is.null( unstained ) && ( is.na( unstained ) || !file.exists( unstained ) ) ) unstained <- NULL
  table <- .spread.control.table( control.dir, control.def.file, asp, model$spectra, fluors, unstained, verbose,
                                  caller = caller, require.unstained = FALSE )
  f.ctl <- intersect( fluors, table$table.fluors )
  if ( !length( f.ctl ) ) stop( "No control in the control file matches the model's fluorophores.", call. = FALSE )
  neg <- as.character( table$universal.negative[ f.ctl ] )
  data.frame(
    fluorophore = f.ctl, fluor.idx = match( f.ctl, fluors ), file = as.character( table$flow.file.name[ f.ctl ] ),
    particle = ifelse( grepl( "bead", table$control.type[ f.ctl ], ignore.case = TRUE ), "beads", "cells" ),
    negative = ifelse( !is.na( neg ) & grepl( "\\.fcs$", neg, ignore.case = TRUE ), neg, NA_character_ ),
    stringsAsFactors = FALSE )
}

# The controls of the settled spread, with each cell control's AF profile.
# Extracts the AF profiles of cell controls' universal negatives that have
# none (extract.af), adding them to the returned model.
.settle.controls <- function( model, control.dir, control.def.file, asp, extract.af, verbose ) {
  controls <- .control.file.controls( model, control.dir, control.def.file, asp, verbose,
                                      caller = "settle.spillover.spread()" )
  controls$af.profile <- NA_character_
  controls$rule <- NA_character_

  cells <- controls$particle == "cells"
  extracted <- list()
  wanted <- unique( controls$negative[ cells & !is.na( controls$negative ) ] )
  for ( neg in wanted ) {
    if ( !is.na( .profile.of.negative( model, neg ) ) || !extract.af ) next
    path <- file.path( control.dir, neg )
    if ( !file.exists( path ) ) {
      warning( "Universal negative ", neg, " not found in control.dir; its controls are not given its AF.",
               call. = FALSE )
      next
    }
    if ( verbose ) message( "\033[32m", "Extracting AF profiles from ", neg, " for the controls it is the negative of.", "\033[0m" )
    af <- tryCatch( get.af.spectra( path, asp, model$spectra, verbose = verbose ),
                    error = function( e ) {
                      warning( "AF extraction from ", neg, " failed: ", conditionMessage( e ), call. = FALSE )
                      NULL } )
    if ( is.null( af ) ) next
    name <- sub( "\\.fcs$", "", neg, ignore.case = TRUE )
    model <- set.model.part( model, "af.profiles", af, name = name )
    extracted[[ name ]] <- model$af.profiles[[ name ]]
  }

  with.envelope <- names( model$af.profiles )[ vapply( model$af.profiles, function( a )
    !is.null( attr( a, "af.envelope" ) ), logical( 1 ) ) ]
  for ( i in which( cells ) ) {
    p <- if ( is.na( controls$negative[ i ] ) ) NA_character_ else .profile.of.negative( model, controls$negative[ i ] )
    if ( !is.na( p ) ) {
      controls$af.profile[ i ] <- p
      controls$rule[ i ] <- "negative"
    } else if ( length( model$af.profiles ) == 1L && length( with.envelope ) == 1L ) {
      controls$af.profile[ i ] <- with.envelope
      controls$rule[ i ] <- "single"
    } else {
      warning( controls$fluorophore[ i ], ": no AF profile from its universal negative and several in the ",
               "model; it keeps its first-pass row.", call. = FALSE )
    }
  }
  list( model = model, controls = controls, extracted = extracted )
}

# The model's AF profile (with an envelope) extracted from an unstained file,
# matched by file name; NA when there is none.
.profile.of.negative <- function( model, negative ) {
  for ( nm in names( model$af.profiles ) ) {
    env <- attr( model$af.profiles[[ nm ]], "af.envelope" )
    if ( !is.null( env ) && identical( tolower( basename( as.character( env$unstained.file ) ) ),
                                       tolower( basename( negative ) ) ) ) return( nm )
  }
  NA_character_
}

# One control's events for a round: the unsaturated events of its file in
# the gating, at most 4 x max.events in a seeded random subsample, with a
# seeded random order (priority) that picks the bright events, and log SSC
# for the AF prior. The same events and order every round.
.settle.read <- function( rec, control.dir, model, asp, max.events, seed, gating = NULL ) {
  path <- file.path( control.dir, rec$file )
  header <- readFCS( path, return.keywords = FALSE, start.row = 1, end.row = 1 )
  ssc <- .ssc.channel( asp, colnames( header ) )
  dat <- .read.gated.events( path, c( model$detectors, stats::na.omit( ssc ) ), gating, asp )
  raw <- .model.raw( dat, model )
  ceiling <- if ( is.null( asp$expr.data.max ) ) Inf else as.numeric( asp$expr.data.max )
  keep <- which( rowSums( raw >= ceiling ) == 0 )
  set.seed( seed + rec$fluor.idx )
  if ( length( keep ) > 4L * max.events ) keep <- sort( keep[ sample.int( length( keep ), 4L * max.events ) ] )
  list( raw = raw[ keep, , drop = FALSE ],
        log.ssc = if ( is.na( ssc ) ) NULL else log( pmax( dat[ keep, ssc ], 1 ) ),
        priority = stats::runif( length( keep ) ) )
}

# Each cell control's AF prior, fitted once under the first-pass spread.
.settle.priors <- function( controls, model, control.dir, asp ) {
  lapply( seq_len( nrow( controls ) ), function( i ) {
    if ( controls$particle[ i ] != "cells" ) return( NULL )
    tryCatch( .model.af.prior( model, file.path( control.dir, controls$file[ i ] ), controls$af.profile[ i ],
                               asp, verbose = FALSE ),
              error = function( e ) NULL )
  } )
}


# ---------------------------------------------------------------------------
# Rounds
# ---------------------------------------------------------------------------

#' @title The Rounds of the Settled Spread
#'
#' @description
#' `read( i )` returns control i's events (`raw`, `priority`, and for cells
#' `log.ssc`); `unmix( i, events, spread )` unmixes them with `spread` and
#' returns events x fluorophores (NULL to leave the control out). Each round
#' refits the rows of the controls (`.refit.spread()`), half-steps rows that
#' reverse, and stops at a median relative change below `settled`, or at a
#' round that changes nothing.
#'
#' @return A list (`spread`, `settled`, `rounds`), or NULL when no control
#'   could be fitted.
#'
#' @noRd
.settle.rounds <- function( fluor.idx, read, unmix, first, max.rounds, settled, half.step, max.events,
                            verbose = FALSE ) {
  latest <- first
  rounds <- list()
  done <- FALSE
  direction <- NULL
  slowed <- integer( 0 )
  for ( n in seq_len( max.rounds ) ) {
    started <- proc.time()[[ "elapsed" ]]
    if ( verbose ) message( "\033[32m", "Settled spread, round ", n, "\033[0m" )
    fitted <- .refit.spread( fluor.idx, read, function( i, ev ) unmix( i, ev, latest ), latest, max.events )
    if ( is.null( fitted ) ) return( NULL )
    rows <- which( rowSums( fitted != first ) > 0 | rowSums( latest != first ) > 0 )
    both <- fitted > 0 & latest > 0
    moved <- matrix( NA_real_, nrow( fitted ), ncol( fitted ) )
    moved[ both ] <- log( fitted[ both ] / latest[ both ] )
    if ( half.step == "always" ) {
      slowed <- union( slowed, rows )
    } else if ( half.step == "reversing" && !is.null( direction ) ) {
      for ( i in rows ) {
        seen <- is.finite( moved[ i, ] ) & is.finite( direction[ i, ] ) & abs( moved[ i, ] ) > .SETTLE.MIN.MOVE
        if ( sum( seen ) >= .SETTLE.MIN.TARGETS &&
             mean( sign( moved[ i, seen ] ) != sign( direction[ i, seen ] ) ) > 0.5 )
          slowed <- union( slowed, i )
      }
    }
    if ( length( slowed ) ) {
      half <- sort( slowed )
      fitted[ half, ] <- 0.5 * ( fitted[ half, , drop = FALSE ] + latest[ half, , drop = FALSE ] )
    }
    direction <- moved
    unchanged <- identical( fitted, latest )
    held <- latest[ rows, , drop = FALSE ] > 0
    step <- ( abs( fitted[ rows, , drop = FALSE ] - latest[ rows, , drop = FALSE ] ) )[ held ] /
      latest[ rows, , drop = FALSE ][ held ]
    entry <- data.frame(
      round = n, rows = length( rows ), half.stepped = length( slowed ),
      change.q50 = if ( length( step ) ) stats::median( step ) else 0,
      change.q95 = if ( length( step ) ) stats::quantile( step, 0.95, names = FALSE ) else 0,
      seconds = round( proc.time()[[ "elapsed" ]] - started, 1 ) )
    rounds[[ n ]] <- entry
    latest <- fitted
    if ( verbose )
      message( "\033[32m", sprintf( "  %d row(s), %d half-stepped, median change %.4f", entry$rows, entry$half.stepped,
                        entry$change.q50 ), "\033[0m" )
    # settled when the median relative change is below `settled`, or when
    # nothing changed (no row refitted, or rows refitted to the same values,
    # including rows of zeros, where no relative change can be taken)
    if ( unchanged || ( length( step ) && entry$change.q50 < settled ) ) {
      done <- TRUE
      break
    }
  }
  list( spread = latest, settled = done, rounds = do.call( rbind, rounds ) )
}

#' @title One Round of the Settled Spread
#'
#' @description
#' Each control's row read on its events (`read( i )`) as `unmix( i, events )`
#' unmixes them: the events bright for its own dye (above 2% of the dye's
#' 99th percentile; at most `max.events`, the first in the control's fixed
#' random order), and the per-unit term of `.variance.growth()` through them.
#' Rows of controls with fewer than 1,000 events or such bright events, or
#' that `unmix` leaves out, keep `base`.
#'
#' @return The matrix (finite, non-negative, zero diagonal), or NULL when no
#'   control could be fitted.
#'
#' @noRd
.refit.spread <- function( fluor.idx, read, unmix, base, max.events, min.events = .SETTLE.MIN.EVENTS ) {
  spread <- base
  fitted <- 0L
  for ( i in seq_along( fluor.idx ) ) {
    ev <- read( i )
    if ( nrow( ev$raw ) < min.events ) next
    unmixed <- unmix( i, ev )
    if ( is.null( unmixed ) ) next
    f <- fluor.idx[ i ]
    own <- unmixed[ , f ]
    bright <- which( own > .SETTLE.BRIGHT.SHARE * stats::quantile( own, 0.99, names = FALSE ) )
    if ( length( bright ) > max.events )
      bright <- sort( bright[ order( ev$priority[ bright ] )[ seq_len( max.events ) ] ] )
    if ( length( bright ) < min.events ) next
    row <- .variance.growth( own[ bright ], unmixed[ bright, , drop = FALSE ], square = FALSE )$per.unit
    row[ f ] <- 0
    spread[ f, ] <- row
    fitted <- fitted + 1L
  }
  if ( !fitted ) return( NULL )
  spread[ !is.finite( spread ) | spread < 0 ] <- 0
  diag( spread ) <- 0
  spread
}

#' @title How Each Fluorophore's Variance Grows With a Dye's Brightness
#'
#' @description
#' In plain terms: in a single-stained control, the other fluorophores'
#' negatives get wider as the dye gets brighter. Photon noise makes the
#' variance grow in proportion to the brightness; cell-to-cell differences
#' in the dye's spectrum make it grow with the brightness squared.
#'
#' The maths: the events are cut into `n.bins` quantile bins of the dye's
#' brightness x; per bin and column, the variance is the squared normalised
#' MAD (1.4826 MAD)^2. Per column, v = c0 + c1 x (+ c2 x^2) is fitted
#' through the bins' mean brightness by non-negative least squares, each
#' bin weighted by 1 / max(v_bin, 0.05 median(v)), so dim and bright bins
#' count alike. Empty bins (ties at a bin edge) are left out.
#'
#' @param x Numeric, the dye's brightness per event.
#' @param values Numeric matrix, events x columns.
#' @param n.bins Integer, quantile bins. Default `20`.
#' @param square Logical, fit the squared term too. Default `TRUE`.
#'
#' @return A list: `per.unit` and `per.square` (per column; zero without
#'   `square`).
#'
#' @noRd
.variance.growth <- function( x, values, n.bins = .SETTLE.N.BINS, square = TRUE ) {
  values <- as.matrix( values )
  edges <- stats::quantile( x, seq( 0, 1, length.out = n.bins + 1L ), names = FALSE )
  bin <- pmin( pmax( findInterval( x, edges ), 1L ), n.bins )
  used <- sort( unique( bin ) )
  centre <- vapply( used, function( b ) mean( x[ bin == b ] ), numeric( 1 ) )
  spread <- t( vapply( used, function( b ) {
    v <- values[ bin == b, , drop = FALSE ]
    med <- apply( v, 2, stats::median )
    ( 1.4826 * apply( abs( v - rep( med, each = nrow( v ) ) ), 2, stats::median ) )^2
  }, numeric( ncol( values ) ) ) )
  if ( ncol( values ) == 1L ) spread <- matrix( spread, ncol = 1L )
  top <- max( max( centre ), 1 )
  z <- centre / top
  terms <- if ( square ) cbind( 1, z, z^2 ) else cbind( 1, z )
  per.unit <- per.square <- numeric( ncol( values ) )
  for ( g in seq_len( ncol( values ) ) ) {
    w <- 1 / pmax( spread[ , g ], 0.05 * stats::median( spread[ , g ] ) + 1e-300 )
    a <- terms * w
    coef <- .nnls.normal( crossprod( a ), as.vector( crossprod( a, spread[ , g ] * w ) ) )
    per.unit[ g ] <- coef[ 2 ] / top
    if ( square ) per.square[ g ] <- coef[ 3 ] / top^2
  }
  list( per.unit = per.unit, per.square = per.square )
}
