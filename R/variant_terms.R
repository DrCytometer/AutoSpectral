# variant_terms.R
#
# Spectral variant terms for the noise-model unmixing (M2pg), ported from
# Honeychrome's variant_terms.py.
#
# Simplifications of this version:
#   * Each control, universal negative and unstained sample is read in the
#     gating the spectra were isolated with (`gating`: the cleaning of
#     get.spectra.automated() or a define.flow.control() flow.control);
#     Honeychrome reads the events inside its base gate (Singlets, else
#     Cells), and the negatives inside "Neg Unstained".
#   * Events are read and ordered with R's random number generator, so the
#     halves and subsamples are not the ones Honeychrome draws.
#   * The AF row of the cell design is the first (mean) row of the AF profile
#     extracted from the noise model's unstained sample, matched by file
#     name; that profile is extracted with get.af.spectra() when the model
#     holds none (extract.af). Without it, the model's only AF profile, else
#     none.
#   * Terms are learnt against the base spectra and used unchanged with
#     corrected spectra.
#   * A bead-learnt term is applied with thresholds and negatives from the
#     noise model's unstained cell sample when there is one; its rho_q99 is
#     read at the beads' brightness.
#   * The positive beads are those above the negatives' 99.5th percentile;
#     positive and negative beads within a control are not split apart.
#   * The two halves use the negatives of the whole control for the ramp
#     that decides whether a direction matters.
#   * Viability dyes are not treated apart from the others.
#   * The terms act only where each event's AF is fixed (with an AF prior)
#     or without AF.

.TERMS.MAX.EVENTS        <- 40000L
.TERMS.SATURATED.FRAC    <- 0.999
.TERMS.POSITIVE.QUANTILE <- 0.995
.TERMS.MIN.OWN.NEGATIVES <- 2000L
.TERMS.MIN.POSITIVES     <- 400L
.TERMS.GROWTH.BINS       <- 6L
.TERMS.MIN.HALF.BEADS    <- 200L
.TERMS.MIN.SHARED        <- 3L
.TERMS.TRIM.QUANTILE     <- 0.999
.TERMS.MAX.RANK          <- 3L
.TERMS.RHO.FROM          <- 0.1
.TERMS.RHO.FULL          <- 1.0
.TERMS.REPLICATED.SHARE  <- 0.5
.TERMS.REPLICATED.SCATTERS <- 5.0
.TERMS.RHO.MIN           <- 5.0
.TERMS.DYE.QUANTILE      <- 0.99
.TERMS.EPS               <- 1e-300


#' @title Learn the Spectral Variant Terms of the Noise Model
#'
#' @description
#' Learns, for each fluorophore, how its spectrum varies from cell to cell
#' beyond detector noise, from its single-stained control, so that
#' `unmix.m2pg( use.variants = TRUE )` can allow for it.
#'
#' In plain terms: in cells that are bright for a dye, small cell-to-cell
#' differences in that dye's spectrum are reported as signal in other
#' fluorophores, so the negatives of those fluorophores get wider beside
#' the dye. Each dye's term describes how its spectrum varies. M2pg is then
#' told that, in an event bright for the dye, the dye's spectrum may differ
#' along the term's shapes by an amount that grows with the event's
#' brightness, and gives less weight to whatever part of the event's
#' detector pattern such a difference could explain. No spectrum is changed
#' and no variant is chosen per cell; only the weighting changes, and only
#' in events bright for a dye that has a term.
#'
#' The maths. A dye's abundance a is read by least squares against the
#' spectra (with the unstained sample's mean AF row for cells); its
#' positives are the events above the 99.5th percentile of the negatives.
#' \itemize{
#'   \item Cell control: over 6 quantile bins of a, the covariance of the
#'     positives (the dye's reference spectrum and its linear trend with a
#'     removed, the 0.1% most extreme events trimmed, the noise model's
#'     variance taken off) is regressed on the bin's mean a^2; the slope is
#'     the covariance of the dye's spectrum per unit abundance squared. What
#'     does not grow with the dye (the cells' own AF differences, a mismatch
#'     with the negatives) is the intercept and drops out.
#'   \item Bead control: the beads have one brightness, so the covariance is
#'     the positives' excess over the negatives (noise model difference
#'     taken off) over their mean a^2. With 3 or more bead controls, the
#'     part all of them share (element-wise median) is removed first: it
#'     belongs to the beads, not to any dye.
#'   \item Replicated across halves: the events are split into two halves;
#'     directions (eigenvectors) come from the first half's covariance and
#'     are sized in the second. A direction counts when its second-half size
#'     is at least half its first-half size and more than 5 times the robust
#'     spread of all directions' second-half sizes, and when it matters at
#'     the control's own brightness. The 3 that carry most variance into the
#'     other fluorophores are the term's shapes.
#'   \item The term is kept when rho_q99 >= 5: the variance it adds to the
#'     fluorophore it reaches most, at the 99th percentile of the dye's
#'     positives, over that fluorophore's variance in the negatives.
#'   \item In use, a term is ramped in linearly in log abundance between
#'     where it adds 0.1 and 1 times the negatives' variance, and acts only
#'     above the dye's threshold: prior variance r^2 a^2 T along its shapes.
#'   \item `var.angle` (reported for every dye with a measured covariance,
#'     whether or not it keeps a term): the size of the dye's spectral
#'     variation beyond detector noise, as an angle in degrees,
#'     atan( sqrt( tr( P C P ) ) / ||s|| ), with C the mean of the two halves'
#'     covariances per unit abundance squared, s the dye's reference spectrum
#'     and P the projector orthogonal to s. P C P does not depend on the other
#'     spectra in the design, so the value is a property of the dye and its
#'     control, not of the panel. 0 when the noise model accounts for all of
#'     the variation (tr( P C P ) <= 0); NA when no covariance was measured.
#' }
#'
#' @param model An `autospectral.model` with the spectra and the noise
#'   model (and AF profiles, for the AF row of cell controls).
#' @param control.dir Character, folder of the control FCS files.
#' @param control.def.file Character, the control definition CSV: each
#'   fluorophore's control, its control type and universal negative.
#' @param asp The AutoSpectral parameter list (`asp$expr.data.max`).
#' @param max.events Integer, most events read per control, negative and
#'   unstained sample (unsaturated, a random subsample of the gated events).
#'   Default `40000`.
#' @param seed Integer, seed of the event order. Default `0`.
#' @param extract.af Logical. The AF row of cell controls is the mean AF of
#'   the noise model's unstained cell sample, read from the AF profile
#'   extracted from that sample. When the model holds no such profile,
#'   extract it with `get.af.spectra()` from `control.dir` (`TRUE`, the
#'   default); otherwise the model's only AF profile is used, and with
#'   several profiles the terms are learnt without an AF row.
#' @param gating Which events of each control, negative and unstained file
#'   are read: `"automated"` (default), the cleaning `get.spectra.automated()`
#'   applies to the controls (scatter maxima and, with `remove.doublets`, the
#'   Area/Height singlet gate); a `flow.control` from `define.flow.control()`,
#'   the events inside each control's scatter gate; or `"none"`, every event.
#'   Use the gating the spectra were isolated with.
#' @param singlet.quantiles,remove.doublets The singlet gate of
#'   `gating = "automated"`, as in `get.spectra.automated()`. Defaults
#'   `c( 0.85, 0.975 )` and `TRUE`.
#' @param af.basis Optional numeric matrix, detectors x k: directions of AF
#'   variation (for example the leading right singular vectors of the AF
#'   profile) removed from each cell control's covariance before its term is
#'   chosen, C becoming P C P with P the projector orthogonal to them. In
#'   cell controls, AF that grows with the dye (larger cells carrying more
#'   of both) is otherwise learnt as the dye's spectral variation. Default
#'   `NULL`: nothing is removed. Bead controls are not changed.
#' @param verbose Logical. Default `TRUE`.
#'
#' @return A list of class `autospectral.variant.terms`: `dyes` (data
#'   frame per fluorophore: `fluorophore`, `file`, `particle`, `events`,
#'   `shapes`, `dye.q99`, `rho.q99`, `var.angle`, `term`, `reason`), `terms` (named by
#'   fluorophore: `shapes` (L x detectors), `var`, `threshold`, `ramp`),
#'   `shared.removed`, `gating` (a description of the event gating),
#'   `af.removed` (the fingerprint of `af.basis`, `NULL` without), `inputs`,
#'   `controls.fingerprint` and `extracted`
#'   (the AF profile extracted on the way, named, to be added to the
#'   model), with a `built.from` record.
#'
#' @seealso [set.model.variant.terms()], [unmix.m2pg()]
#'
#' @export

learn.variant.terms <- function(
    model,
    control.dir,
    control.def.file,
    asp,
    max.events  = .TERMS.MAX.EVENTS,
    seed        = 0L,
    extract.af  = TRUE,
    gating      = "automated",
    singlet.quantiles = .GATING.SINGLET.QUANTILES,
    remove.doublets   = TRUE,
    af.basis    = NULL,
    verbose     = TRUE
) {

  .check.model.class( model )
  if ( is.null( model$noise.model ) )
    stop( "The model holds no noise model. Run estimate.noise.model() first.", call. = FALSE )
  gating <- .event.gating( gating, singlet.quantiles, remove.doublets )
  af.removed <- .terms.af.projector( af.basis, model$detectors )
  extracted <- list()
  if ( isTRUE( extract.af ) ) {
    got <- .terms.unstained.profile( model, control.dir, asp, verbose )
    model <- got$model
    extracted <- got$extracted
  }
  spectra <- model$spectra
  fluors <- rownames( spectra )
  n.f <- length( fluors )
  ceiling <- if ( is.null( asp$expr.data.max ) ) Inf else as.numeric( asp$expr.data.max )
  cell.noise <- .af.noise.arrays( model$noise.model, "cells", model$detectors )
  bead.noise <- .af.noise.arrays( model$noise.model, "beads", model$detectors )
  cell.var <- function( y ) .m2pg.noise.variance( y, cell.noise )
  bead.var <- function( y ) .m2pg.noise.variance( y, bead.noise )
  af.row <- .terms.af.row( model )
  cell.design <- if ( is.null( af.row ) ) spectra else rbind( spectra, AF = af.row )

  set.seed( seed )
  unstained <- model$noise.model$unstained
  if ( is.null( unstained ) ) unstained <- NA_character_
  negatives <- list()
  negative <- function( name ) {
    key <- if ( is.na( name ) ) ".unstained" else name
    if ( is.null( negatives[[ key ]] ) ) {
      path <- if ( is.na( name ) ) unstained else file.path( control.dir, name )
      if ( !is.na( path ) && !file.exists( path ) ) path <- file.path( control.dir, basename( path ) )
      y0 <- if ( is.na( path ) || !file.exists( path ) ) NULL else
        .terms.read.file( path, model, Inf, max.events, shuffle = FALSE, unsaturated = FALSE,
                          gating = gating, asp = asp )
      negatives[[ key ]] <<- if ( is.null( y0 ) ) FALSE else y0
    }
    if ( isFALSE( negatives[[ key ]] ) ) NULL else negatives[[ key ]]
  }

  controls <- .control.file.controls( model, control.dir, control.def.file, asp, verbose,
                                      caller = "learn.variant.terms()" )
  dyes <- data.frame( fluorophore = controls$fluorophore, file = controls$file, particle = controls$particle,
                      events = 0L, shapes = 0L, dye.q99 = 0, rho.q99 = 0, var.angle = NA_real_,
                      term = FALSE, reason = "",
                      stringsAsFactors = FALSE )
  terms <- list()
  beads <- list()
  for ( i in seq_len( nrow( controls ) ) ) {
    rec <- controls[ i, ]
    f <- rec$fluor.idx
    if ( verbose ) message( "\033[32m", "Variant terms: ", rec$fluorophore, " (", i, "/", nrow( controls ), ")", "\033[0m" )
    y <- .terms.read.file( file.path( control.dir, rec$file ), model, ceiling, max.events,
                           gating = gating, asp = asp )
    y0 <- negative( rec$negative )
    if ( is.null( y ) || is.null( y0 ) || nrow( y0 ) < 2L ) {
      dyes$reason[ i ] <- if ( is.null( y ) ) "no events" else "no negative"
      next
    }
    dyes$events[ i ] <- nrow( y )
    if ( rec$particle == "cells" ) {
      context <- .terms.dye.context( cell.design, f, n.f, y0, y )
      dyes$dye.q99[ i ] <- .terms.dye.q99( y, context, f )
      halves <- .terms.cell.covariances( y, context, f, cell.var )
      if ( is.null( halves ) ) {
        dyes$reason[ i ] <- "too few positives"
        next
      }
      if ( !is.null( af.removed ) ) {
        halves$first <- af.removed$p %*% halves$first %*% af.removed$p
        halves$second <- af.removed$p %*% halves$second %*% af.removed$p
      }
      fin <- .terms.finish( context, context, y, f, halves$first, halves$second, halves$a2.first )
    } else {
      context <- .terms.dye.context( spectra, f, n.f, y0, y )
      dyes$dye.q99[ i ] <- .terms.dye.q99( y, context, f )
      measured <- .terms.bead.excess( y, y0, context, f, bead.var )
      if ( is.null( measured ) ) {
        dyes$reason[ i ] <- "too few positives"
        next
      }
      beads[[ rec$fluorophore ]] <- list( row = i, f = f, y = y, context = context, measured = measured )
      next
    }
    dyes[ i, names( fin$desc ) ] <- fin$desc
    if ( !is.null( fin$term ) ) terms[[ rec$fluorophore ]] <- fin$term
  }

  shared.removed <- length( beads ) >= .TERMS.MIN.SHARED
  if ( length( beads ) ) {
    shared <- NULL
    if ( shared.removed )
      shared <- lapply( 1:2, function( h ) {
        arr <- simplify2array( lapply( beads, function( b ) b$measured[[ h ]]$c ) )
        apply( arr, c( 1, 2 ), stats::median )
      } )
    unstained <- negative( NA_character_ )
    for ( nm in names( beads ) ) {
      b <- beads[[ nm ]]
      parts <- lapply( 1:2, function( h ) {
        m <- b$measured[[ h ]]
        cc <- m$c
        if ( !is.null( shared ) ) cc <- cc - m$q %*% shared[[ h ]] %*% t( m$q )
        cc / m$a2
      } )
      applied <- b$context
      if ( !is.null( unstained ) && nrow( unstained ) >= 2L )
        applied <- .terms.dye.context( cell.design, b$f, n.f, unstained )
      fin <- .terms.finish( b$context, applied, b$y, b$f, parts[[ 1 ]], parts[[ 2 ]], b$measured[[ 1 ]]$a2 )
      dyes[ b$row, names( fin$desc ) ] <- fin$desc
      if ( !is.null( fin$term ) ) terms[[ nm ]] <- fin$term
    }
  }
  for ( nm in names( terms ) ) colnames( terms[[ nm ]]$shapes ) <- model$detectors

  gating.desc <- .gating.description( gating )
  out <- list( dyes = dyes, terms = terms, shared.removed = shared.removed, gating = gating.desc,
               af.removed = if ( is.null( af.removed ) ) NULL else af.removed$fingerprint,
               inputs = .terms.inputs( model ), controls.fingerprint = .file.fingerprint( control.def.file ),
               extracted = extracted )
  class( out ) <- "autospectral.variant.terms"
  attr( out, "built.from" ) <- .built.from( spectra, control.def.file, step = "set.model.variant.terms()",
                                            settings = list( max.events = max.events, seed = seed,
                                                             gating = gating.desc,
                                                             af.removed = out$af.removed ) )
  if ( verbose ) message( "\033[32m", length( terms ), " of ", nrow( dyes ), " fluorophore(s) have a variant term.", "\033[0m" )
  out
}


#' @export
print.autospectral.variant.terms <- function( x, ... ) {
  cat( sprintf( "Spectral variant terms: %d of %d fluorophore(s)%s\n", length( x$terms ), nrow( x$dyes ),
                if ( isTRUE( x$shared.removed ) ) " (shared bead part removed)" else "" ) )
  print( x$dyes, row.names = FALSE )
  invisible( x )
}


#' @title Learn the Spectral Variant Terms and Store Them in a Model
#'
#' @description
#' Runs `learn.variant.terms()` and stores the result in the model's
#' `variant.terms` part, for `unmix.m2pg( use.variants = TRUE )`, with the
#' AF profile it extracted for the noise model's unstained sample, if any,
#' added to the model's AF profiles. Stored
#' terms are kept while the noise model, the AF row they were learnt with
#' and the control file are unchanged; otherwise the model stops using them
#' (with a warning) until this function is run again. Terms learnt with
#' another event gating are learnt again.
#'
#' @inheritParams learn.variant.terms
#' @param refit Logical, learn again even when the stored terms are current.
#'   Default `FALSE`.
#' @param ... Further arguments to `learn.variant.terms()`.
#'
#' @return The model with its `variant.terms` part set (and any extracted
#'   AF profile added).
#'
#' @seealso [learn.variant.terms()]
#'
#' @export

set.model.variant.terms <- function( model, control.dir, control.def.file, asp, refit = FALSE,
                                     gating = "automated", singlet.quantiles = .GATING.SINGLET.QUANTILES,
                                     remove.doublets = TRUE, verbose = TRUE, ... ) {
  .check.model.class( model )
  stored <- model$variant.terms
  wanted <- .gating.description( .event.gating( gating, singlet.quantiles, remove.doublets ) )
  if ( !refit && !is.null( stored ) && identical( stored$inputs, .terms.inputs( model ) ) &&
       identical( stored$controls.fingerprint, .file.fingerprint( control.def.file ) ) &&
       identical( stored$gating, wanted ) &&
       identical( stored$af.removed, .terms.af.projector( list( ... )$af.basis, model$detectors )$fingerprint ) ) {
    if ( verbose ) message( "\033[32m", "The stored variant terms are current.", "\033[0m" )
    return( model )
  }
  res <- learn.variant.terms( model, control.dir, control.def.file, asp, gating = gating,
                              singlet.quantiles = singlet.quantiles, remove.doublets = remove.doublets,
                              verbose = verbose, ... )
  for ( nm in names( res$extracted ) )
    model <- set.model.part( model, "af.profiles", res$extracted[[ nm ]], name = nm )
  res$extracted <- list()
  set.model.part( model, "variant.terms", res )
}


# ---------------------------------------------------------------------------
# Use
# ---------------------------------------------------------------------------

# The model's variant terms when current, else NULL (with a warning when
# stored but stale).
.model.variant.terms <- function( model ) {
  vt <- model$variant.terms
  if ( is.null( vt ) || !length( vt$terms ) ) return( NULL )
  if ( !identical( vt$inputs, .terms.inputs( model ) ) ) {
    warning( "The variant terms were learnt with another noise model or AF profile; they are not used. ",
             "Run set.model.variant.terms() again.", call. = FALSE )
    return( NULL )
  }
  vt
}

# What the terms depend on in the model besides the spectra.
.terms.inputs <- function( model ) {
  .object.fingerprint( list( noise = .noise.model.fingerprint( model ), af.row = .terms.af.row( model ) ) )
}

#' @title Prior Variances of the Variant Terms per Event
#'
#' @description
#' Stacked shapes (L x detectors) and each event's prior variance along
#' them (events x L) at its first-pass abundances `x` (events x
#' fluorophores): a_f^2 r_f^2 T_f above the dye's threshold, r_f the ramp
#' in log abundance. NULL when no event is bright enough for any term.
#'
#' @noRd
.variant.event.variances <- function( vt, x, fluors ) {
  shapes <- list()
  t2 <- list()
  for ( nm in names( vt$terms ) ) {
    f <- match( nm, fluors )
    if ( is.na( f ) ) next
    t <- vt$terms[[ nm ]]
    lo <- t$ramp[ 1 ]
    hi <- t$ramp[ 2 ]
    if ( !is.finite( lo ) || !is.finite( hi ) || hi <= lo ) next
    a <- pmax( x[ , f ], 0 )
    r <- pmin( pmax( ( log( pmax( a, .TERMS.EPS ) ) - log( lo ) ) / ( log( hi ) - log( lo ) ), 0 ), 1 )
    a2 <- ifelse( x[ , f ] > t$threshold, a * a, 0 ) * r * r
    if ( !any( a2 > 0 ) ) next
    shapes[[ length( shapes ) + 1L ]] <- t$shapes
    t2[[ length( t2 ) + 1L ]] <- outer( a2, t$var )
  }
  if ( !length( shapes ) ) return( NULL )
  list( shapes = do.call( rbind, shapes ), var = do.call( cbind, t2 ) )
}


# ---------------------------------------------------------------------------
# Controls and events
# ---------------------------------------------------------------------------

# Up to max.events events of an FCS file in the gating (a random subsample
# when it holds more), without saturated events unless unsaturated is FALSE
# (negatives), in a random order unless shuffle is FALSE.
.terms.read.file <- function( path, model, ceiling, max.events, shuffle = TRUE, unsaturated = TRUE,
                              gating = NULL, asp = NULL ) {
  if ( !file.exists( path ) ) return( NULL )
  y <- .model.raw( .read.gated.events( path, model$detectors, gating, asp ), model )
  if ( unsaturated ) {
    top <- max( if ( is.finite( ceiling ) ) ceiling else 0, max( y ) )
    y <- y[ rowSums( y >= .TERMS.SATURATED.FRAC * top ) == 0, , drop = FALSE ]
  }
  if ( nrow( y ) > max.events ) y <- y[ sort( sample.int( nrow( y ), max.events ) ), , drop = FALSE ]
  if ( !nrow( y ) ) return( NULL )
  if ( shuffle ) y[ sample.int( nrow( y ) ), , drop = FALSE ] else y
}

# The projector P = I - Q Q' orthogonal to the columns of an AF basis
# (detectors x k, orthonormalised here; rows named by detector are matched
# to the model's detectors) and the basis' fingerprint. NULL without a basis.
.terms.af.projector <- function( af.basis, detectors ) {
  if ( is.null( af.basis ) ) return( NULL )
  b <- as.matrix( af.basis )
  if ( !is.null( rownames( b ) ) ) {
    if ( !all( detectors %in% rownames( b ) ) )
      stop( "`af.basis` rows must name every detector of the model.", call. = FALSE )
    b <- b[ detectors, , drop = FALSE ]
  }
  if ( nrow( b ) != length( detectors ) )
    stop( "`af.basis` must have one row per detector of the model.", call. = FALSE )
  q <- qr.Q( qr( b ) )
  list( p = diag( length( detectors ) ) - tcrossprod( q ), fingerprint = .object.fingerprint( round( q, 8 ) ) )
}

# The noise model's unstained cell sample's AF profile, extracted with
# get.af.spectra() and added to the model when the model holds none: as in
# Honeychrome, the terms' AF row is the AF of that sample. Returns the model
# and the extracted profile (named list, empty when nothing was extracted).
.terms.unstained.profile <- function( model, control.dir, asp, verbose ) {
  none <- list( model = model, extracted = list() )
  unstained <- model$noise.model$unstained
  if ( is.null( unstained ) || is.na( unstained ) ) return( none )
  if ( !is.na( .profile.of.negative( model, unstained ) ) ) return( none )
  path <- unstained
  if ( !file.exists( path ) ) path <- file.path( control.dir, basename( unstained ) )
  if ( !file.exists( path ) ) {
    warning( "The noise model's unstained sample ", basename( unstained ), " is not in control.dir, so its AF ",
             "profile cannot be extracted for the variant terms.", call. = FALSE )
    return( none )
  }
  if ( verbose ) message( "\033[32m", "Extracting AF profiles from ", basename( unstained ),
                          ", the noise model's unstained sample, for the AF row of the variant terms.", "\033[0m" )
  af <- tryCatch( get.af.spectra( path, asp, model$spectra, verbose = verbose ),
                  error = function( e ) {
                    warning( "AF extraction from ", basename( unstained ), " failed: ", conditionMessage( e ),
                             call. = FALSE )
                    NULL } )
  if ( is.null( af ) ) return( none )
  name <- sub( "\\.fcs$", "", basename( unstained ), ignore.case = TRUE )
  model <- set.model.part( model, "af.profiles", af, name = name )
  list( model = model, extracted = stats::setNames( list( model$af.profiles[[ name ]] ), name ) )
}

# The mean AF row of the noise model's unstained sample's AF profile, else
# of the model's only profile; NULL without either.
.terms.af.row <- function( model ) {
  profiles <- model$af.profiles
  if ( !length( profiles ) ) return( NULL )
  unstained <- model$noise.model$unstained
  p <- if ( is.null( unstained ) || is.na( unstained ) ) NA_character_ else .profile.of.negative( model, unstained )
  if ( is.na( p ) ) {
    if ( length( profiles ) != 1L ) return( NULL )
    p <- names( profiles )[ 1 ]
  }
  af <- as.matrix( profiles[[ p ]] )[ 1, model$detectors ]
  as.numeric( af )
}


# ---------------------------------------------------------------------------
# Measuring a dye's covariance
# ---------------------------------------------------------------------------

.terms.robust.sd <- function( x ) {
  med <- apply( x, 2, stats::median )
  1.4826 * apply( abs( x - rep( med, each = nrow( x ) ) ), 2, stats::median )
}

# diag(P Sigma P'): the variance each row of p receives from sigma.
.terms.leak <- function( p, sigma ) rowSums( ( p %*% sigma ) * p )

# Covariance of the rows of x without the 0.1% furthest from the median in
# noise units sd.
.terms.trimmed.cov <- function( x, sd ) {
  med <- apply( x, 2, stats::median )
  z <- sqrt( rowSums( ( ( x - rep( med, each = nrow( x ) ) ) / rep( sd, each = nrow( x ) ) )^2 ) )
  stats::cov( x[ z <= stats::quantile( z, .TERMS.TRIM.QUANTILE, names = FALSE ), , drop = FALSE ] )
}

# Events with the dye's reference spectrum removed (q) and their linear
# trend with the abundance a.
.terms.detrended <- function( y, a, q ) {
  r <- y %*% t( q )
  trend <- cbind( 1, a )
  r - trend %*% qr.coef( qr( trend ), r )
}

# The covariance of the dye's spectrum per unit abundance squared from how
# the positives' covariance grows with brightness.
.terms.growth.covariance <- function( y, a, q, variance ) {
  r <- .terms.detrended( y, a, q )
  rank0 <- rank( a, ties.method = "first" ) - 1
  bin <- pmin( ( rank0 * .TERMS.GROWTH.BINS ) %/% length( a ), .TERMS.GROWTH.BINS - 1L )
  covs <- vector( "list", .TERMS.GROWTH.BINS )
  a2 <- numeric( .TERMS.GROWTH.BINS )
  for ( b in seq_len( .TERMS.GROWTH.BINS ) ) {
    sel <- bin == b - 1L
    v <- colMeans( variance( y[ sel, , drop = FALSE ] ) )
    covs[[ b ]] <- .terms.trimmed.cov( r[ sel, , drop = FALSE ], sqrt( v ) ) - ( q * rep( v, each = nrow( q ) ) ) %*% t( q )
    a2[ b ] <- mean( a[ sel ]^2 )
  }
  da <- a2 - mean( a2 )
  mean.cov <- Reduce( `+`, covs ) / length( covs )
  cc <- Reduce( `+`, Map( function( d, m ) d * ( m - mean.cov ), da, covs ) ) / sum( da * da )
  0.5 * ( cc + t( cc ) )
}

# The covariance of the dye's spectrum from one-brightness positives y in
# signal units: their covariance less the negatives' and less the noise
# model's difference between them.
.terms.excess.covariance <- function( y, a, y0, q, variance ) {
  r <- .terms.detrended( y, a, q )
  v.y <- colMeans( variance( y ) )
  v.0 <- colMeans( variance( y0 ) )
  cc <- .terms.trimmed.cov( r, sqrt( v.y ) ) - .terms.trimmed.cov( y0 %*% t( q ), sqrt( v.0 ) ) -
    ( q * rep( v.y - v.0, each = nrow( q ) ) ) %*% t( q )
  0.5 * ( cc + t( cc ) )
}

# The unmixing matrix of the design, the dye's threshold (99.5th percentile
# of the negatives) and the negatives' variance per row of the design, from
# the control's own events below the threshold when y has 2,000 of them.
.terms.dye.context <- function( design, f, n.f, y0, y = NULL ) {
  design <- as.matrix( design )
  p <- solve.default( tcrossprod( design ), design )
  threshold <- stats::quantile( as.vector( y0 %*% p[ f, ] ), .TERMS.POSITIVE.QUANTILE, names = FALSE )
  if ( !is.null( y ) ) {
    own <- y[ as.vector( y %*% p[ f, ] ) <= threshold, , drop = FALSE ]
    if ( nrow( own ) >= .TERMS.MIN.OWN.NEGATIVES ) y0 <- own
  }
  list( p = p, threshold = threshold, neg.var = .terms.robust.sd( y0 %*% t( p ) )^2,
        others = setdiff( seq_len( n.f ), f ), design = design )
}

# (from, full): the abundances at which a term adds 0.1 and 1 times the
# negatives' variance to the fluorophore it reaches most.
.terms.ramp.bounds <- function( context, shapes, var ) {
  if ( !length( var ) ) return( c( Inf, Inf ) )
  others <- context$others
  sigma <- t( shapes ) %*% ( shapes * var )
  reached <- .terms.leak( context$p[ others, , drop = FALSE ], sigma )
  ok <- reached > 0
  if ( !any( ok ) ) return( c( Inf, Inf ) )
  base <- sqrt( min( context$neg.var[ others ][ ok ] / reached[ ok ] ) )
  c( sqrt( .TERMS.RHO.FROM ) * base, sqrt( .TERMS.RHO.FULL ) * base )
}

# Directions from the first half's covariance, sized in the second; those
# that replicate, matter at the control's brightness and carry most
# variance into the other fluorophores (at most 3).
.terms.replicated <- function( c.first, c.second, a2.first, context ) {
  e <- eigen( c.first, symmetric = TRUE )
  ord <- order( e$values )
  ev <- e$values[ ord ]
  vec <- e$vectors[ , ord, drop = FALSE ]
  held <- colSums( vec * ( c.second %*% vec ) )
  spread <- 1.4826 * stats::median( abs( held - stats::median( held ) ) )
  counts <- ev > 0 & held >= .TERMS.REPLICATED.SHARE * ev & held > .TERMS.REPLICATED.SCATTERS * spread
  for ( i in which( counts ) ) {
    start <- .terms.ramp.bounds( context, t( vec[ , i, drop = FALSE ] ), held[ i ] )[ 1 ]
    counts[ i ] <- start * start <= a2.first
  }
  carried <- held * colSums( ( context$p[ context$others, , drop = FALSE ] %*% vec )^2 )
  keep <- order( carried, decreasing = TRUE )
  keep <- keep[ counts[ keep ] ][ seq_len( min( .TERMS.MAX.RANK, sum( counts ) ) ) ]
  list( shapes = t( vec[ , keep, drop = FALSE ] ), var = held[ keep ] )
}

.terms.halves <- function( y ) list( y[ seq.int( 1L, nrow( y ), by = 2L ), , drop = FALSE ],
                                     y[ seq.int( 2L, nrow( y ), by = 2L ), , drop = FALSE ] )

# The projector removing the dye's reference spectrum from events.
.terms.q <- function( context, f ) diag( ncol( context$p ) ) - outer( context$design[ f, ], context$p[ f, ] )

.terms.cell.covariances <- function( y, context, f, variance ) {
  q <- .terms.q( context, f )
  out <- list()
  for ( half in .terms.halves( y ) ) {
    a <- as.vector( half %*% context$p[ f, ] )
    pos <- a > context$threshold
    if ( sum( pos ) < .TERMS.GROWTH.BINS * .TERMS.MIN.POSITIVES ) return( NULL )
    out[[ length( out ) + 1L ]] <- list( c = .terms.growth.covariance( half[ pos, , drop = FALSE ], a[ pos ], q, variance ),
                                         a2 = mean( a[ pos ]^2 ) )
  }
  list( first = out[[ 1 ]]$c, second = out[[ 2 ]]$c, a2.first = out[[ 1 ]]$a2 )
}

.terms.bead.excess <- function( y, y0, context, f, variance ) {
  q <- .terms.q( context, f )
  out <- list()
  for ( half in .terms.halves( y ) ) {
    a <- as.vector( half %*% context$p[ f, ] )
    pos <- a > context$threshold
    if ( sum( pos ) < .TERMS.MIN.HALF.BEADS ) return( NULL )
    out[[ length( out ) + 1L ]] <- list( c = .terms.excess.covariance( half[ pos, , drop = FALSE ], a[ pos ], y0, q, variance ),
                                         a2 = mean( a[ pos ]^2 ), q = q )
  }
  out
}

.terms.dye.q99 <- function( y, context, f ) {
  a <- as.vector( y %*% context$p[ f, ] )
  pos <- a[ a > context$threshold ]
  if ( length( pos ) ) stats::quantile( pos, .TERMS.DYE.QUANTILE, names = FALSE ) else 0
}

# The dye's spectral variation beyond detector noise as an angle in degrees:
# atan( sqrt( tr( P C P ) ) / ||s|| ), C the mean of the halves' covariances
# per unit abundance squared, P the projector orthogonal to the reference
# spectrum s. Since P q = P for the dye's projector q, P C P is the same
# whatever the other spectra in the design. 0 when tr( P C P ) <= 0.
.terms.var.angle <- function( s, c.first, c.second ) {
  s <- as.numeric( s )
  ss <- sum( s * s )
  if ( !is.finite( ss ) || ss <= 0 ) return( NA_real_ )
  cc <- 0.5 * ( c.first + c.second )
  cs <- as.vector( cc %*% s )
  tr <- sum( diag( cc ) ) - sum( s * cs ) / ss
  if ( !is.finite( tr ) ) return( NA_real_ )
  atan( sqrt( max( tr, 0 ) ) / sqrt( ss ) ) * 180 / pi
}

# The replicated term of one dye, its rho_q99 and whether it is kept:
# directions judged against the context it was learnt in, threshold, ramp
# and rho_q99 against the one it is applied in.
.terms.finish <- function( learnt, applied, y, f, c.first, c.second, a2.first ) {
  desc <- list( dye.q99 = .terms.dye.q99( y, applied, f ), shapes = 0L, rho.q99 = 0,
                var.angle = .terms.var.angle( learnt$design[ f, ], c.first, c.second ),
                term = FALSE, reason = "" )
  rep <- .terms.replicated( c.first, c.second, a2.first, learnt )
  desc$shapes <- length( rep$var )
  if ( !length( rep$var ) ) {
    desc$reason <- "no replicated variation"
    return( list( desc = desc, term = NULL ) )
  }
  ramp <- .terms.ramp.bounds( applied, rep$shapes, rep$var )
  full <- ramp[ 2 ]
  desc$rho.q99 <- if ( is.finite( full ) && full > 0 ) ( desc$dye.q99 / full )^2 else 0
  if ( desc$rho.q99 < .TERMS.RHO.MIN ) {
    desc$reason <- sprintf( "rho_q99 below %g", .TERMS.RHO.MIN )
    return( list( desc = desc, term = NULL ) )
  }
  desc$term <- TRUE
  list( desc = desc, term = list( shapes = rep$shapes, var = rep$var, threshold = applied$threshold, ramp = ramp ) )
}
