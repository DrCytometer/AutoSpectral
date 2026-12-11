# estimate_noise_model_multi.R

#' @title Estimate One Detector Noise Model From Several Particle Types
#'
#' @description
#' Fits one noise model per cytometer from single-stained controls on several
#' particle types acquired with the same detector settings: a reference
#' folder of cell controls (with its unstained cells) and any number of bead
#' folders. Kappa (counts per unit) is a detector property and is shared;
#' sigma0 is fitted per particle type, since its level depends on the
#' particle (e.g. SpectraComp beads about 1.2-1.4 times cells).
#'
#' Each bead folder's groups are built as `estimate.noise.model()` builds them
#' for a fit from bead controls alone (its controls' positives, its bead
#' negatives), labelled with the folder's particle type and fitted jointly
#' with the reference folder's groups. Particle types in `kappa.exclude` are
#' kept out of the kappa fit: the model is fitted without them, then their
#' sigma0 and per-control c_g are fitted with kappa held at that fit.
#'
#' Use `noise.model.for.particle()` to get the model one particle type's
#' controls should use (its sigma0 as the `"beads"` class, its spectra).
#'
#' Simplifications: a bead folder that also holds unstained cells or cell
#' controls contributes only its bead groups; the held-out calibration of
#' the result covers every folder together.
#'
#' @param particles Named list, one entry per particle type, each a list with
#'   `control.dir`, `control.def.file`, `spectra` and (optional)
#'   `spectral.variants`, as for `estimate.noise.model()`. All must have the
#'   same detectors.
#' @param asp The AutoSpectral parameter list.
#' @param reference Character, the name in `particles` of the cell folder
#'   (with unstained cells). Default `"Cells"`.
#' @param kappa.exclude Character vector or `NULL` (default), particle types
#'   kept out of the kappa fit.
#' @param output.dir,save As `estimate.noise.model()`. `save` defaults to
#'   `FALSE`.
#' @param verbose Logical. Default `TRUE`.
#' @param ... Other arguments of `estimate.noise.model()` (e.g.
#'   `bead.af.rows`, `laser.split`, `per.control.quadratic`), used for every
#'   folder.
#'
#' @return The noise model of `estimate.noise.model()`, with `by.class`
#'   holding one entry per particle type (`"cells"` for the reference, else
#'   the particle name), plus `particles` (the particle types),
#'   `kappa.excluded` and `particle.negatives` (up to 5000 held-out bead
#'   negatives per bead particle type).
#'
#' @export
estimate.noise.model.multi <- function(
    particles,
    asp,
    reference     = "Cells",
    kappa.exclude = NULL,
    output.dir    = NULL,
    save          = FALSE,
    verbose       = TRUE,
    ...
) {
  if ( is.null( names( particles ) ) || !reference %in% names( particles ) )
    stop( "`particles` must be a named list with an entry named '", reference, "'.", call. = FALSE )
  others <- setdiff( names( particles ), reference )
  bad <- setdiff( kappa.exclude, others )
  if ( length( bad ) )
    stop( "`kappa.exclude` must name non-reference particle types: ", paste( bad, collapse = ", " ),
          call. = FALSE )
  for ( p in names( particles ) )
    if ( is.null( particles[[ p ]]$control.dir ) || is.null( particles[[ p ]]$control.def.file ) ||
         is.null( particles[[ p ]]$spectra ) )
      stop( "Particle '", p, "' needs control.dir, control.def.file and spectra.", call. = FALSE )

  prefix <- function( p, x ) paste0( p, ": ", x )
  relabel <- function( groups, p ) lapply( groups, function( gr ) {
    gr$name <- prefix( p, gr$name ); gr$cls <- p; gr } )

  extra <- list( fit.groups = list(), cal.groups = list(), bead.test = list(), negatives = list(),
                 sources = list(), notes = character( 0 ), detectors = NULL,
                 sigma0.classes = c( "cells", others ), kappa.exclude = kappa.exclude )
  for ( p in others ) {
    if ( verbose ) message( "\033[34mNoise groups: ", p, "\033[0m" )
    x <- particles[[ p ]]
    g <- estimate.noise.model( control.dir = x$control.dir, control.def.file = x$control.def.file,
                               asp = asp, spectra = x$spectra, spectral.variants = x$spectral.variants,
                               save = FALSE, verbose = verbose, return.groups = TRUE, ... )
    if ( is.null( extra$detectors ) ) extra$detectors <- g$detectors
    if ( !identical( g$detectors, extra$detectors ) )
      stop( "Particle '", p, "' has other detectors than the first bead folder.", call. = FALSE )
    beads <- function( groups ) Filter( function( gr ) identical( gr$cls, "beads" ), groups )
    if ( !g$beads.only )
      message( "\033[32m", "  ", p, ": only its bead groups are used (it also holds unstained cells or cell controls).", "\033[0m" )
    extra$fit.groups <- c( extra$fit.groups, relabel( beads( g$fit.groups ), p ) )
    extra$cal.groups <- c( extra$cal.groups, relabel( beads( g$cal.groups ), p ) )
    if ( length( g$bead.test ) )
      extra$bead.test <- c( extra$bead.test, stats::setNames( g$bead.test, prefix( p, names( g$bead.test ) ) ) )
    extra$negatives <- c( extra$negatives, unname( g$negatives ) )
    src <- g$sources[ !names( g$sources ) %in% "Unstained" ]
    if ( length( src ) ) extra$sources <- c( extra$sources, stats::setNames( src, prefix( p, names( src ) ) ) )
    if ( length( g$notes ) ) extra$notes <- c( extra$notes, prefix( p, g$notes ) )
  }

  x <- particles[[ reference ]]
  if ( verbose ) message( "\033[34mJoint noise model: ", reference, " and ", paste( others, collapse = ", " ),
                          "\033[0m" )
  model <- estimate.noise.model( control.dir = x$control.dir, control.def.file = x$control.def.file,
                                 asp = asp, spectra = x$spectra, spectral.variants = x$spectral.variants,
                                 output.dir = output.dir, save = save, verbose = verbose,
                                 extra.groups = if ( length( others ) ) extra else NULL, ... )
  model$particles      <- c( stats::setNames( "cells", reference ), stats::setNames( others, others ) )
  model$kappa.excluded <- kappa.exclude
  model$particle.negatives <- lapply( stats::setNames( others, others ), function( p ) {
    hit <- startsWith( names( extra$bead.test ), prefix( p, "" ) )
    if ( !any( hit ) ) return( NULL )
    x <- do.call( rbind, unname( extra$bead.test[ hit ] ) )
    x[ .subsample.idx( nrow( x ), 5000L, 0L ), , drop = FALSE ]
  } )
  model
}

#' @title The Noise Model One Particle Type Uses
#'
#' @description
#' From a model of `estimate.noise.model.multi()`, the model a particle type's
#' controls use: the reference cells' sigma0 as the `"cells"` class and this
#' particle type's sigma0 as the `"beads"` class, with kappa shared. For a
#' bead particle type the unstained cell sample is cleared, since it lies in
#' the reference folder.
#'
#' The negatives' variances without AF (unmixed by OLS) depend on the
#' spectra, so they are measured again under this particle type's `spectra`
#' (the cells' kept as fitted when `spectra` are the fit's own): the cells'
#' from the kept unstained cells, the beads' from this particle
#' type's own kept bead negatives (none for the reference). The model is then
#' stamped with `spectra`, so `autospectral.model()` accepts it.
#'
#' @param noise.model A model from `estimate.noise.model.multi()`.
#' @param particle Character, a name in `noise.model$particles`.
#' @param spectra Fluorophore spectra of this particle type's controls
#'   (fluorophores x detectors; an `AF` row is dropped).
#'
#' @return A noise model with classes `"cells"` and `"beads"`.
#'
#' @export
noise.model.for.particle <- function( noise.model, particle, spectra ) {
  cls.of <- noise.model$particles
  if ( is.null( cls.of ) || !particle %in% names( cls.of ) )
    stop( "`particle` must be one of: ", paste( names( cls.of ), collapse = ", " ), call. = FALSE )
  cls <- cls.of[[ particle ]]
  bc  <- noise.model$by.class
  if ( is.null( bc ) || !cls %in% names( bc ) )
    stop( "The noise model has no sigma0 for '", particle, "'.", call. = FALSE )
  view <- noise.model
  view$by.class <- list( cells = bc$cells, beads = bc[[ cls ]] )
  rows <- c( "cells", cls )
  view$classes <- c( "cells", "beads" )
  view$sigma0.sq.by.class <- noise.model$sigma0.sq.by.class[ rows, , drop = FALSE ]
  view$flags.by.class     <- noise.model$flags.by.class[ rows, , drop = FALSE ]
  rownames( view$sigma0.sq.by.class ) <- rownames( view$flags.by.class ) <- view$classes
  if ( cls != "cells" ) view$unstained <- NA_character_
  view$particle <- particle

  spectra <- as.matrix( spectra )
  spectra <- spectra[ rownames( spectra ) != "AF", , drop = FALSE ]
  if ( !identical( colnames( spectra ), noise.model$detectors ) )
    stop( "`spectra` must have the noise model's detectors as columns, in order.", call. = FALSE )
  ols.var <- function( x ) if ( is.null( x ) ) NULL else apply( unmix.ols( x, spectra ), 2, stats::mad )^2
  beads <- if ( cls == "cells" ) NULL else noise.model$particle.negatives[[ particle ]]
  same <- identical( dimnames( spectra ), dimnames( noise.model$null.spectra ) ) &&
    isTRUE( all.equal( spectra, as.matrix( noise.model$null.spectra ), tolerance = 0 ) )
  if ( !same ) view$cell.null.var <- ols.var( noise.model$cell.negatives )
  view$bead.null.var  <- ols.var( beads )
  view$bead.negatives <- beads
  view$null.spectra   <- spectra
  stamp <- attr( noise.model, "built.from" )
  stamp$spectra <- .spectra.fingerprint( spectra )
  stamp$step    <- "noise.model.for.particle()"
  attr( view, "built.from" ) <- stamp
  view
}
