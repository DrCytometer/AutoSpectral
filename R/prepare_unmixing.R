# prepare_unmixing.R
#
# Simplifications of this version: each unstained cell sample gives one AF
# profile and a sample is unmixed with one profile; the noise model selects
# its events by its own scatter core and singlet band, while the spread,
# variant terms and settled spread read the controls in the gating the
# spectra were isolated with; a stage is reused on its inputs' fingerprints
# (file names, sizes and modification times, the control file's text, the
# settings), not on the events themselves.

# The steps of the preparation, in the order their dependencies force.
.PREPARE.STAGES <- c( "af.profiles", "spread", "noise.model", "variant.terms", "settled.spread", "af.bend" )


#' @title Prepare an AutoSpectral Model for Noise-Model Unmixing
#'
#' @description
#' Builds, in one call, everything `unmix.fcs()` and `unmix.folder()` need
#' for `pipeline = "noise"`, from the single-stained controls and the
#' unstained samples, and saves the model after every step. A second call
#' with the same output folder reuses every step whose inputs have not
#' changed, so an interrupted preparation carries on where it stopped.
#'
#' In plain terms, the steps are, in order:
#' 1. **AF profiles**: the autofluorescence spectra of each unstained cell
#'    sample (the control file's `AF` row, its unstained cell negatives, and
#'    any `unstained.samples` given, such as the unstained sample of each
#'    tissue), each with its negative envelope (`get.af.spectra()`).
#' 2. **Spillover spread** and the unmixed positivity thresholds
#'    (`get.spillover.spread()`).
#' 3. **Noise model**: how noisy each detector is at each brightness
#'    (`estimate.noise.model()`).
#' 4. **Spectral variant terms**: how each dye's spectrum varies from cell
#'    to cell in bright cells (`set.model.variant.terms()`); with
#'    `variants = TRUE`, the default. The unmixing uses them only with
#'    `use.variants = TRUE`.
#' 5. **Settled spread**: the spread measured again on the controls as the
#'    noise-model unmixing itself unmixes them (`set.model.settled.spread()`).
#' 6. **AF shape bend** of each AF profile, learnt under the settled spread
#'    (`set.model.af.bend()`); with `af.shape.bend = TRUE`, the default.
#'
#' The output folder holds the model (`autospectral_model.rds`), the stage
#' table (`stages.csv`, see `read.run.status()`), and the figures and tables
#' the steps write (AF spectra, spread heatmap, `spillover_spread.rds`,
#' `noise_model.rds`): every output folder of `asp` given as a relative path
#' is placed inside `output.dir`.
#'
#' A step is reused when the stage table has a finished row for it with the
#' same fingerprint, and the model still holds its result. A fingerprint
#' covers what the step is built from: the spectra, the control file's text,
#' the names, sizes and modification times of the control files (and of the
#' unstained samples), the step's settings, the cytometer's ceiling, the
#' package version, and the fingerprints of the steps it depends on. So a
#' changed control file re-runs the spread and everything after it, while a
#' new unstained sample adds its AF profile and re-runs only the steps that
#' use AF profiles.
#'
#' @param control.dir Character, folder of the single-stained control FCS
#'   files.
#' @param control.def.file Character, the control definition CSV.
#' @param asp The AutoSpectral parameter list.
#' @param spectra Numeric matrix, the fluorophore spectra (fluorophores x
#'   detectors). An `AF` row is dropped.
#' @param unstained.samples Optional named character vector of unstained
#'   cell FCS files outside the control file, one AF profile each, named by
#'   profile (for example `c( Lung = "AF samples/Lung unstained.fcs" )`),
#'   or the path of a CSV with columns `af.profile` and `file` (as saved by
#'   the AutoSpectral app). A file that is also in the control file takes
#'   the name given here.
#' @param variants Logical, learn the spectral variant terms. Default `TRUE`.
#' @param af.shape.bend Logical, learn the AF shape bends. Default `TRUE`.
#' @param output.dir Character, the folder of the model, the stage table and
#'   the steps' outputs. Default `"AutoSpectral_model"`.
#' @param figures Logical, draw the steps' figures. Default `TRUE`.
#' @param af.args,spread.args,noise.args,terms.args,settle.args Named lists
#'   of further arguments to `get.af.spectra()`, `get.spillover.spread()`,
#'   `estimate.noise.model()`, `learn.variant.terms()` and
#'   `settle.spillover.spread()`. They are part of the steps' fingerprints.
#'   The spread, variant terms and settled spread read the controls in the
#'   event gating the spectra were isolated with: `gating = "automated"`
#'   (the default, `get.spectra.automated()`'s cleaning, with its
#'   `singlet.quantiles` and `remove.doublets`) or a `flow.control` from
#'   `define.flow.control()`, given in `spread.args`, `terms.args` and
#'   `settle.args`.
#' @param refit `FALSE` (default), `TRUE` (build every step again), or the
#'   names of steps to build again (`"af.profiles"`, `"spread"`,
#'   `"noise.model"`, `"variant.terms"`, `"settled.spread"`, `"af.bend"`);
#'   the steps after the first one named are built again too.
#' @param threads Integer, threads of the steps that use them. Default
#'   `asp$worker.process.n`.
#' @param verbose Logical. Default `TRUE`.
#'
#' @return The `autospectral.model`, also saved as
#'   `autospectral_model.rds` in `output.dir`. Add the per-sample table with
#'   `set.model.samples()` before unmixing samples that need different AF
#'   profiles, or use `run.autospectral()`, which does both.
#'
#' @seealso [run.autospectral()], [read.run.status()], [autospectral.model()]
#'
#' @export

prepare.unmixing <- function(
    control.dir,
    control.def.file,
    asp,
    spectra,
    unstained.samples = NULL,
    variants          = TRUE,
    af.shape.bend     = TRUE,
    output.dir        = "AutoSpectral_model",
    figures           = TRUE,
    af.args           = list(),
    spread.args       = list(),
    noise.args        = list(),
    terms.args        = list(),
    settle.args       = list(),
    refit             = FALSE,
    threads           = NULL,
    verbose           = TRUE
) {

  unstained.samples <- .unstained.samples.arg( unstained.samples )
  .check.prepare.inputs( control.dir, control.def.file, unstained.samples )
  state <- .open.run( output.dir )
  .acquire.run.lock( state$dir )
  on.exit( .release.run.lock( state$dir ), add = TRUE )
  asp <- .run.asp( asp, state$dir )
  spectra <- .prepare.spectra( spectra )
  model <- .load.run.model( state, spectra, asp, verbose )
  model <- .set.run.markers( state, model, control.def.file )
  if ( .begin.model.checks() ) on.exit( .end.model.checks(), add = TRUE )

  .prepare.stages(
    state, model, control.dir, control.def.file, asp, unstained.samples, variants, af.shape.bend,
    figures, list( af = af.args, spread = spread.args, noise = noise.args, terms = terms.args,
                   settle = settle.args ),
    refit, threads, verbose )
}


# The preparation's stages, shared by prepare.unmixing() and
# run.autospectral(). Returns the model.
.prepare.stages <- function( state, model, control.dir, control.def.file, asp, unstained.samples, variants,
                             af.shape.bend, figures, args, refit, threads, verbose, stop.after = NULL ) {

  redo <- .refit.stages( refit )
  spectra <- model$spectra
  if ( is.null( threads ) ) threads <- asp$worker.process.n
  base <- .base.inputs( spectra, asp )
  controls <- .control.inputs( control.dir, control.def.file )

  # 1. AF profiles, one stage per unstained sample
  plan <- .unstained.plan( control.dir, control.def.file, unstained.samples )
  profile.fps <- character( 0 )
  for ( i in seq_len( nrow( plan ) ) ) {
    name <- plan$name[ i ]
    path <- plan$path[ i ]
    stage <- paste0( "af.profile: ", name )
    fp <- .inputs.fingerprint( base, file = .files.info( path ), args = args$af )
    profile.fps[ name ] <- fp
    model <- .run.stage(
      state, stage, fp, reuse = model, verbose = verbose,
      present = !"af.profiles" %in% redo && !is.null( model$af.profiles[[ name ]] ),
      run = function() {
        af <- do.call( get.af.spectra, .with.args(
          list( unstained.sample = path, asp = asp, spectra = spectra, figures = figures,
                parallel = TRUE, threads = threads, verbose = verbose ), args$af ) )
        set.model.part( model, "af.profiles", af, name = name )
      } )
  }
  profiles.fp <- .inputs.fingerprint( profile.fps[ sort( names( profile.fps ) ) ] )
  state$fingerprints[[ "af.profiles" ]] <- profiles.fp
  .check.stop.after( "af.profiles", stop.after )

  # 2. Spillover spread and thresholds
  spread.fp <- .inputs.fingerprint( base, controls, args = .gating.args.fingerprint( args$spread ) )
  model <- .run.stage(
    state, "spread", spread.fp, reuse = model, verbose = verbose,
    present = !"spread" %in% redo && !is.null( model$spread ),
    run = function() {
      sp <- do.call( get.spillover.spread, .with.args(
        list( control.dir = control.dir, control.def.file = control.def.file, asp = asp, spectra = spectra,
              figures = figures, output.dir = state$dir, threads = threads, verbose = verbose ), args$spread ) )
      set.model.part( model, "spread", sp )
    } )
  .check.stop.after( "spread", stop.after )

  # 3. Noise model
  noise.fp <- .inputs.fingerprint( spread.fp, controls, args = args$noise )
  model <- .run.stage(
    state, "noise.model", noise.fp, reuse = model, verbose = verbose,
    present = !"noise.model" %in% redo && !is.null( model$noise.model ),
    run = function() {
      nm <- do.call( estimate.noise.model, .with.args(
        list( control.dir = control.dir, control.def.file = control.def.file, asp = asp, spectra = spectra,
              spectral.variants = model$spread, output.dir = state$dir, threads = threads, verbose = verbose ),
        args$noise ) )
      set.model.part( model, "noise.model", nm )
    } )
  .check.stop.after( "noise.model", stop.after )

  # 4. Variant terms
  terms.fp <- .inputs.fingerprint( noise.fp, profiles.fp, controls, args = .gating.args.fingerprint( args$terms ) )
  if ( variants ) {
    model <- .run.stage(
      state, "variant.terms", terms.fp, reuse = model, verbose = verbose,
      present = !"variant.terms" %in% redo && !is.null( model$variant.terms ),
      run = function() do.call( set.model.variant.terms, .with.args(
        list( model = model, control.dir = control.dir, control.def.file = control.def.file, asp = asp,
              refit = "variant.terms" %in% redo, verbose = verbose ), args$terms ) ) )
  } else {
    .skip.stage( state, "variant.terms", terms.fp, "variants = FALSE", verbose )
  }
  .check.stop.after( "variant.terms", stop.after )

  # 5. Settled spread
  settle.fp <- .inputs.fingerprint( noise.fp, spread.fp, profiles.fp, controls,
                                    args = .gating.args.fingerprint( args$settle ) )
  settle.hit <- match( "settled.spread", state$stages$stage )
  model <- .run.stage(
    state, "settled.spread", settle.fp, reuse = model, verbose = verbose,
    present = !"settled.spread" %in% redo &&
      ( !is.null( model$settled.spread ) || identical( state$stages$status[ settle.hit ], "skipped" ) ),
    run = function() do.call( set.model.settled.spread, .with.args(
      list( model = model, control.dir = control.dir, control.def.file = control.def.file, asp = asp,
            refit = "settled.spread" %in% redo, verbose = verbose, use.rcpp = .prepare.rcpp(),
            threads = threads ), args$settle ) ) )
  # A settled spread that could not be fitted (no control with enough bright
  # events) is recorded as skipped: the first-pass spread is used, and a
  # later call with the same inputs does not try again.
  settle.hit <- match( "settled.spread", state$stages$stage )
  if ( is.null( model$settled.spread ) && identical( state$stages$status[ settle.hit ], "done" ) ) {
    why <- state$stages$messages[ settle.hit ]
    .skip.stage( state, "settled.spread", settle.fp,
                 paste0( "not fitted, the first-pass spread is used", if ( !is.na( why ) ) paste0( ": ", why ) ),
                 verbose )
  }
  .check.stop.after( "settled.spread", stop.after )

  # 6. AF shape bends, under the settled spread
  bend.fp <- .inputs.fingerprint( noise.fp, settle.fp, profiles.fp )
  if ( !af.shape.bend ) {
    .skip.stage( state, "af.bend", bend.fp, "af.shape.bend = FALSE", verbose )
  } else if ( !length( model$af.profiles ) ) {
    .skip.stage( state, "af.bend", bend.fp, "no AF profile", verbose )
  } else {
    model <- .run.stage(
      state, "af.bend", bend.fp, reuse = model, verbose = verbose,
      present = !"af.bend" %in% redo && !is.null( model$af.bend ),
      run = function() set.model.af.bend( model, asp, refit = "af.bend" %in% redo, verbose = verbose ) )
  }
  .check.stop.after( "af.bend", stop.after )

  state$fingerprints[[ "prepare" ]] <- .inputs.fingerprint( profiles.fp, spread.fp, noise.fp,
                                                            if ( variants ) terms.fp else NULL,
                                                            settle.fp, if ( af.shape.bend ) bend.fp else NULL )
  model
}


# ---------------------------------------------------------------------------
# Inputs
# ---------------------------------------------------------------------------

# `unstained.samples` as a named character vector: given as one, or read
# from a CSV with columns af.profile and file.
.unstained.samples.arg <- function( unstained.samples ) {
  if ( is.null( unstained.samples ) || !length( unstained.samples ) ) return( NULL )
  if ( is.character( unstained.samples ) && length( unstained.samples ) == 1L && is.null( names( unstained.samples ) ) &&
       grepl( "\\.csv$", unstained.samples, ignore.case = TRUE ) ) {
    if ( !file.exists( unstained.samples ) )
      stop( "Unstained samples file not found: ", unstained.samples, call. = FALSE )
    tab <- utils::read.csv( unstained.samples, stringsAsFactors = FALSE, strip.white = TRUE )
    if ( !all( c( "af.profile", "file" ) %in% names( tab ) ) )
      stop( "The unstained samples file needs the columns af.profile and file.", call. = FALSE )
    if ( !nrow( tab ) ) return( NULL )
    return( stats::setNames( as.character( tab$file ), as.character( tab$af.profile ) ) )
  }
  unstained.samples
}

.check.prepare.inputs <- function( control.dir, control.def.file, unstained.samples ) {
  if ( !dir.exists( control.dir ) ) stop( "Control folder not found: ", control.dir, call. = FALSE )
  if ( !file.exists( control.def.file ) ) stop( "Control file not found: ", control.def.file, call. = FALSE )
  if ( length( unstained.samples ) ) {
    if ( is.null( names( unstained.samples ) ) || any( names( unstained.samples ) == "" ) )
      stop( "`unstained.samples` must be named by AF profile.", call. = FALSE )
    missing <- unstained.samples[ !file.exists( unstained.samples ) ]
    if ( length( missing ) )
      stop( "Unstained sample(s) not found: ", paste( missing, collapse = ", " ), call. = FALSE )
  }
  invisible( TRUE )
}

.prepare.spectra <- function( spectra ) {
  spectra <- as.matrix( spectra )
  storage.mode( spectra ) <- "double"
  spectra[ rownames( spectra ) != "AF", , drop = FALSE ]
}

# The unstained cell samples that get an AF profile: the control file's AF
# row, its "Negative" rows of control type cells and the universal negatives
# of its cell controls, then `unstained.samples`. One row per file (matched
# on the file name), named by the file name without .fcs unless
# `unstained.samples` names it.
.unstained.plan <- function( control.dir, control.def.file, unstained.samples = NULL ) {
  tab <- utils::read.csv( control.def.file, stringsAsFactors = FALSE, strip.white = TRUE )
  type <- if ( "control.type" %in% names( tab ) ) tolower( tab$control.type ) else rep( "cells", nrow( tab ) )
  cells <- !grepl( "bead", type )
  fl <- as.character( tab$fluorophore )
  neg <- if ( "universal.negative" %in% names( tab ) ) as.character( tab$universal.negative ) else
    rep( NA_character_, nrow( tab ) )
  files <- c( tab$filename[ fl == "AF" & cells ], tab$filename[ grepl( "negative", fl, ignore.case = TRUE ) & cells ],
              neg[ cells & !fl %in% "AF" & !grepl( "negative", fl, ignore.case = TRUE ) ] )
  files <- unique( files[ !is.na( files ) & grepl( "\\.fcs$", files, ignore.case = TRUE ) ] )
  plan <- data.frame( name = sub( "\\.fcs$", "", files, ignore.case = TRUE ),
                      path = file.path( control.dir, files ), stringsAsFactors = FALSE )
  plan <- plan[ file.exists( plan$path ), , drop = FALSE ]

  if ( length( unstained.samples ) ) {
    given <- data.frame( name = names( unstained.samples ), path = unname( as.character( unstained.samples ) ),
                         stringsAsFactors = FALSE )
    plan <- plan[ !tolower( basename( plan$path ) ) %in% tolower( basename( given$path ) ), , drop = FALSE ]
    plan <- rbind( plan, given )
  }
  if ( anyDuplicated( plan$name ) )
    stop( "Two unstained samples would give AF profiles of the same name: ",
          paste( unique( plan$name[ duplicated( plan$name ) ] ), collapse = ", " ),
          ". Name them in `unstained.samples`.", call. = FALSE )
  rownames( plan ) <- NULL
  plan
}

.refit.stages <- function( refit ) {
  if ( isTRUE( refit ) ) return( .PREPARE.STAGES )
  if ( isFALSE( refit ) || is.null( refit ) || !length( refit ) ) return( character( 0 ) )
  bad <- setdiff( refit, .PREPARE.STAGES )
  if ( length( bad ) )
    stop( "`refit` names unknown steps: ", paste( bad, collapse = ", " ), ". Steps: ",
          paste( .PREPARE.STAGES, collapse = ", " ), ".", call. = FALSE )
  .PREPARE.STAGES[ seq.int( min( match( refit, .PREPARE.STAGES ) ), length( .PREPARE.STAGES ) ) ]
}

.prepare.rcpp <- function() isTRUE( suppressWarnings( .noise.rcpp.available( FALSE ) ) )
