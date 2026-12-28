# run_autospectral.R
#
# Simplifications of this version: sample file names must be unique across
# the folders given and their subfolders.

.RUN.STAGES <- c( "control.file", "samples", "spectra", .PREPARE.STAGES, "correction", "unmix" )
.RUN.ACTIVE.FILE <- "corrections_active.csv"


#' @title Run the AutoSpectral Pipeline from Controls to Unmixed Files
#'
#' @description
#' Runs the whole noise-model pipeline in one call, writing a stage table as
#' it goes so that a run that stops (an error, an interruption, a computer
#' that went to sleep) can be started again with the same call and carries
#' on from where it stopped: finished stages whose inputs are unchanged are
#' kept, and files already unmixed are not unmixed again.
#'
#' The stages, in order:
#' 1. `control.file`: `check.control.file()`. Errors (missing or unreadable
#'    files, mixed cytometers or parameters) stop the run; warnings are
#'    recorded.
#' 2. `samples`: the per-sample table of the FCS files in `fcs.dir`: which AF
#'    profile each cell file is unmixed with, beads or cells. A cell file
#'    without an AF profile stops the run here, before any heavy work, naming
#'    the files (see `af.assignment` and `samples`).
#' 3. `spectra`: the fluorophore spectra, given in `spectra`, or extracted
#'    from the controls with `get.spectra.automated()`.
#' 4. The preparation of `prepare.unmixing()`: one `af.profile: <name>`
#'    stage per unstained sample, then `spread`, `noise.model`,
#'    `variant.terms`, `settled.spread` and `af.bend`.
#' 5. `correction`: Spectral Correction (`set.model.corrections()`) of each
#'    correction group of the sample table (see `correction`), its tables
#'    and figures in `spectral_correction/`. Skipped when no file has a
#'    group. A group whose inputs are unchanged is kept. The corrected rows
#'    each group's files are unmixed with can be unticked in
#'    `corrections_active.csv` (columns `group`, `fluorophore`, `active`;
#'    the app's Review page writes it); a changed tick unmixes that group's
#'    files again.
#' 6. `unmix`: each sample file unmixed with `unmix.fcs( pipeline = "noise"
#'    )` into `unmixed/<folder>/` of the output folder, a file of a
#'    correction group with its group's active corrected rows. Each file is
#'    recorded in `unmixed_files.csv` once written; a file is unmixed again
#'    only when its inputs (the model, its corrections, its row of the
#'    sample table, the unmixing settings, the file itself) changed or its
#'    output is missing. A file without every detector of the model (for
#'    example one from another cytometer) is marked `"failed"`, with the
#'    missing detectors in its messages, and the other files are unmixed.
#'
#' The run stops on missing or unreadable inputs and on an error raised by a
#' step. The steps' own quality checks (a noise calibration out of band, a
#' spread that did not settle, a control with few positives) only warn; their
#' warnings are recorded in the stage's `messages` and the run carries on.
#' One run at a time can use an output folder: the run holds `run.lock` in
#' it while it goes on, and a second run there stops at once (a lock left by
#' a process that has ended is replaced). A
#' stage that fails leaves the stage table, the model as it stood after the
#' last finished stage, and all finished stages' outputs on disk. Read the progress, also from another R
#' session while the run goes on, with `read.run.status()`.
#'
#' @param control.dir Character, folder of the single-stained control FCS
#'   files.
#' @param control.def.file Character, the control definition CSV.
#' @param fcs.dir Character, one or more folders of sample FCS files to
#'   unmix. FCS files in their subfolders are included; the unmixed files
#'   keep the subfolders under `unmixed/<folder>/`. File names must be
#'   unique across all of them.
#' @param asp The AutoSpectral parameter list.
#' @param output.dir Character, the run's folder: model, stage tables,
#'   figures and the unmixed files. Default `"AutoSpectral_run"`.
#' @param spectra Optional spectra: a matrix (fluorophores x detectors) or
#'   the path of a spectra CSV as saved by AutoSpectral. Default `NULL`:
#'   extracted with `get.spectra.automated()`.
#' @param unstained.samples Optional named character vector of unstained
#'   cell FCS files outside the control file, one AF profile each, named by
#'   profile, or the path of a CSV with columns `af.profile` and `file` (see
#'   `prepare.unmixing()`).
#' @param af.assignment Optional AF profile of each sample file: one profile
#'   name for every cell file, or a vector named by file name. Needed when
#'   the run has more than one AF profile.
#' @param samples Optional per-sample table (a data frame or the path of a
#'   CSV) with columns `file`, `particle`, `af.profile` and optionally
#'   `correction.group`, as made by `define.sample.table()`. Files are
#'   matched on their names; `af.assignment` is applied on top.
#' @param variants,af.shape.bend Logical, learn the spectral variant terms
#'   and the AF shape bends (see `prepare.unmixing()`). Defaults `TRUE`.
#' @param correction Spectral Correction groups: `"table"` (default) the
#'   sample table's `correction.group` column (none set: no correction);
#'   `"all"` one group of every cell sample file without one; `"folder"`
#'   one group per sample folder for files without one; `"none"` no
#'   correction. Bead files and the run's unstained samples are never in a
#'   group. A cell file in a group needs an AF profile.
#' @param correction.apply Optional character, the sample folders (as the
#'   run's file table names them: the sample folder's name, then any
#'   subfolder) whose files are unmixed with the corrected spectra, as
#'   Honeychrome's "Apply the corrections to the samples of": each cell file
#'   there that is not an unstained sample takes its own correction group,
#'   else the group of its folder, else the group of all samples; files of
#'   other folders keep the base spectra. `character( 0 )` keeps the
#'   corrections without using them. Default `NULL`: the files of the
#'   correction groups, each with its own group.
#' @param use.variants,prior.lambda Unmixing settings, as in `unmix.fcs()`.
#'   Defaults `FALSE` and `1`.
#' @param stop.after Optional stage name: end the run after that stage
#'   (`"control.file"`, `"samples"`, `"spectra"`, `"af.profiles"`,
#'   `"spread"`, `"noise.model"`, `"variant.terms"`, `"settled.spread"`,
#'   `"af.bend"`, `"correction"`). For example `"af.bend"` prepares the
#'   model without correcting or unmixing.
#' @param figures Logical, draw the steps' figures. Default `TRUE`.
#' @param spectra.args Named list of further arguments to
#'   `get.spectra.automated()`. Its `singlet.quantiles` and
#'   `remove.doublets` also set the event gating of the spread, variant terms
#'   and settled spread, unless their own argument lists set them.
#' @param af.args,spread.args,noise.args,terms.args,settle.args As in
#'   `prepare.unmixing()`.
#' @param correction.args Named list of further arguments to
#'   `set.model.corrections()` (for example `max.events`, `smooth.updates`,
#'   `fixed.fluorophores`, `unstained`, `settings`).
#' @param unmix.args Named list of further arguments to `unmix.fcs()`.
#' @param refit As in `prepare.unmixing()`.
#' @param threads Integer, threads. Default `asp$worker.process.n`.
#' @param verbose Logical. Default `TRUE`.
#'
#' @return Invisibly, the run's status (`read.run.status()`): the stage
#'   table, the table of unmixed files and the model's path.
#'
#' @seealso [prepare.unmixing()], [read.run.status()], [unmix.fcs()]
#'
#' @export

run.autospectral <- function(
    control.dir,
    control.def.file,
    fcs.dir,
    asp,
    output.dir        = "AutoSpectral_run",
    spectra           = NULL,
    unstained.samples = NULL,
    af.assignment     = NULL,
    samples           = NULL,
    variants          = TRUE,
    af.shape.bend     = TRUE,
    correction        = c( "table", "all", "folder", "none" ),
    use.variants      = FALSE,
    prior.lambda      = 1,
    stop.after        = NULL,
    figures           = TRUE,
    spectra.args      = list(),
    af.args           = list(),
    spread.args       = list(),
    noise.args        = list(),
    terms.args        = list(),
    settle.args       = list(),
    correction.args   = list(),
    correction.apply  = NULL,
    unmix.args        = list(),
    refit             = FALSE,
    threads           = NULL,
    verbose           = TRUE
) {

  correction <- match.arg( correction )
  if ( !is.null( stop.after ) ) {
    stop.stages <- c( "control.file", "samples", "spectra", .PREPARE.STAGES, "correction" )
    if ( !stop.after %in% stop.stages )
      stop( "`stop.after` must be one of: ", paste( stop.stages, collapse = ", " ), ".", call. = FALSE )
  }
  unstained.samples <- .unstained.samples.arg( unstained.samples )
  .check.prepare.inputs( control.dir, control.def.file, unstained.samples )
  missing.dirs <- fcs.dir[ !dir.exists( fcs.dir ) ]
  if ( length( missing.dirs ) )
    stop( "Sample folder(s) not found: ", paste( missing.dirs, collapse = ", " ), call. = FALSE )

  state <- .open.run( output.dir )
  .acquire.run.lock( state$dir )
  on.exit( .release.run.lock( state$dir ), add = TRUE )
  asp <- .run.asp( asp, state$dir )
  if ( is.null( threads ) ) threads <- asp$worker.process.n
  if ( .begin.model.checks() ) on.exit( .end.model.checks(), add = TRUE )
  if ( verbose ) message( "\033[32m", "AutoSpectral run in ", state$dir, "\033[0m" )

  withRestarts( withCallingHandlers( {

    # 1. control file
    controls <- .control.inputs( control.dir, control.def.file )
    .run.stage( state, "control.file", .inputs.fingerprint( controls, asp$cytometer ), verbose = verbose,
                run = function() .run.check.controls( state, control.dir, control.def.file, asp, verbose ) )
    .check.stop.after( "control.file", stop.after )

    # 2. samples
    plan <- .unstained.plan( control.dir, control.def.file, unstained.samples )
    files <- tryCatch( .run.sample.files( fcs.dir ), error = function( e ) e )
    sample.table <- if ( inherits( files, "error" ) ) files else
      tryCatch( .run.sample.table( files, plan, samples, af.assignment, correction ), error = function( e ) e )
    problem <- if ( inherits( sample.table, "error" ) ) conditionMessage( sample.table ) else NULL
    .run.stage( state, "samples", .inputs.fingerprint( if ( is.null( problem ) ) sample.table else problem ),
                verbose = verbose,
                run = function() {
                  if ( !is.null( problem ) ) stop( problem, call. = FALSE )
                  utils::write.csv( sample.table, file.path( state$dir, "samples.csv" ), row.names = FALSE )
                  TRUE
                } )
    .check.stop.after( "samples", stop.after )

    # 3. spectra
    spectra.path <- file.path( state$dir, "spectra.rds" )
    given <- if ( is.null( spectra ) ) NULL else .run.given.spectra( spectra )
    spectra.fp <- if ( is.null( given ) ) .inputs.fingerprint( controls, .base.inputs( NULL, asp ),
                                                               args = spectra.args ) else
      .inputs.fingerprint( given = .spectra.fingerprint( given ) )
    spectra.mat <- .run.stage(
      state, "spectra", spectra.fp, verbose = verbose,
      reuse = if ( file.exists( spectra.path ) ) readRDS( spectra.path ) else NULL,
      present = file.exists( spectra.path ),
      run = function() {
        sp <- if ( is.null( given ) ) do.call( get.spectra.automated, .with.args(
          list( control.dir = control.dir, control.def.file = control.def.file, asp = asp, figures = figures,
                verbose = verbose ), spectra.args ) ) else given
        sp <- .prepare.spectra( sp )
        saveRDS( sp, spectra.path )
        utils::write.csv( sp, file.path( state$dir, "spectra.csv" ) )
        sp
      } )
    .check.stop.after( "spectra", stop.after )

    # 4. preparation
    model <- .load.run.model( state, spectra.mat, asp, verbose )
    model <- .set.run.markers( state, model, control.def.file )
    gating.args <- spectra.args[ intersect( names( spectra.args ), c( "singlet.quantiles", "remove.doublets" ) ) ]
    model <- .prepare.stages(
      state, model, control.dir, control.def.file, asp, unstained.samples, variants, af.shape.bend,
      figures, list( af = af.args, spread = .with.args( gating.args, spread.args ), noise = noise.args,
                     terms = .with.args( gating.args, terms.args ),
                     settle = .with.args( gating.args, settle.args ) ),
      refit, threads, verbose, stop.after = stop.after )

    # 5. spectral correction
    model <- .run.correction( state, model, sample.table, control.dir, control.def.file, asp, correction.args,
                              threads, verbose )
    .check.stop.after( "correction", stop.after )

    # 6. unmixing
    unmix.settings <- list( use.variants = use.variants, prior.lambda = prior.lambda,
                            af.shape.bend = af.shape.bend, args = unmix.args )
    .run.unmix( state, model, files, sample.table, asp, unmix.settings, threads, verbose,
                apply = if ( is.null( correction.apply ) ) NULL else as.character( correction.apply ),
                unstained = basename( plan$path ) )

  }, autospectral.stop.after = function( cond ) {
    if ( verbose ) message( "\033[32m", conditionMessage( cond ), "\033[0m" )
    invokeRestart( "autospectral.end.run" )
  } ), autospectral.end.run = function() NULL )

  invisible( read.run.status( state$dir ) )
}


# ---------------------------------------------------------------------------
# Stages
# ---------------------------------------------------------------------------

# check.control.file(): errors stop the run, warnings are kept in
# control_file_issues.csv and the stage's messages.
.run.check.controls <- function( state, control.dir, control.def.file, asp, verbose ) {
  issues <- check.control.file( control.dir, control.def.file, asp, strict = FALSE, verbose = verbose )
  path <- file.path( state$dir, "control_file_issues.csv" )
  if ( !is.data.frame( issues ) || !nrow( issues ) ) {
    unlink( path )
    return( TRUE )
  }
  utils::write.csv( issues, path, row.names = FALSE )
  errors <- issues[ issues$severity == "error", , drop = FALSE ]
  if ( nrow( errors ) )
    stop( "The control file has errors (", paste( unique( errors$rule ), collapse = ", " ), "); see ", path, ".",
          call. = FALSE )
  for ( r in unique( issues$rule ) )
    warning( "Control file: ", r, " (", sum( issues$rule == r ), "); see control_file_issues.csv.", call. = FALSE )
  TRUE
}

# The FCS files in each sample folder and its subfolders, with an output
# folder per sample folder (its name, made unique) keeping the subfolders.
.run.sample.files <- function( fcs.dir ) {
  labels <- make.unique( basename( normalizePath( fcs.dir ) ), sep = "_" )
  out <- do.call( rbind, lapply( seq_along( fcs.dir ), function( i ) {
    rel <- list.files( fcs.dir[ i ], pattern = "\\.fcs$", ignore.case = TRUE, recursive = TRUE )
    if ( !length( rel ) ) return( NULL )
    sub <- dirname( rel )
    data.frame( path = file.path( fcs.dir[ i ], rel ),
                folder = ifelse( sub == ".", labels[ i ], file.path( labels[ i ], sub ) ),
                stringsAsFactors = FALSE )
  } ) )
  if ( is.null( out ) || !nrow( out ) ) stop( "No FCS files in: ", paste( fcs.dir, collapse = ", " ), call. = FALSE )
  if ( anyDuplicated( basename( out$path ) ) )
    stop( "Two sample files share a name: ",
          paste( unique( basename( out$path )[ duplicated( basename( out$path ) ) ] ), collapse = ", " ),
          ". File names must be unique across the sample folders.", call. = FALSE )
  out
}

# The per-sample table, checked against the AF profiles the run will hold.
# A cell file without one stops the run. `correction` fills in correction
# groups ("all", "folder"), clears them ("none") or keeps the table's
# ("table"); the run's unstained samples are never in a group.
.run.sample.table <- function( files, plan, samples, af.assignment, correction = "table" ) {
  profiles <- plan$name
  default.profile <- if ( length( profiles ) == 1L ) profiles else if ( !length( profiles ) ) NA_character_ else
    "auto"
  table <- define.sample.table( files$path, af.profile = default.profile )

  if ( !is.null( samples ) ) {
    if ( is.character( samples ) && length( samples ) == 1L )
      samples <- utils::read.csv( samples, stringsAsFactors = FALSE, check.names = FALSE )
    samples <- as.data.frame( samples, stringsAsFactors = FALSE )
    need <- c( "file", "particle", "af.profile" )
    if ( !all( need %in% names( samples ) ) )
      stop( "`samples` needs the columns ", paste( need, collapse = ", " ), ".", call. = FALSE )
    table <- .merge.sample.rows( table, samples )
  }

  if ( !is.null( af.assignment ) ) {
    af.assignment <- stats::setNames( vapply( af.assignment, as.character, character( 1 ), USE.NAMES = FALSE ),
                                      names( af.assignment ) )
    if ( is.null( names( af.assignment ) ) || all( names( af.assignment ) == "" ) ) {
      if ( length( af.assignment ) != 1L )
        stop( "An unnamed `af.assignment` must be one AF profile, used for every cell file.", call. = FALSE )
      table$af.profile[ table$particle == "cells" ] <- unname( af.assignment )
    } else {
      hit <- match( basename( names( af.assignment ) ), basename( table$file ) )
      if ( anyNA( hit ) )
        stop( "`af.assignment` names files that are not in `fcs.dir`: ",
              paste( names( af.assignment )[ is.na( hit ) ], collapse = ", " ), ".", call. = FALSE )
      table$af.profile[ hit ] <- unname( af.assignment )
    }
  }

  bad <- setdiff( unique( table$particle ), c( "cells", "beads" ) )
  if ( length( bad ) )
    stop( "`particle` must be \"cells\" or \"beads\", not: ", paste( bad, collapse = ", " ), ".", call. = FALSE )
  open <- table$particle == "cells" & table$af.profile %in% "auto"
  if ( any( open ) )
    stop( "These cell files have no AF profile: ", paste( basename( table$file[ open ] ), collapse = ", " ),
          ". The run will hold the profiles: ", paste( profiles, collapse = ", " ),
          ". Give each file its profile with `af.assignment` or `samples` (NA unmixes it without AF).",
          call. = FALSE )
  unknown <- setdiff( .af.profile.names( table$af.profile ), profiles )
  if ( length( unknown ) )
    stop( "`af.assignment` or `samples` name AF profiles the run will not hold: ", paste( unknown, collapse = ", " ),
          ". The run's profiles: ", paste( profiles, collapse = ", " ),
          " (add others with `unstained.samples`).", call. = FALSE )
  if ( correction == "none" ) table$correction.group <- NA_character_
  table$correction.group[ !nzchar( table$correction.group ) ] <- NA_character_
  unstained <- tolower( basename( table$file ) ) %in% tolower( basename( plan$path ) )
  table$correction.group[ unstained ] <- NA_character_
  if ( correction %in% c( "all", "folder" ) )
    table <- .assign.correction.groups( table, correction, files$path, files$folder,
                                        exclude = basename( table$file[ unstained ] ) )
  bare <- table$particle == "cells" & !is.na( table$correction.group ) & is.na( table$af.profile )
  if ( any( bare ) )
    stop( "Spectral Correction needs an AF profile for every cell sample. No AF profile assigned: ",
          paste( basename( table$file[ bare ] ), collapse = ", " ),
          ". Give each file its profile with `af.assignment` or `samples`, or take it out of its correction group.",
          call. = FALSE )
  table$folder <- files$folder
  table
}

# Spectral Correction of the sample table's correction groups, kept when its
# inputs are unchanged; the app's ticks (corrections_active.csv) applied on
# top. Skipped, with any corrections dropped, when no file has a group.
.run.correction <- function( state, model, sample.table, control.dir, control.def.file, asp, args, threads,
                             verbose ) {
  cols <- c( "file", "particle", "af.profile", "correction.group" )
  grouped <- sample.table[ sample.table$particle == "cells" & !is.na( sample.table$correction.group ), cols,
                           drop = FALSE ]
  fp <- .inputs.fingerprint( state$fingerprints[[ "prepare" ]], grouped, .files.info( grouped$file ),
                             .control.inputs( control.dir, control.def.file ), args = args,
                             settings = .sc.settings( args$settings ) )
  state$correction.fps <- list()
  if ( !nrow( grouped ) ) {
    .skip.stage( state, "correction", fp, "no correction group", verbose )
    if ( !is.null( model$corrections ) ) {
      model <- set.model.part( model, "corrections", NULL )
      .save.run.model( state, model )
    }
    return( model )
  }
  groups <- sort( unique( grouped$correction.group ) )
  model <- .run.stage(
    state, "correction", fp, reuse = model, verbose = verbose,
    present = !is.null( model$corrections ) && setequal( names( model$corrections$groups ), groups ),
    run = function() {
      m <- set.model.samples( model, sample.table[ , cols ] )
      do.call( set.model.corrections, .with.args(
        list( model = m, asp = asp, control.dir = control.dir, control.def.file = control.def.file,
              output.dir = file.path( state$dir, "spectral_correction" ), threads = threads, verbose = verbose ),
        args ) )
    } )
  model <- .apply.correction.active( model, file.path( state$dir, .RUN.ACTIVE.FILE ), verbose )
  .save.run.model( state, model )
  # each group's corrected rows as its files are unmixed with them
  state$correction.fps <- lapply( model$corrections$groups, function( g )
    .inputs.fingerprint( g$inputs, g$fitted, g$fluorophores ) )
  model
}

# The active flag of every corrected row: group, fluorophore, active.
.correction.active.table <- function( model ) {
  groups <- model$corrections$groups
  if ( !length( groups ) ) return( NULL )
  do.call( rbind, lapply( names( groups ), function( g ) {
    fl <- groups[[ g ]]$fluorophores
    if ( !nrow( fl ) ) return( NULL )
    data.frame( group = g, fluorophore = fl$fluorophore, active = fl$active, stringsAsFactors = FALSE )
  } ) )
}

# Ticks from a CSV (group, fluorophore, active) set on the model's corrected
# rows; rows the CSV does not list stay active.
.apply.correction.active <- function( model, path, verbose = TRUE ) {
  groups <- model$corrections$groups
  if ( !length( groups ) ) return( model )
  ticks <- if ( file.exists( path ) ) tryCatch( utils::read.csv( path, stringsAsFactors = FALSE ),
                                                error = function( e ) NULL ) else NULL
  for ( g in names( groups ) ) {
    fl <- groups[[ g ]]$fluorophores
    if ( !nrow( fl ) ) next
    active <- rep( TRUE, nrow( fl ) )
    if ( !is.null( ticks ) && all( c( "group", "fluorophore", "active" ) %in% names( ticks ) ) ) {
      hit <- match( paste( g, fl$fluorophore ), paste( ticks$group, ticks$fluorophore ) )
      active[ !is.na( hit ) ] <- as.logical( ticks$active[ hit[ !is.na( hit ) ] ] )
    }
    if ( verbose && any( !active ) )
      message( "\033[32m", "Spectral correction, ", g, ": not used: ", paste( fl$fluorophore[ !active ], collapse = ", " ), "\033[0m" )
    model$corrections$groups[[ g ]]$fluorophores$active <- active
  }
  model
}

.run.given.spectra <- function( spectra ) {
  if ( is.character( spectra ) && length( spectra ) == 1L ) {
    if ( !file.exists( spectra ) ) stop( "Spectra file not found: ", spectra, call. = FALSE )
    spectra <- read.spectra( basename( spectra ), spectra.dir = dirname( spectra ) )
  }
  if ( !is.matrix( spectra ) && !is.data.frame( spectra ) )
    stop( "`spectra` must be a matrix or the path of a spectra CSV.", call. = FALSE )
  .prepare.spectra( spectra )
}

# The correction group each sample file is unmixed with, by
# `correction.apply` (see run.autospectral()): NA for the base spectra.
.run.correction.membership <- function( table, groups, apply, unstained ) {
  own <- ifelse( table$correction.group %in% groups, table$correction.group, NA_character_ )
  g <- own
  by.folder <- is.na( g ) & table$folder %in% groups
  g[ by.folder ] <- table$folder[ by.folder ]
  if ( .SC.ALL.GROUP %in% groups ) g[ is.na( g ) ] <- .SC.ALL.GROUP
  use <- table$particle == "cells" & !tolower( basename( table$file ) ) %in% tolower( unstained ) &
    table$folder %in% apply
  ifelse( use, g, NA_character_ )
}

# Unmixes each sample file not yet unmixed with the same inputs, recording
# it in unmixed_files.csv once written. With `apply` (correction.apply),
# each file's correction group is the one .run.correction.membership() gives
# it, and only a change of a file's group unmixes it again. The markers are
# part of each file's fingerprint, so a changed marker name unmixes the files
# again to write it.
.run.unmix <- function( state, model, files, sample.table, asp, settings, threads, verbose, apply = NULL,
                        unstained = character( 0 ) ) {

  prepare.fp <- state$fingerprints[[ "prepare" ]]
  table <- sample.table[ , c( "file", "particle", "af.profile", "correction.group" ) ]
  applied <- !is.null( apply )
  if ( applied ) table$correction.group <- .run.correction.membership(
    sample.table, names( model$corrections$groups ), apply, unstained )
  file.fps <- vapply( seq_len( nrow( files ) ), function( i ) {
    group <- table$correction.group[ i ]
    corrections <- if ( is.na( group ) ) NULL else state$correction.fps[[ group ]]
    .inputs.fingerprint( prepare.fp, table[ i, -1L ], settings, .files.info( files$path[ i ] ), corrections,
                         model$markers )
  }, character( 1 ) )
  names( file.fps ) <- basename( files$path )
  done <- vapply( seq_len( nrow( files ) ), function( i ) {
    hit <- match( basename( files$path[ i ] ), state$files$file )
    !is.na( hit ) && state$files$status[ hit ] %in% c( "done", "reused" ) &&
      identical( state$files$fingerprint[ hit ], file.fps[[ i ]] ) &&
      !is.na( state$files$output[ hit ] ) && file.exists( state$files$output[ hit ] )
  }, logical( 1 ) )
  for ( key in basename( files$path )[ done ] ) .set.file.row( state, key, status = "reused" )

  # Files without every detector of the model cannot be unmixed with it.
  missing.detectors <- lapply( files$path, function( path ) {
    h <- readFCSheader( path )[[ 1 ]]
    setdiff( model$detectors, h[ grep( "^\\$P\\d+N$", names( h ) ) ] )
  } )
  unusable <- lengths( missing.detectors ) > 0L
  for ( i in which( unusable ) )
    .set.file.row( state, basename( files$path[ i ] ), folder = files$folder[ i ], status = "failed",
                   fingerprint = file.fps[[ i ]], output = NA_character_, events = NA_real_, seconds = NA_real_,
                   finished = .now.text(),
                   messages = paste0( "Not unmixed: the file lacks ", length( missing.detectors[[ i ]] ),
                                      " detector(s) of the model: ",
                                      paste( missing.detectors[[ i ]], collapse = ", " ), "." ) )

  .run.stage(
    state, "unmix", .inputs.fingerprint( file.fps ), verbose = verbose, present = all( done | unusable ),
    run = function() {
      model <- set.model.samples( model, table )
      corrected <- if ( applied ) !is.na( table$correction.group ) else
        vapply( table$file, function( f ) !is.na( .correction.group.of( model, f ) ), logical( 1 ) )
      if ( any( unusable ) )
        warning( "Not unmixed, lacking detectors of the model: ",
                 paste( basename( files$path[ unusable ] ), collapse = ", " ), ". See unmixed_files.csv.",
                 call. = FALSE )
      with.af <- table$file[ table$particle == "cells" & !is.na( table$af.profile ) & !done & !corrected &
                               !unusable ]
      if ( length( with.af ) ) {
        if ( verbose ) message( "\033[32m", "Fitting the AF priors of ", length( with.af ), " file(s)", "\033[0m" )
        model <- set.model.af.priors( model, asp, files = with.af, verbose = verbose )
      }
      if ( isTRUE( settings$af.shape.bend ) ) model <- .learn.combination.bends( model, asp, verbose )
      .save.run.model( state, model )

      for ( i in seq_len( nrow( files ) ) ) {
        key <- basename( files$path[ i ] )
        if ( done[ i ] || unusable[ i ] ) next
        out.dir <- file.path( state$dir, "unmixed", files$folder[ i ] )
        dir.create( out.dir, recursive = TRUE, showWarnings = FALSE )
        .set.file.row( state, key, folder = files$folder[ i ], status = "running", fingerprint = file.fps[[ i ]],
                       output = NA_character_, events = NA_real_, seconds = NA_real_, finished = NA_character_,
                       messages = NA_character_ )
        messages <- character( 0 )
        t0 <- Sys.time()
        out <- withCallingHandlers(
          do.call( unmix.fcs, .with.args(
            list( fcs.file = files$path[ i ], asp = asp, model = model, pipeline = "noise",
                  use.corrections = !applied || !is.na( table$correction.group[ i ] ),
                  af.shape.bend = settings$af.shape.bend, use.variants = settings$use.variants,
                  prior.lambda = settings$prior.lambda, output.dir = out.dir, threads = threads,
                  verbose = verbose ), settings$args ) ),
          warning = function( w ) messages <<- c( messages, conditionMessage( w ) ) )
        .set.file.row( state, key, status = "done", output = out,
                       events = as.numeric( readFCSheader( files$path[ i ], keyword = "$TOT" )[[ 1 ]] ),
                       seconds = round( as.numeric( difftime( Sys.time(), t0, units = "secs" ) ), 1 ),
                       finished = .now.text(),
                       messages = if ( length( messages ) ) paste( unique( messages ), collapse = " | " ) else
                         NA_character_ )
      }
      model
    } )
}
