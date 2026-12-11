# run_stages.R
#
# Checkpoints of prepare.unmixing() and run.autospectral(). A run keeps, in
# its output folder, a stage table (stages.csv) and the model as it stands
# after the last finished stage (autospectral_model.rds). Each stage has a
# fingerprint of everything it is built from; a stage whose fingerprint
# matches a finished row, and whose result is still in the model, is reused
# rather than built again.

.STAGE.COLUMNS <- c( "stage", "status", "fingerprint", "seconds", "started", "finished", "messages" )
.RUN.MODEL.FILE <- "autospectral_model.rds"
.RUN.STAGE.FILE <- "stages.csv"
.RUN.FILES.FILE <- "unmixed_files.csv"
.FILE.COLUMNS <- c( "file", "folder", "output", "status", "fingerprint", "events", "seconds", "finished",
                    "messages" )

# Output folders of the AutoSpectral parameter list, with their standard names.
.RUN.OUTPUT.DIRS <- c(
  figure.scatter.dir.base       = "figure_scatter",
  figure.gate.dir               = "figure_gate",
  figure.af.dir                 = "figure_autofluorescence",
  figure.clean.control.dir      = "figure_clean_controls",
  figure.spectral.ribbon.dir    = "figure_spectral_ribbon",
  figure.spectra.dir            = "figure_spectra",
  figure.similarity.heatmap.dir = "figure_similarity_heatmap",
  table.spectra.dir             = "table_spectra",
  variant.dir                   = "figure_spectral_variants",
  unmixed.fcs.dir               = "unmixed",
  fix.unmixing.dir              = "figure_fix_my_unmix"
)


#' @title Read the Status of an AutoSpectral Run
#'
#' @description
#' Reads the stage table and the table of unmixed files that
#' `prepare.unmixing()` and `run.autospectral()` keep in their output folder.
#' The tables are written after every stage and every file, so they can be
#' read while a run is going on, for example from another R session.
#'
#' Stage status: `"running"` (started; a run that was killed leaves this),
#' `"done"` (built in the call that wrote the row), `"reused"` (its inputs
#' were unchanged, so the earlier result was kept), `"skipped"` (not wanted,
#' e.g. variant terms with `variants = FALSE`), `"failed"` (stopped with an
#' error; `messages` holds it) and `"stopped"` (interrupted).
#'
#' @param output.dir Character, the run's output folder.
#'
#' @return A list: `stages` (data frame: `stage`, `status`, `fingerprint`,
#'   `seconds`, `started`, `finished`, `messages`), `files` (data frame, one
#'   row per sample file: `file`, `folder`, `output`, `status`,
#'   `fingerprint`, `events`, `seconds`, `finished`, `messages`; `NULL`
#'   before the unmixing starts) and `model` (path of the saved model, `NA`
#'   when none has been saved yet).
#'
#' @seealso [run.autospectral()], [prepare.unmixing()]
#'
#' @export

read.run.status <- function( output.dir ) {
  if ( !dir.exists( output.dir ) ) stop( "No such folder: ", output.dir, call. = FALSE )
  stage.path <- file.path( output.dir, .RUN.STAGE.FILE )
  files.path <- file.path( output.dir, .RUN.FILES.FILE )
  model.path <- file.path( output.dir, .RUN.MODEL.FILE )
  list(
    stages = if ( file.exists( stage.path ) ) .read.run.table( stage.path, .STAGE.COLUMNS ) else
      .empty.run.table( .STAGE.COLUMNS ),
    files  = if ( file.exists( files.path ) ) .read.run.table( files.path, .FILE.COLUMNS ) else NULL,
    model  = if ( file.exists( model.path ) ) normalizePath( model.path ) else NA_character_
  )
}


# ---------------------------------------------------------------------------
# Run state
# ---------------------------------------------------------------------------

# The state of a run in its output folder: the folder, the stage and file
# tables as they stand on disk, and the model file.
.open.run <- function( output.dir ) {
  dir.create( output.dir, recursive = TRUE, showWarnings = FALSE )
  state <- new.env( parent = emptyenv() )
  state$dir <- normalizePath( output.dir )
  status <- read.run.status( state$dir )
  state$stages <- status$stages
  state$files <- if ( is.null( status$files ) ) .empty.run.table( .FILE.COLUMNS ) else status$files
  state$model.path <- file.path( state$dir, .RUN.MODEL.FILE )
  state$fingerprints <- list()
  state
}

.empty.run.table <- function( columns ) {
  out <- as.data.frame( stats::setNames( replicate( length( columns ), character( 0 ), simplify = FALSE ),
                                         columns ), stringsAsFactors = FALSE )
  for ( nm in intersect( c( "seconds", "events" ), columns ) ) out[[ nm ]] <- numeric( 0 )
  out
}

# ---------------------------------------------------------------------------
# Run lock: one run at a time in an output folder
# ---------------------------------------------------------------------------

.RUN.LOCK.FILE <- "run.lock"

# Whether a process with this id is running on this computer.
.pid.alive <- function( pid ) {
  pid <- suppressWarnings( as.integer( pid ) )
  if ( is.na( pid ) || pid <= 0L ) return( FALSE )
  if ( .Platform$OS.type == "windows" ) {
    out <- tryCatch( system2( "tasklist", c( "/FI", shQuote( paste( "PID eq", pid ) ), "/NH", "/FO", "CSV" ),
                              stdout = TRUE, stderr = FALSE ),
                     error = function( e ) character( 0 ), warning = function( w ) character( 0 ) )
    return( any( grepl( paste0( "\"", pid, "\"" ), out, fixed = TRUE ) ) )
  }
  isTRUE( tools::pskill( pid, signal = 0L ) )
}

# The run lock of an output folder: NULL when there is none, otherwise
# list( pid, host, started, alive, path ). `alive` is NA when the lock was
# written on another computer, whose processes cannot be checked from here.
.run.lock.info <- function( output.dir ) {
  path <- file.path( output.dir, .RUN.LOCK.FILE )
  if ( !file.exists( path ) ) return( NULL )
  x <- tryCatch( utils::read.csv( path, stringsAsFactors = FALSE ), error = function( e ) NULL )
  if ( is.null( x ) || !nrow( x ) || !all( c( "pid", "host", "started" ) %in% names( x ) ) )
    return( list( pid = NA_integer_, host = NA_character_, started = NA_character_, alive = FALSE, path = path ) )
  same.host <- identical( as.character( x$host[ 1 ] ), Sys.info()[[ "nodename" ]] )
  list( pid = as.integer( x$pid[ 1 ] ), host = as.character( x$host[ 1 ] ), started = as.character( x$started[ 1 ] ),
        alive = if ( same.host ) .pid.alive( x$pid[ 1 ] ) else NA, path = path )
}

# Takes the folder's run lock for this R process. Stops when another live
# process holds it; a lock whose process has ended is replaced.
.acquire.run.lock <- function( output.dir ) {
  info <- .run.lock.info( output.dir )
  own <- !is.null( info ) && identical( info$pid, Sys.getpid() ) && identical( info$host, Sys.info()[[ "nodename" ]] )
  if ( !is.null( info ) && !own ) {
    if ( isTRUE( info$alive ) )
      stop( "A run is going on in this folder (process ", info$pid, ", started ", info$started, "). ",
            "Wait for it to end, or stop it, before starting another.", call. = FALSE )
    if ( is.na( info$alive ) )
      stop( "This folder is locked by a run started on ", info$host, " at ", info$started, ". ",
            "If no run is going on there, delete ", info$path, " and start again.", call. = FALSE )
  }
  utils::write.csv( data.frame( pid = Sys.getpid(), host = Sys.info()[[ "nodename" ]],
                                started = format( Sys.time(), "%Y-%m-%d %H:%M:%S" ), stringsAsFactors = FALSE ),
                    file.path( output.dir, .RUN.LOCK.FILE ), row.names = FALSE )
  invisible( TRUE )
}

# Removes the folder's run lock when this R process holds it.
.release.run.lock <- function( output.dir ) {
  info <- .run.lock.info( output.dir )
  if ( !is.null( info ) && identical( info$pid, Sys.getpid() ) && identical( info$host, Sys.info()[[ "nodename" ]] ) )
    unlink( info$path )
  invisible( TRUE )
}

.read.run.table <- function( path, columns ) {
  tab <- utils::read.csv( path, colClasses = "character", na.strings = "NA", check.names = FALSE )
  for ( nm in setdiff( columns, names( tab ) ) ) tab[[ nm ]] <- NA_character_
  tab <- tab[ , columns, drop = FALSE ]
  for ( nm in intersect( c( "seconds", "events" ), columns ) ) tab[[ nm ]] <- suppressWarnings( as.numeric( tab[[ nm ]] ) )
  tab
}

# Written to a temporary file first and then renamed, so a reader never sees
# a half-written table.
.write.run.table <- function( tab, path ) {
  tmp <- paste0( path, ".tmp" )
  utils::write.csv( tab, tmp, row.names = FALSE )
  if ( !file.rename( tmp, path ) ) {
    file.copy( tmp, path, overwrite = TRUE )
    unlink( tmp )
  }
  invisible( path )
}

.set.stage <- function( state, stage, ... ) {
  values <- list( ... )
  hit <- match( stage, state$stages$stage )
  if ( is.na( hit ) ) {
    row <- .empty.run.table( .STAGE.COLUMNS )[ NA_integer_, , drop = FALSE ]
    row$stage <- stage
    state$stages <- rbind( state$stages, row )
    hit <- nrow( state$stages )
  }
  for ( nm in names( values ) ) state$stages[ hit, nm ] <- values[[ nm ]]
  rownames( state$stages ) <- NULL
  .write.run.table( state$stages, file.path( state$dir, .RUN.STAGE.FILE ) )
}

.set.file.row <- function( state, file, ... ) {
  values <- list( ... )
  hit <- match( file, state$files$file )
  if ( is.na( hit ) ) {
    row <- .empty.run.table( .FILE.COLUMNS )[ NA_integer_, , drop = FALSE ]
    row$file <- file
    state$files <- rbind( state$files, row )
    hit <- nrow( state$files )
  }
  for ( nm in names( values ) ) state$files[ hit, nm ] <- values[[ nm ]]
  rownames( state$files ) <- NULL
  .write.run.table( state$files, file.path( state$dir, .RUN.FILES.FILE ) )
}

.stage.finished <- function( state, stage, fingerprint ) {
  hit <- match( stage, state$stages$stage )
  !is.na( hit ) && state$stages$status[ hit ] %in% c( "done", "reused", "skipped" ) &&
    identical( state$stages$fingerprint[ hit ], fingerprint )
}

.now.text <- function() format( Sys.time(), "%Y-%m-%d %H:%M:%S" )

.save.run.model <- function( state, model ) {
  tmp <- paste0( state$model.path, ".tmp" )
  saveRDS( model, tmp )
  if ( !file.rename( tmp, state$model.path ) ) {
    file.copy( tmp, state$model.path, overwrite = TRUE )
    unlink( tmp )
  }
  invisible( state$model.path )
}

# The run's saved model when it holds `spectra`, else a new model.
.load.run.model <- function( state, spectra, asp, verbose ) {
  fresh <- autospectral.model( spectra, asp )
  if ( !file.exists( state$model.path ) ) return( fresh )
  model <- tryCatch( readRDS( state$model.path ), error = function( e ) NULL )
  if ( !inherits( model, "autospectral.model" ) ) {
    warning( "The saved model in ", state$dir, " could not be read; starting a new one.", call. = FALSE )
    return( fresh )
  }
  if ( !identical( model$fingerprint$spectra, fresh$fingerprint$spectra ) ) {
    if ( verbose ) message( "\033[32m", "The saved model was built with other spectra; starting a new one.", "\033[0m" )
    return( fresh )
  }
  model
}


# ---------------------------------------------------------------------------
# Running a stage
# ---------------------------------------------------------------------------

# Runs one stage. Reused (run() not called, `reuse` returned) when the stage
# table has a finished row with the same fingerprint and `present` is TRUE.
# Otherwise run() is called; warnings are recorded in the stage's messages,
# an error marks the stage "failed" and is raised again, an interrupt marks
# it "stopped". A model returned by run() is saved after the stage.
.run.stage <- function( state, stage, fingerprint, run, reuse = NULL, present = TRUE, verbose = TRUE ) {

  state$fingerprints[[ stage ]] <- fingerprint
  if ( isTRUE( present ) && .stage.finished( state, stage, fingerprint ) ) {
    hit <- match( stage, state$stages$stage )
    if ( state$stages$status[ hit ] != "skipped" ) .set.stage( state, stage, status = "reused" )
    if ( verbose ) message( "\033[34m", "Stage ", stage, ": inputs unchanged, kept", "\033[0m" )
    return( reuse )
  }

  if ( verbose ) message( "\033[34m", "Stage ", stage, "\033[0m" )
  .set.stage( state, stage, status = "running", fingerprint = fingerprint, seconds = NA_real_,
              started = .now.text(), finished = NA_character_, messages = NA_character_ )
  messages <- character( 0 )
  t0 <- Sys.time()
  elapsed <- function() round( as.numeric( difftime( Sys.time(), t0, units = "secs" ) ), 1 )
  joined <- function() if ( length( messages ) ) paste( unique( messages ), collapse = " | " ) else NA_character_

  value <- withCallingHandlers(
    tryCatch( run(),
              error = function( e ) {
                messages <<- c( messages, conditionMessage( e ) )
                .set.stage( state, stage, status = "failed", seconds = elapsed(), finished = .now.text(),
                            messages = joined() )
                stop( "Stage ", stage, " failed: ", conditionMessage( e ), call. = FALSE )
              },
              interrupt = function( i ) {
                .set.stage( state, stage, status = "stopped", seconds = elapsed(), finished = .now.text(),
                            messages = joined() )
                stop( "Stage ", stage, " was interrupted.", call. = FALSE )
              } ),
    warning = function( w ) messages <<- c( messages, conditionMessage( w ) ) )

  if ( inherits( value, "autospectral.model" ) ) .save.run.model( state, value )
  .set.stage( state, stage, status = "done", seconds = elapsed(), finished = .now.text(), messages = joined() )
  value
}

# Records a stage that is not wanted in this run.
.skip.stage <- function( state, stage, fingerprint, reason, verbose = TRUE ) {
  state$fingerprints[[ stage ]] <- fingerprint
  if ( verbose ) message( "\033[34m", "Stage ", stage, ": skipped (", reason, ")", "\033[0m" )
  .set.stage( state, stage, status = "skipped", fingerprint = fingerprint, seconds = 0,
              started = .now.text(), finished = .now.text(), messages = reason )
}

# Ends the run after `stage` when it is the stage the caller asked to stop
# after.
.check.stop.after <- function( stage, stop.after ) {
  if ( !is.null( stop.after ) && identical( stage, stop.after ) )
    signalCondition( structure( class = c( "autospectral.stop.after", "condition" ),
                                list( message = paste( "Stopped after stage", stage ), call = NULL ) ) )
  invisible( NULL )
}


# ---------------------------------------------------------------------------
# Fingerprints of inputs
# ---------------------------------------------------------------------------

.inputs.fingerprint <- function( ... ) .object.fingerprint( list( ... ) )

# Name, size and modification time of files (missing files give NA).
.files.info <- function( paths ) {
  paths <- as.character( paths )
  if ( !length( paths ) ) return( NULL )
  info <- file.info( paths )
  data.frame( file = basename( paths ), size = info$size,
              mtime = format( info$mtime, "%Y-%m-%d %H:%M:%OS3" ), stringsAsFactors = FALSE )
}

# The control file's text and the files it names in control.dir.
# The marker of each fluorophore in a control file, named by fluorophore;
# rows without a marker are left out.
.control.file.markers <- function( control.def.file ) {
  tab <- utils::read.csv( control.def.file, stringsAsFactors = FALSE, colClasses = "character", strip.white = TRUE )
  if ( !all( c( "fluorophore", "marker" ) %in% names( tab ) ) ) return( NULL )
  keep <- !is.na( tab$marker ) & nzchar( tab$marker ) & !is.na( tab$fluorophore ) & nzchar( tab$fluorophore ) &
    !duplicated( tab$fluorophore )
  if ( !any( keep ) ) return( NULL )
  stats::setNames( tab$marker[ keep ], tab$fluorophore[ keep ] )
}

# The model with the control file's markers, saved when they changed.
.set.run.markers <- function( state, model, control.def.file ) {
  markers <- .control.file.markers( control.def.file )
  if ( identical( model$markers, markers ) ) return( model )
  model$markers <- markers
  .save.run.model( state, model )
  model
}

.control.inputs <- function( control.dir, control.def.file ) {
  tab <- utils::read.csv( control.def.file, stringsAsFactors = FALSE, strip.white = TRUE )
  files <- unique( tab$filename[ !is.na( tab$filename ) & nzchar( tab$filename ) ] )
  list( control.file = .file.fingerprint( control.def.file ),
        files = .files.info( file.path( control.dir, files ) ) )
}

# What every stage depends on: the spectra, the cytometer's ceiling and
# scatter channels, the seed and the package version.
.base.inputs <- function( spectra, asp ) {
  list( spectra   = if ( is.null( spectra ) ) NULL else .spectra.fingerprint( spectra ),
        cytometer = asp$cytometer,
        ceiling   = asp$expr.data.max,
        scatter   = asp$default.scatter.parameter,
        seed      = asp$bird.seed,
        version   = as.character( utils::packageVersion( "AutoSpectral" ) ) )
}

# The AutoSpectral parameter list with every output folder inside output.dir
# (folders given as absolute paths are kept), so figures and tables written
# by the steps land in the run's folder rather than the working directory.
.run.asp <- function( asp, output.dir ) {
  for ( nm in names( .RUN.OUTPUT.DIRS ) ) {
    d <- asp[[ nm ]]
    if ( is.null( d ) || !nzchar( d ) ) d <- .RUN.OUTPUT.DIRS[[ nm ]]
    if ( !grepl( "^(/|~|[A-Za-z]:[/\\\\]|\\\\\\\\)", d ) ) d <- file.path( output.dir, sub( "^\\./", "", d ) )
    asp[[ nm ]] <- d
  }
  asp
}

# Function arguments: the defaults, with the user's list on top.
.with.args <- function( defaults, user ) {
  if ( is.null( user ) || !length( user ) ) return( defaults )
  if ( is.null( names( user ) ) || any( names( user ) == "" ) )
    stop( "Argument lists such as `spread.args` must be named.", call. = FALSE )
  utils::modifyList( defaults, user )
}
