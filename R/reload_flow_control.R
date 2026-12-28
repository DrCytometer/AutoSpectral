# reload_flow_control.r

#' @title Reload Flow Control Information
#'
#' @description
#' This function reloads essential information from control files to permit
#' rapid unmixing at a later date, without recalculating spectra or gates.
#'
#' @param control.dir file path to the single stained control FCS files
#' @param control.def.file csv file defining the single color control file
#' names, fluorophores they represent, marker names, peak channels and
#' gating requirements.
#' @param asp The AutoSpectral parameter list.
#' Prepare using `get.autospectral.param`
#'
#' @return A list containing the reloaded flow control information.
#'
#' @export

reload.flow.control <- function(
    control.dir,
    control.def.file,
    asp
  ) {

  # read control info
  control.table <- utils::read.csv(
    control.def.file,
    stringsAsFactors = FALSE,
    strip.white = TRUE
  )

  # trim white space, convert blanks to NAs
  control.table[] <- lapply( control.table, function( x ) {
    if ( is.character( x ) ) {
      x <- trimws( x )
      x[ x == "" ] <- NA
      x
    } else x
  } )

  if ( anyDuplicated( control.table$filename ) != 0 )
    stop( "duplicated filenames in fcs data", call. = FALSE )

  # derive and reorder spectral channels (shared with define.flow.control()
  # and get.spectra.automated() so CytoStellar suffix resolution, and any
  # future per-cytometer filtering, only needs to be maintained in one place)
  first.fcs <- file.path( control.dir, control.table$filename[ 1 ] )
  spectral.channel <- .derive.spectral.channels( first.fcs, asp )
  spectral.channel.n <- length( spectral.channel )

  # record and store voltages/gain (median across controls) and the
  # instrument identity for checks during unmixing
  header <- readFCSheader( file.path( control.dir, control.table$filename[ 1 ] ) )[[ 1 ]]

  spectral.voltages <- tryCatch(
    .median.control.voltages( control.dir, control.table$filename, spectral.channel, asp ),
    error = function( e ) {
      warning( "Failed to extract spectral voltages/gains: ", e$message,
               call. = FALSE )
      stats::setNames( rep( NA_character_, length( spectral.channel ) ), spectral.channel )
    }
  )

  # check voltage/gain consistency across all control files
  voltage.mismatches <- .check.control.voltages(
    control.dir, control.table$filename, spectral.channel, asp
  )

  if ( nrow( voltage.mismatches ) > 0 ) {
    warning( sprintf(
      "Detector voltage/gain settings differ by more than %g%% between single-stained controls for channel(s): %s. Unmixing may be inaccurate. If the unmixing looks wrong, spectral correction (`fix.my.unmix()`, applied with `set.model.corrections()`) can refine the spectra from the samples themselves.",
      100 * .voltage.tolerance( asp ),
      paste( unique( voltage.mismatches$channel ), collapse = ", " )
    ), call. = FALSE )
  }

  # get fluorophores and markers
  flow.fluorophore <- control.table$fluorophore
  flow.fluorophore[ is.na( flow.fluorophore ) ] <- "Negative"

  # unique per-control identifier; mirrors define.flow.control() so a
  # reloaded flow.control matches one built the normal way, even when
  # multiple controls were run for the same fluorophore
  control.table$sample <- .build.control.sample.names(
    flow.fluorophore, control.table$control.type, control.table$marker
  )

  flow.control.type <- control.table$control.type
  names( flow.control.type ) <- control.table$sample

  flow.antigen <- control.table$marker
  flow.channel <- control.table$channel

  # read scatter parameters
  flow.scatter.parameter <- read.scatter.parameter( asp )

  # set labels for time, scatter parameters and channels
  flow.scatter.and.channel <- c(
    asp$default.time.parameter, flow.scatter.parameter, flow.channel
    )
  flow.scatter.and.channel.spectral <- c(
    asp$default.time.parameter,
    flow.scatter.parameter,
    spectral.channel
  )

  flow.scatter.and.channel.label <- c(
    "Time", flow.scatter.parameter,
    ifelse(
      ! is.na( flow.antigen ),
      paste0( flow.antigen, " - ", flow.fluorophore ),
      flow.channel
    )
  )
  names( flow.scatter.and.channel.label ) <- flow.scatter.and.channel

  # make control info
  flow.control <- list(
    filename = control.table$filename,
    fluorophore = flow.fluorophore,
    control.type = flow.control.type,
    antigen = flow.antigen,
    channel = flow.channel,
    expr.data.max = asp$expr.data.max,
    expr.data.min = asp$expr.data.min,
    spectral.channel = spectral.channel,
    voltages = spectral.voltages,
    cytometer.model = unname( header[ "$CYT" ] ),
    cytometer.serial = unname( header[ "$CYTSN" ] ),
    sample = control.table$sample,
    scatter.and.channel.label = flow.scatter.and.channel.label,
    scatter.and.channel.spectral = flow.scatter.and.channel.spectral,
    scatter.parameter = flow.scatter.parameter
  )

  return( flow.control )

}
