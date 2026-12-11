# check_channels.r

## Determine which acquisition suffix (-A or -H) is actually present for a
## CytoStellar file, given the bare detector names from cytometer_database.csv
## and the channel names actually seen (either raw FCS colnames, or a
## spectral.channels vector that already carries one consistent suffix).
## Prefers "-A" when both are present. Used by check.channels(),
## .derive.spectral.channels(), and create.control.file().
##
## @keywords internal
.resolve.cytostellar.suffix <- function( channels.present, base.detectors ) {
  has.a <- any( paste0( base.detectors, "-A" ) %in% channels.present )
  has.h <- any( paste0( base.detectors, "-H" ) %in% channels.present )

  if ( !has.a && !has.h )
    stop(
      "No recognized CytoStellar spectral channels (-A or -H) found. ",
      "Check that cytometer_database.csv$CytoStellar matches this FCS file's parameters.",
      call. = FALSE
    )

  if ( has.a ) "-A" else "-H"
}


#' @title Check Channels
#'
#' @description
#' A helper function to reorganize the spectral channels in a nice order for
#' plotting. Puts them in excitation/emission order.
#'
#' @param spectral.channels Vector of initial spectral channel names.
#' @param asp The AutoSpectral parameter list. Generate using
#' `get.autospectral.param`
#'
#' @return Returns the vector of spectral channels re-organized in excitation-
#' emission order. That is, narrowest to longest excitation laser, wtih narrowest
#' to longest emission wavelength inside each laser group.
#'
#' @export

check.channels <- function( spectral.channels, asp ) {

  # check for `FJ-Comp`
  fj.comp <- grepl( "FJ-Comp", spectral.channels, ignore.case = TRUE )

  if ( any( fj.comp ) )
    warning(
      paste(
        "'FJ-Comp' channels have been detected as the `spectral.channels`.",
        "Take care when using FlowJo as it may corrupt FCS files.",
        "This may cause errors in reading FCS files or unmixing due to channel mismatches."
      )
    )

  # check for `Comp-`
  fj.comp <- grepl( "comp-", spectral.channels, ignore.case = TRUE )

  if ( any( fj.comp ) )
    warning(
      paste(
        "'Comp-' channels have been detected as the `spectral.channels`.",
        "Take care when using FlowJo as it may corrupt FCS files.",
        "This may cause errors in reading FCS files or unmixing due to channel mismatches."
      )
    )

  # match against reference channels for this cytometer
  database.path <- system.file(
    "extdata", "cytometer_database.csv",
    package = "AutoSpectral"
  )

  cytometers <- utils::read.csv( database.path )

  if ( asp$cytometer == "Aurora" ) {
    detectors <- cytometers$Aurora
    if ( asp$cytometer.version == "NL" ) {
      detectors <- cytometers$NorthernLights
    } else {
      detectors <- cytometers$Aurora
    }
  } else if ( asp$cytometer == "ID7000" ) {
    # some ID7000 instruments write different laser labels into the channel
    # names (e.g. "DUVCH12-A" for "320CH12-A"); see the ID7000_alt column of
    # cytometer_database.csv
    detectors <- .align.id7000.channels( cytometers$ID7000, spectral.channels )
  } else if ( grepl( "Discover", asp$cytometer ) ) {
    detectors <- cytometers$Discover
  } else if ( asp$cytometer == "Opteon" ) {
    detectors <- cytometers$Opteon
  } else if ( asp$cytometer == "Mosaic" ) {
    detectors <- cytometers$Mosaic
  } else if ( asp$cytometer == "Xenith" ) {
    detectors <- cytometers$Xenith
  } else if ( asp$cytometer == "Bigfoot" ) {
    detectors <- cytometers$Bigfoot
  } else if ( asp$cytometer == "Symphony" ) {
    detectors <- cytometers$A5SE
  } else if ( asp$cytometer == "CytoStellar" ) {
    base.detectors <- cytometers$CytoStellar
    base.detectors <- base.detectors[ !is.na( base.detectors ) & base.detectors != "" ]
    suffix <- .resolve.cytostellar.suffix( spectral.channels, base.detectors )
    detectors <- paste0( base.detectors, suffix )
  } else {
    stop( "Unsupported cytometer" )
  }

  # re-arrange in excitation/emission order
  common.channels    <- intersect( detectors, spectral.channels )
  remaining.channels <- setdiff( spectral.channels, detectors )

  # Some cytometers can record more than one acquisition suffix per spectral
  # detector (e.g. "UV1-A" and "UV1-H" for the same detector). detectors only
  # ever lists the one suffix this package uses for a given instrument, so a
  # same-detector duplicate under a different suffix would previously fall
  # through to "extra.channels" and get silently kept. Drop those redundant
  # duplicates here; only channels with no matching detector base at all
  # (genuinely unknown/custom parameters) are retained as extras.
  detector.base  <- unique( sub( "-[AHW]$", "", detectors ) )
  remaining.base <- sub( "-[AHW]$", "", remaining.channels )

  is.duplicate.suffix <- remaining.base %in% detector.base
  extra.channels       <- remaining.channels[ !is.duplicate.suffix ]

  if ( any( is.duplicate.suffix ) )
    warning(
      sprintf(
        "Ignoring %d redundant acquisition-suffix channel(s) not used for this cytometer: %s",
        sum( is.duplicate.suffix ),
        paste( remaining.channels[ is.duplicate.suffix ], collapse = ", " )
      ),
      call. = FALSE
    )

  spectral.channels <- c( common.channels, extra.channels )

  return( spectral.channels )
}

#' @title Spectral Voltage/Gain Keyword Suffix
#' @description
#' Internal helper. Determines which FCS keyword suffix ($PnV, $PnG, or
#' $PnR) should be compared as the "voltage" for a given cytometer.
#' - Mosaic uses $PnG (gain) instead of $PnV.
#' - ID7000 has no per-channel PMT voltage.
#' - All other supported cytometers use $PnV.
#' @param asp The AutoSpectral parameter list; `asp$cytometer` is used.
#' @param header Parsed FCS header/keyword list for the file being checked.
#' @keywords internal
.spectral.voltage.suffix <- function( asp, header ) {
  if ( grepl( "ID7000", asp$cytometer, ignore.case = TRUE ) ) return( NA_character_ )
  if ( grepl( "Mosaic", asp$cytometer, ignore.case = TRUE ) ) return( "G" )
  "V"
}

#' @title Extract Spectral Voltages/Gains
#' @description
#' Internal helper. Given an FCS header and a keyword suffix from
#' `.spectral.voltage.suffix()`, extracts the voltage/gain value for each
#' named spectral channel (matched by channel name, not position).
#' @param header Parsed FCS header/keyword list for the file being checked.
#' @param spectral.channel Character vector of spectral detector/channel names.
#' @param suffix Character keyword suffix (`"V"`, `"G"`, or `"R"`) from
#' `.spectral.voltage.suffix()`.
#' @keywords internal
.extract.spectral.voltages <- function( header, spectral.channel, suffix ) {
  if ( is.na( suffix ) ) {
    return( stats::setNames(
      rep( NA_character_, length( spectral.channel ) ), spectral.channel
    ) )
  }
  p.names <- unlist( header[ grep( "^\\$P\\d+N$", names( header ) ) ] )
  stats::setNames(
    vapply( spectral.channel, function( ch ) {
      p.idx.key <- names( p.names )[ which( p.names == ch ) ]
      if ( length( p.idx.key ) == 0 ) return( NA_character_ )
      n <- gsub( "[^0-9]", "", p.idx.key )
      val <- header[[ paste0( "$P", n, suffix ) ]]
      if ( is.null( val ) ) NA_character_ else as.character( val )
    }, character( 1 ) ),
    spectral.channel
  )
}

#' @title Voltage/Gain Tolerance
#' @description
#' Internal helper. Returns the largest relative detector voltage/gain
#' difference accepted between files, `asp$voltage.tolerance`, falling back to
#' 0.02 for parameter lists created before that setting existed.
#' @param asp The AutoSpectral parameter list.
#' @keywords internal
.voltage.tolerance <- function( asp ) {
  if ( is.null( asp$voltage.tolerance ) ) 0.02 else asp$voltage.tolerance
}

#' @title Flag Voltage/Gain Differences Beyond Tolerance
#' @description
#' Internal helper. Compares reference and current detector voltage/gain
#' values channel by channel and flags those whose relative difference,
#' |current - reference| / reference, exceeds `.voltage.tolerance( asp )`.
#' Daily instrument QC nudges detector settings to keep
#' signal constant, so small differences are expected and not flagged.
#' Values that cannot be read as numbers are flagged whenever they are not
#' identical; a value present in one file but missing in the other is
#' always flagged.
#' @param ref.voltages Character or numeric vector of reference values.
#' @param curr.voltages Character or numeric vector of current values, in the
#' same channel order as `ref.voltages`.
#' @param asp The AutoSpectral parameter list.
#' @return A list with `mismatch` (logical, one per channel) and
#' `percent.change` (numeric relative difference in percent, `NA` where not
#' numeric).
#' @keywords internal
.voltage.mismatch <- function( ref.voltages, curr.voltages, asp ) {
  tolerance <- .voltage.tolerance( asp )

  ref.num  <- suppressWarnings( as.numeric( ref.voltages ) )
  curr.num <- suppressWarnings( as.numeric( curr.voltages ) )

  percent.change <- ( curr.num - ref.num ) / ref.num * 100
  numeric.ok <- !is.na( ref.num ) & !is.na( curr.num ) & ref.num != 0

  mismatch <- ifelse(
    numeric.ok,
    abs( percent.change ) > tolerance * 100,
    !mapply( identical, as.character( ref.voltages ), as.character( curr.voltages ) )
  )
  percent.change[ !numeric.ok ] <- NA_real_

  list( mismatch = unname( mismatch ), percent.change = unname( percent.change ) )
}

#' @title Median Control Voltages/Gains
#' @description
#' Internal helper. Reads the detector voltage/gain of each spectral channel
#' from every single-stained control file and returns the per-channel median.
#' Controls are often acquired over more than one day, each with its own small
#' daily-QC adjustment, so the median is a steadier reference than any single
#' file. Channels whose values cannot be read as numbers keep the value from
#' the first file; all values are `NA` when the cytometer exposes no usable
#' voltage/gain keyword.
#' @param control.dir File path to the single-stained control FCS files.
#' @param filenames Character vector of filenames for the FCS files.
#' @param spectral.channel Character vector of spectral detector/channel names.
#' @param asp The AutoSpectral parameter list.
#' @return Named character vector of reference voltages/gains, one per
#' spectral channel.
#' @keywords internal
.median.control.voltages <- function( control.dir, filenames, spectral.channel, asp ) {
  headers <- lapply( filenames, function( f ) {
    readFCSheader( file.path( control.dir, f ) )[[ 1 ]]
  } )
  suffix <- .spectral.voltage.suffix( asp, headers[[ 1 ]] )

  voltages <- matrix(
    vapply( headers, function( h ) {
      .extract.spectral.voltages( h, spectral.channel, suffix )
    }, character( length( spectral.channel ) ) ),
    nrow = length( spectral.channel )
  )
  voltages.num <- matrix(
    suppressWarnings( as.numeric( voltages ) ), nrow = nrow( voltages )
  )

  reference <- voltages[ , 1 ]
  medians <- apply( voltages.num, 1, function( v ) {
    if ( all( is.na( v ) ) ) NA_real_ else stats::median( v, na.rm = TRUE )
  } )
  reference[ !is.na( medians ) ] <- as.character( medians[ !is.na( medians ) ] )

  stats::setNames( reference, spectral.channel )
}

#' @title Check Control Voltage Consistency
#' @description
#' Internal helper. Compares detector voltage/gain settings for each spectral
#' channel across a set of single-stained control FCS files. Each file is
#' compared, channel by channel, with the per-channel median of all files
#' (`.median.control.voltages()`). Differences within `asp$voltage.tolerance` (daily QC
#' drift) are accepted. Returns a data frame of mismatches (zero rows if
#' everything is consistent, or if the cytometer/file exposes no usable
#' voltage/gain keyword).
#' @param control.dir File path to the single-stained control FCS files.
#' @param filenames Character vector of filenames for the FCS files.
#' @param spectral.channel Character vector of spectral detector/channel names.
#' @param asp The AutoSpectral parameter list
#' @keywords internal
.check.control.voltages <- function( control.dir, filenames, spectral.channel, asp ) {

  empty <- data.frame(
    file = character(), channel = character(),
    ref.voltage = character(), current.voltage = character(),
    percent.change = numeric(),
    stringsAsFactors = FALSE
  )

  if ( length( filenames ) < 2 ) return( empty )

  ref.header <- readFCSheader( file.path( control.dir, filenames[ 1 ] ) )[[ 1 ]]
  suffix     <- .spectral.voltage.suffix( asp, ref.header )

  # no usable voltage/gain keyword for this cytometer/file -> nothing to check
  if ( is.na( suffix ) ) return( empty )

  ref.voltages <- .median.control.voltages( control.dir, filenames, spectral.channel, asp )

  mismatches <- list()

  for ( f in filenames ) {
    curr.header   <- readFCSheader( file.path( control.dir, f ) )[[ 1 ]]
    curr.voltages <- .extract.spectral.voltages( curr.header, spectral.channel, suffix )

    comparison <- .voltage.mismatch( ref.voltages, curr.voltages, asp )
    diff.idx   <- which( comparison$mismatch )

    if ( length( diff.idx ) > 0 ) {
      mismatches[[ length( mismatches ) + 1 ]] <- data.frame(
        file            = f,
        channel         = spectral.channel[ diff.idx ],
        ref.voltage     = ref.voltages[ diff.idx ],
        current.voltage = curr.voltages[ diff.idx ],
        percent.change  = comparison$percent.change[ diff.idx ],
        stringsAsFactors = FALSE
      )
    }
  }

  if ( length( mismatches ) == 0 ) return( empty )
  do.call( rbind, mismatches )
}
