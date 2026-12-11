# check_control_file.r

#' @title Check Control File
#' @description
#' Attempts to find potential failure points and input errors in the control file
#' `control.def.file` used to define the single-stained control setup for
#' AutoSpectral.
#'
#' @param control.dir File path to the single-stained control FCS files.
#' @param control.def.file CSV file defining the single-color control file names,
#' fluorophores they represent, marker names, peak channels, and gating requirements.
#' @param asp The AutoSpectral parameter list defined
#' using `get.autospectral.param`.
#' @param strict Logical. Controls whether the function triggers a break or
#' continues and outputs a list of errors. Default is `FALSE`.
#' @param min.event.warning The number of events in the entire FCS file that will
#' trigger a warning if not met. Default is `5000`.
#' @param min.event.error The number of events in the entire FCS file that will
#' trigger an error if not met. Default is `1000`.
#' @param legacy Logical. If `FALSE`, gating-related columns will not be created
#' and the control file will be suitable only for the new automated spectral
#' extraction pipeline using `get.spectra.automated()`. To use the version 1
#' "legacy" pipeline for the extraction of fluorophore spectra, using gating and
#' `define.flow.control()`, set `legacy=TRUE`.
#' @param allow.duplicate.controls Logical, default `FALSE`. Passed through to
#' `validate.control.file()`. Set `TRUE` to permit multiple controls for the
#' same fluorophore (diagnostic/QC use only).
#' @param verbose Logical. Whether to print progress messages. Default
#'   \code{TRUE}.
#'
#' @return A data frame of errors and warnings intended to help the user fix
#' problems with the `control.def.file` (columns `severity`, `rule`,
#' `filename`, `column`, `message`); with no rows when there are none. With
#' `strict = TRUE`, errors stop instead.
#'
#' @export

check.control.file <- function(
    control.dir,
    control.def.file,
    asp,
    strict = FALSE,
    min.event.warning = 5000,
    min.event.error = 1000,
    legacy = FALSE,
    allow.duplicate.controls = FALSE,
    verbose = TRUE
) {

  issues <- validate.control.file(
    control.dir,
    control.def.file,
    asp,
    min.event.warning,
    min.event.error,
    legacy = legacy,
    allow.duplicate.controls = allow.duplicate.controls
  )

  # In automated mode, demote missing_channel from error to warning
  # (validate.control.file now always issues a warning; this is a safeguard
  # in case legacy = TRUE is used and someone has empty channels)
  if ( legacy && any( issues$rule == "missing_channel" ) ) {
    issues$severity[ issues$rule == "missing_channel" ] <- "error"
  }

  if ( nrow( issues ) == 0 ) {
    if ( !strict ) message( "\033[32m  No critical errors found in control file.\033[0m" )
    return( invisible( .new_issue( "error", "none", message = "" )[ 0, ] ) )
  }

  ## ---- group and summarize ----
  error.rules   <- unique( issues$rule[ issues$severity == "error" ] )
  warning.rules <- unique( issues$rule[ issues$severity == "warning" ] )

  ## ---- long-form messages ----
  long.messages <- list(

    missing_af = function( x ) {
      paste(
        "\033[33m",
        "No autofluorescence (AF) control was detected.",
        "AF controls are strongly recommended for spectral unmixing,",
        "particularly when using primary cell samples. Fluorophore spectra",
        "can still be extracted without one, but a cell-based unstained",
        "sample will need to be supplied directly to get.af.spectra() and",
        "get.spectral.variants() when you reach those steps.",
        "\033[0m"
      )
    },

    no_universal_negative = function( x ) {
      paste(
        "\033[33m",
        "No universal.negative specified for any control.",
        "Autofluorescence removal and negative-based background correction",
        "will be skipped for every sample.",
        "\033[0m"
      )
    },

    parameter_mismatch = function( x ) {
      paste(
        "\033[31m",
        "The FCS files do not share a common parameter set.",
        "This usually indicates:",
        "- files exported from different cytometer configurations, or",
        "- post-acquisition parameter filtering.",
        "All control files must have identical parameters in identical order.",
        "\033[0m"
      )
    },

    multiple_cytometers = function( x ) {
      paste(
        "\033[31m",
        "Control files were acquired on multiple cytometers.",
        "Spectral unmixing assumes a single optical configuration.",
        "Mixing cytometers is not supported.",
        "\033[0m"
      )
    },

    voltage_mismatch = function( x ) {
      paste(
        "\033[33m",
        "Detector voltage/gain settings differ between single-stained control",
        "files for one or more spectral channels.", paste( unique( x$message ), collapse = " " ),
        "AutoSpectral does not currently correct for voltage/gain differences;",
        "unmixing accuracy may be reduced. On the ID7000, Sony does not adhere",
        "to FCS standards, so this cannot be checked.",
        "\033[0m"
      )
    },

    duplicate_fluorophore = function( x ) {
      paste(
        "\033[31m",
        "Multiple controls were supplied for the same fluorophore.",
        "By default this is rejected. If intentional -- e.g. comparing two",
        "preparations of the same conjugate for QC -- pass",
        "`allow.duplicate.controls = TRUE`. Each control will then be",
        "tracked under a unique `sample` identifier (e.g. 'PE (cells)' vs",
        "'PE (beads)'). The reference library will still need to be reduced",
        "to one row per fluorophore before unmixing;",
        "`check.spectra.duplicates()` enforces this automatically.",
        "\033[0m"
      )
    }
  )

    # gating-specific messages only register in legacy mode
  if ( legacy ) {
    long.messages[[ "reserved_gate_name" ]] <- function( x ) {
      paste0( "\033[31m", "Invalid gate names detected. Avoid names like 'AF' or 'UniversalNegative'.", "\033[0m" )
    }
    long.messages[[ "no_gate_definition" ]] <- function( x ) {
      paste0( "\033[31m", "Every gate group must have at least one row where gate.define is TRUE.", "\033[0m" )
    }
    long.messages[[ "unstained_gate_definition" ]] <- function( x ) {
      paste0( "\033[33m", "Warning: Gates defined without stained samples may be inaccurate.", "\033[0m" )
    }
  }

  ## ---- send out warnings ----
  for ( rule in warning.rules ) {
    # Only surface this when duplication was NOT explicitly permitted --
    # once allow.duplicate.controls = TRUE, the instructions to set that
    # flag are no longer relevant.
    if ( rule == "duplicate_fluorophore" && allow.duplicate.controls ) next
    if ( !is.null( long.messages[[ rule ]] ) ) {
      warning( long.messages[[ rule ]]( issues[ issues$rule == rule, ] ),
               call. = FALSE )
    }
  }

  ## ---- enforce strict mode ----
  if ( length( error.rules ) > 0 && strict ) {

    msg <- paste(
      "Control file validation failed for the following reasons:\n\n",
      paste(
        vapply(
          error.rules,
          function( r ) {
            if ( !is.null( long.messages[[ r ]] ) ) {
              paste0("- ", long.messages[[ r ]]( issues[ issues$rule == r, ] ) )
            } else {
              paste0( "- ", r )
            }
          },
          character( 1 )
        ),
        collapse = "\n\n"
      )
    )

    stop( msg, call. = FALSE )
  }

  ## ---- non-strict mode: return issues ----
  return( issues )
}
