# validate_control_file.r

#' @title Validate Control File
#' @description
#' Checks whether the control file used to define the single-stained control
#' setup for AutoSpectral conforms to expectations and follows rules required for
#' successful running of AutoSpectral.
#'
#' @param control.dir File path to the single-stained control FCS files.
#' @param control.def.file CSV file defining the single-color control file names,
#' fluorophores they represent, marker names, peak channels, and gating requirements.
#' @param asp The AutoSpectral parameter list.
#' @param min.event.warning The number of events in the entire FCS file that will
#' trigger a warning if not met.
#' @param min.event.error The number of events in the entire FCS file that will
#' trigger an error if not met.
#' @param legacy Logical. If `FALSE`, gating-related columns will not be created
#' and the control file will be suitable only for the new automated spectral
#' extraction pipeline using `get.spectra.automated()`. To use the version 1
#' "legacy" pipeline for the extraction of fluorophore spectra, using gating and
#' `define.flow.control()`, set `legacy=TRUE`.
#' @param allow.duplicate.controls Logical, default `FALSE`. If `FALSE`,
#' multiple controls for the same fluorophore are flagged as an error. Set to
#' `TRUE` to permit them for diagnostic/QC use (e.g. comparing two preparations
#' of the same conjugate); each will be assigned a unique `sample` identifier.
#' The resulting reference library still must be reduced to one row per
#' fluorophore before it can be used for unmixing -- see
#' `check.spectra.duplicates()`.
#'
#' @return A dataframe of errors and warnings intended to help the user fix
#' problems with the `control.def.file`.

validate.control.file <- function(
    control.dir,
    control.def.file,
    asp,
    min.event.warning,
    min.event.error,
    legacy = FALSE,
    allow.duplicate.controls = FALSE
) {

  issues <- list()

  ## ---------- filesystem ----------
  if ( !file.exists( control.def.file ) ) {
    issues[[ length( issues ) + 1 ]] <-
      .new_issue( "error", "missing_control_file",
                  message = paste( "Unable to locate control.def.file:", control.def.file ) )
    return( do.call( rbind, issues ) )
  }

  if ( !dir.exists( control.dir ) ) {
    issues[[ length( issues ) + 1 ]] <-
      .new_issue( "error", "missing_control_dir",
                  message = paste( "Unable to locate control.dir:", control.dir ) )
    return( do.call( rbind, issues ) )
  }

  fcs.files <- list.files( control.dir, pattern = "\\.fcs$", ignore.case = TRUE, recursive = TRUE )
  if ( length( fcs.files ) < 1 ) {
    issues[[ length( issues ) + 1 ]] <-
      .new_issue("error", "no_fcs_files",
                 message = paste( "No FCS files found in:", control.dir ) )
    return( do.call( rbind, issues ) )
  }

  ## ---------- load table ----------
  ct <- utils::read.csv(
    control.def.file,
    stringsAsFactors = FALSE,
    strip.white = TRUE
  )

  # trim white space, convert blanks to NAs
  ct[] <- lapply( ct, function( x ) {
    if ( is.character( x ) ) {
      x <- trimws( x )
      x[ x == "" ] <- NA
      x
    } else x
  } )

  required.cols.base <- c(
    "filename", "fluorophore", "marker", "channel",
    "control.type", "universal.negative"
  )
  required.cols.legacy <- c( "large.gate", "is.viability" )
  required.cols <- if ( legacy ) {
    c( required.cols.base, required.cols.legacy )
  } else {
    required.cols.base
  }

  missing.cols <- setdiff( required.cols, colnames( ct ) )
  if ( length( missing.cols ) > 0 ) {
    issues[[ length( issues ) + 1 ]] <-
      .new_issue( "error", "missing_columns",
                  column = paste( missing.cols, collapse = ", " ),
                  message = "Required columns missing from control file" )
    return( do.call( rbind, issues ) )
  }

  ## ---------- row count ----------
  if ( nrow( ct ) < 2 ) {
    issues[[ length( issues ) + 1 ]] <-
      .new_issue("error", "too_few_rows",
                 message = "Control table contains fewer than two rows" )
  } else if ( nrow( ct ) < 3 ) {
    issues[[ length( issues ) + 1 ]] <-
      .new_issue( "warning", "low_row_count",
                  message = paste( "Only", nrow(ct), "rows present in control table" ) )
  }

  ## ---------- filename ----------
  if ( any( is.na( ct$filename ) ) ) {
    issues[[ length( issues ) + 1 ]] <-
      .new_issue( "warning", "missing_filename",
                  filename = ct$filename[ is.na( ct$filename ) ],
                  column = "filename",
                  message = "Filename missing" )
  }

  if ( any( duplicated( ct$filename ) ) ) {
    # Duplicate filenames are permitted when fluorophore is "AF" or contains
    # "negative" (case-insensitive). assign.gates() legitimately replicates
    # unstained controls when multiple gate groups are needed. Any other
    # duplicated filename is still an error.
    dup.idx      <- duplicated( ct$filename ) | duplicated( ct$filename, fromLast = TRUE )
    is.neg.fluor <- grepl( "^AF$|negative", ct$fluorophore, ignore.case = TRUE )
    bad.dups     <- dup.idx & !is.neg.fluor
    if ( any( bad.dups, na.rm = TRUE ) ) {
      issues[[ length( issues ) + 1 ]] <-
        .new_issue( "error", "duplicate_filename",
                    filename = ct$filename[ bad.dups ],
                    column   = "filename",
                    message  = paste( "Duplicate filenames detected.",
                                      "Only AF/Negative duplicates are permitted",
                                      "(used for multi-gate universal negatives)." ) )
    }
  }

  bad.ext <- !grepl( "\\.fcs$", ct$filename, ignore.case = TRUE )
  if ( any( bad.ext ) ) {
    issues[[ length( issues ) + 1 ]] <-
      .new_issue( "error", "non_fcs_filename",
                  filename = ct$filename[ bad.ext ],
                  column = "filename",
                  message = "Filename does not end in .fcs" )
  }

  ## ---------- fluorophore ----------
  if ( any( is.na( ct$fluorophore ) ) ) {
    issues[[ length( issues ) + 1 ]] <-
      .new_issue( "error", "missing_fluorophore",
                  filename = ct$filename[ is.na( ct$fluorophore ) ],
                  column = "fluorophore",
                  message = "Fluorophore missing" )
  }

  if ( any( duplicated( ct$fluorophore ) ) ) {
    issues[[ length( issues ) + 1 ]] <-
      .new_issue(
        if ( allow.duplicate.controls ) "warning" else "error",
        "duplicate_fluorophore",
        column = "fluorophore",
        message = if ( allow.duplicate.controls )
          paste(
            "Duplicate fluorophore names detected.",
            "Multiple controls per fluorophore are permitted;",
            "each will be assigned a unique `sample` identifier",
            "automatically. The final reference library must still contain",
            "only one row per fluorophore before unmixing." )
        else
          paste(
            "Duplicate fluorophore names detected.",
            "Set `allow.duplicate.controls = TRUE` to permit multiple",
            "controls per fluorophore for diagnostic/QC use." )
      )
  }

  no.match <- grepl( "No match", ct$fluorophore, ignore.case = TRUE )
  if ( any( no.match ) ) {
    issues[[ length( issues ) + 1 ]] <-
      .new_issue( "error", "no_match_present",
                  filename = ct$filename[ no.match ],
                  column = "fluorophore",
                  message = "`No match` still present in fluorophore column" )
  }

  ## ---------- AF ----------
  af.idx <- ct$fluorophore[ !is.na( ct$fluorophore ) ] == "AF"
  if ( !any( af.idx ) ) {
    issues[[ length( issues ) + 1 ]] <-
      .new_issue( "warning", "missing_af",
                  column = "filename",
                  message = paste(
                    "No AF (autofluorescence) control provided.",
                    "Fluorophore spectra can still be extracted from bead",
                    "and/or single-stained-only controls, but a cell-based",
                    "unstained sample must be supplied separately to",
                    "get.af.spectra() and get.spectral.variants()."
                  ) )
  } else {
    if ( sum( af.idx ) > 1 ) {
      issues[[ length( issues ) + 1 ]] <-
        .new_issue( "error", "duplicate_af",
                    filename = ct$filename[ af.idx ],
                    message = "Multiple AF controls detected" )
    }
    if ( any( ct$control.type[ af.idx ] != "cells" ) ) {
      issues[[ length( issues ) + 1 ]] <-
        .new_issue( "error", "af_wrong_type",
                    filename = ct$filename[ af.idx ],
                    column = "control.type",
                    message = "AF control must be of type 'cells'" )
    }
  }

  ## ---------- marker ----------
  acceptable.missing <- c( "AF", "negative" )
  missing.marker <- is.na( ct$marker )
  if ( any( missing.marker ) ) {
    bad <- !grepl( paste( acceptable.missing, collapse = "|" ),
                   ct$fluorophore[ missing.marker ],
                   ignore.case = TRUE )
    if ( any( bad ) ) {
      issues[[ length( issues ) + 1 ]] <-
        .new_issue( "warning", "missing_marker",
                    filename = ct$filename[ missing.marker ][ bad] ,
                    column = "marker",
                    message = "Marker missing where required" )
    }
  }

  ## ---------- channel ----------
  # The peak channel is optional in the automated workflow (the empirical peak
  # is derived from the data).  We issue a warning rather than an error so that
  # users who do not know the peak channel can still proceed.
  missing.channel <- is.na( ct$channel )
  if ( any( missing.channel ) ) {
    bad <- !grepl( paste( acceptable.missing, collapse = "|" ),
                   ct$fluorophore[ missing.channel ],
                   ignore.case = TRUE )
    if ( any( bad ) ) {
      issues[[ length( issues ) + 1 ]] <-
        .new_issue(
          if ( legacy ) "error" else "warning",
          "missing_channel",
          filename = ct$filename[ missing.channel ][ bad ],
          column   = "channel",
          message  = paste0(
            "Peak channel (channel column) is missing for one or more ",
            "fluorophores. ",
            if ( legacy )
              "The legacy pipeline requires this column."
            else
              "This is acceptable for the automated workflow, which derives ",
            "the peak empirically. The legacy pipeline requires this column."
          ) )
    }
  }

  ## ---------- control.type ----------
  if ( any( is.na( ct$control.type ) ) ) {
    issues[[ length( issues ) + 1 ]] <-
      .new_issue( "error", "missing_control_type",
                  filename = ct$filename[ is.na( ct$control.type ) ],
                  column = "control.type",
                  message = "control.type missing" )
  }

  bad.type <- !ct$control.type %in% c( "cells", "beads" )
  if ( any( bad.type, na.rm = TRUE ) ) {
    issues[[ length( issues ) + 1 ]] <-
      .new_issue( "error", "invalid_control_type",
                  filename = ct$filename[ bad.type ],
                  column = "control.type",
                  message = "control.type must be 'cells' or 'beads'" )
  }

  ## ---------- universal negative ----------
  missing.un <- is.na( ct$universal.negative )
  if ( all( missing.un ) ) {
    issues[[ length( issues ) + 1 ]] <-
      .new_issue( "warning", "no_universal_negative",
                  column = "universal.negative",
                  message = paste(
                    "No universal.negative specified for any control.",
                    "Autofluorescence removal and negative-based background",
                    "correction will be skipped for all samples; spectra",
                    "will be extracted from each single-stained control's",
                    "own positive population."
                  ) )
  }

  un <- stats::na.omit( unique( ct$universal.negative ) )
  absent <- setdiff( un, ct$filename )
  if ( length( absent ) > 0 ) {
    issues[[ length( issues ) + 1 ]] <-
      .new_issue( "error", "universal_negative_missing",
                  filename = absent,
                  column = "filename",
                  message = "Universal negative not listed as a sample" )
  }

  neg.fluor <- ct$fluorophore[ match( un, ct$filename ) ]
  bad.neg.name <- !grepl( "^AF$|negative", neg.fluor, ignore.case = TRUE )
  if ( any( bad.neg.name ) ) {
    issues[[ length( issues ) + 1 ]] <-
      .new_issue( "error", "invalid_negative_fluorophore",
                  filename = un[ bad.neg.name ],
                  column = "fluorophore",
                  message = "Universal negative fluorophore must be AF or Negative" )
  }

  sample.with.neg <- ct$filename[ !is.na( ct$universal.negative ) ]
  # can only run check if filenames are not duplicated
  if ( !any( duplicated( ct$filename ) ) ) {
    mismatch <- vapply( sample.with.neg, function( s ) {
      ct$control.type[ ct$filename == s ] !=
        ct$control.type[ ct$filename == ct$universal.negative[ ct$filename == s ] ]
    }, logical( 1 ) )

    if ( any( mismatch[ !is.na( mismatch ) ] ) ) {
      issues[[ length( issues ) + 1 ]] <-
        .new_issue( "error", "negative_type_mismatch",
                    filename = sample.with.neg[ mismatch ],
                    column = "universal.negative",
                    message = "Sample and universal negative control.type mismatch" )
    }
  }

  ## ---------- logical fields ----------
  if ( legacy ) {
    lg <- as.logical( ct$large.gate )
    iv <- as.logical( ct$is.viability )

    if ( all( is.na( lg ) ) ) {
      issues[[ length( issues ) + 1 ]] <-
        .new_issue( "warning", "no_large_gate_set",
                    message = "No large.gate set for any sample" )
    }

    if ( all( is.na( iv ) ) ) {
      issues[[ length( issues ) + 1 ]] <-
        .new_issue( "warning", "no_viability_set",
                    column = "is.viability",
                    message = "No is.viability set for any sample" )
    }

    if ( any( !is.na( lg ) & ct$control.type == "beads" & lg ) ) {
      issues[[ length( issues ) + 1 ]] <-
        .new_issue( "error", "large_gate_non_cell",
                    filename = ct$filename[ !is.na( lg ) & lg & ct$control.type == "beads" ],
                    column = "large.gate",
                    message = "large.gate TRUE only allowed for cell or unknown-type controls, not beads" )
    }

    if ( any( !is.na( iv ) & ct$control.type != "cells" & iv ) ) {
      issues[[ length( issues ) + 1 ]] <-
        .new_issue( "error", "viability_non_cell",
                    filename = ct$filename[ !is.na( iv ) & iv & ct$control.type != "cells" ],
                    column = "is.viability",
                    message = "is.viability TRUE only allowed for cell controls" )
    }
  }

  ## ---------- FCS headers ----------
  headers <- lapply( ct$filename, function( f ) {
    tryCatch( {
      h <- readFCSheader( file.path( control.dir, f ) )[[ 1 ]]
      n.par <- as.integer( h[ "$PAR" ] )
      list(
        ok = TRUE,
        file = f,
        parameters = vapply( seq_len( n.par ),
                             function( i ) h[[ paste0( "$P", i, "N" ) ]],
                             character( 1 ) ),
        cytometer = h[ "$CYT" ],
        serial = unname( h[ "$CYTSN" ] ),
        events = as.integer( h[ "$TOT" ] ),
        error = NULL
      )
    }, error = function( e ) {
      list( ok = FALSE, file = f, error = conditionMessage( e ) )
    } )
  } )

  failed <- vapply( headers, `[[`, logical( 1 ), "ok" ) == FALSE
  if ( any( failed ) ) {
    issues[[ length( issues ) + 1 ]] <-
      .new_issue( "error", "fcs_header_read_failed",
                  filename = vapply( headers[ failed ], `[[`, character( 1 ), "file" ),
                  message = vapply( headers[ failed ], `[[`, character( 1 ), "error" ) )
  }

  valid <- headers[ !failed ]
  if ( length( valid ) == 0 ) {
    issues[[ length( issues ) + 1 ]] <-
      .new_issue( "error", "no_valid_fcs_headers",
                  message = "No valid FCS headers could be read" )
    return( do.call( rbind, issues ) )
  }

  ## ---------- low events ----------
  ev <- vapply( valid, `[[`, integer( 1 ), "events" )

  if ( any( ev < 5000 ) ) {
    issues[[ length( issues ) + 1 ]] <-
      .new_issue( "warning", "low_event_count",
                  filename = ct$filename[ ev < min.event.warning ],
                  message = "Event count < 5000" )
  }

  if ( any( ev < 1000 ) ) {
    issues[[ length( issues ) + 1 ]] <-
      .new_issue( "error", "very_low_event_count",
                  filename = ct$filename[ ev < min.event.error ],
                  message = "Event count < 1000" )
  }

  ## ---------- parameter and voltage consistency ----------
  # Prepare reference information from the first valid file
  ref.params   <- valid[[ 1 ]]$parameters
  ref.file     <- valid[[ 1 ]]$file
  if ( FALSE ) {
    # TBD - parameter name/order consistency check across control files

    non.spec.regex <- paste0( asp$non.spectral.channel, collapse = "|" )
    spec.indices   <- which( !grepl( non.spec.regex, ref.params ) )

    mismatched.params <- character()

    if ( length( valid ) > 1 ) {
      for ( i in 2:length( valid ) ) {
        curr.file <- valid[[ i ]]$file
        curr.params <- valid[[ i ]]$parameters

        check.params <- curr.params
        ref.check.params <- ref.params
        if ( asp$cytometer %in% c( "FACSDiscover S8", "FACSDiscover A8", "FACSDiscover" ) ) {
          nonspec.sub <- asp$non.spectral.channel[ 4:length( asp$non.spectral.channel ) ]
          check.params <- check.params[ !grepl( paste( nonspec.sub, collapse = "|" ), check.params ) ]
          ref.check.params <- ref.params[ !grepl( paste( nonspec.sub, collapse = "|" ), ref.params ) ]
        } else {
          nonspec.sub <- asp$non.spectral.channel
          check.params <- check.params[ !grepl( paste( nonspec.sub, collapse = "|" ), check.params ) ]
          ref.check.params <- ref.params[ !grepl( paste( nonspec.sub, collapse = "|" ), ref.params ) ]
        }

        if ( !identical( ref.check.params, check.params ) ) {
          mismatched.params <- c( mismatched.params, curr.file )
        }
      }
    }

    if ( length( mismatched.params ) > 0 ) {
      issues[[ length( issues ) + 1 ]] <-
        .new_issue( "error", "parameter_mismatch",
                    filename = mismatched.params,
                    message = "Parameter names or count inconsistent across FCS files" )
    }
  }

  ## ---------- voltage/gain consistency across all controls ----------
  # Users (particularly on the ID7000) sometimes run controls and samples at
  # different voltages/gains. AutoSpectral cannot currently correct for this,
  # so we warn (but do not stop) when any spectral channel differs between
  # single-stained controls by more than asp$voltage.tolerance. Smaller
  # differences are daily QC drift. Channels are matched by name, not position.
  non.spec.regex   <- paste0( asp$non.spectral.channel, collapse = "|" )
  spectral.channel <- ref.params[ !grepl( non.spec.regex, ref.params ) ]

  if ( grepl( "Discover", asp$cytometer ) ) {
    spectral.channel <- spectral.channel[ grep( asp$spectral.channel, spectral.channel ) ]
  }

  valid.files <- vapply( valid, `[[`, character( 1 ), "file" )

  voltage.mismatches <- .check.control.voltages(
    control.dir, valid.files, spectral.channel, asp
  )

  if ( nrow( voltage.mismatches ) > 0 ) {
    issues[[ length( issues ) + 1 ]] <-
      .new_issue(
        "warning", "voltage_mismatch",
        filename = unique( voltage.mismatches$file ),
        message  = paste0(
          "Detector voltage/gain settings differ by more than ",
          100 * .voltage.tolerance( asp ), "% between single-stained ",
          "controls for channel(s): ",
          paste( unique( voltage.mismatches$channel ), collapse = ", " ),
          if ( any( !is.na( voltage.mismatches$percent.change ) ) )
            sprintf( " (largest change %+.1f%%)", voltage.mismatches$percent.change[
              which.max( abs( voltage.mismatches$percent.change ) ) ] )
          else "",
          ". If the unmixing looks wrong, spectral correction ",
          "(`fix.my.unmix()`, applied with `set.model.corrections()`) can ",
          "refine the spectra from the samples themselves."
        )
      )
  }


  ## ---------- cytometer ----------
  cyts <- vapply( valid, `[[`, character( 1 ), "cytometer" )

  if ( length( unique( cyts ) ) > 1 ) {
    issues[[ length( issues ) + 1 ]] <-
      .new_issue( "error", "multiple_cytometers",
                  message = "Multiple cytometers detected" )
  } else if ( !grepl( asp$cytometer, unique( cyts ), ignore.case = TRUE ) ) {
    issues[[ length( issues ) + 1 ]] <-
      .new_issue( "warning", "cytometer_mismatch",
                  message = "Cytometer name does not match asp$cytometer" )
  }

  serials <- unique( stats::na.omit( vapply( valid, function( v ) {
    if ( is.null( v$serial ) ) NA_character_ else as.character( v$serial )
  }, character( 1 ) ) ) )

  if ( length( serials ) > 1 ) {
    issues[[ length( issues ) + 1 ]] <-
      .new_issue( "warning", "multiple_cytometer_serials",
                  message = paste0(
                    "Single-stained controls were acquired on different ",
                    "instruments (serial numbers ",
                    paste( serials, collapse = ", " ), ")." ) )
  }

  ## ---------- channel vs parameters ----------
  peak.channels <- ct$channel[ !is.na( ct$channel ) ]
  if ( !all( peak.channels %in% ref.params ) ) {
    issues[[ length( issues ) + 1 ]] <-
      .new_issue( "error", "channel_parameter_mismatch",
                  column = "channel",
                  message = "One or more channels not found in FCS parameters" )
  }

  ## ---------- gating rules ----------
  # gate.name and gate.define do not have to be present ( for backward compatibility)
  # but if they are, we validate them.
  if ( legacy ) {
    if ( "gate.name" %in% colnames( ct ) ) {
      gn <- ct$gate.name
      is.blank <- is.na( gn ) | gn == ""
      active.gn <- gn[ !is.blank ]

      if ( any( !is.blank ) && any( is.blank ) ) {
        issues[[ length( issues ) + 1 ]] <-
          .new_issue( "error", "incomplete_gate_naming",
                      column = "gate.name",
                      message = "gate.name must be entirely blank or entirely filled; partial naming is not allowed." )
      }

      # check for illegal characters
      illegal.chars <- grepl( "[^[:alnum:]_. ]", gn[ !is.blank ] )
      if ( any( illegal.chars ) ) {
        issues[[ length( issues ) + 1 ]] <-
          .new_issue( "error", "invalid_gate_characters",
                      column = "gate.name",
                      message = "gate.name contains illegal characters. Use only letters, numbers, underscores, or dots." )
      }


      # Reserved names check
      reserved <- c("AF", "UniversalNegative", "Neg", "N/A")
      if ( any( toupper( active.gn ) %in% toupper( reserved ) ) ) {
        issues[[ length( issues ) + 1 ]] <-
          .new_issue( "error", "reserved_gate_name", column = "gate.name",
                      message = "gate.name cannot use reserved terms (AF, UniversalNegative, etc.)" )
      }

      # Logic for per-gate consistency and definition
      unique.gates <- unique( active.gn )
      for ( g in unique.gates ) {
        g.rows <- ct[ !is.blank & gn == g, ]

        # at least one gate.define must be TRUE per group
        if ( !any( as.logical( g.rows$gate.define ), na.rm = TRUE ) ) {
          issues[[ length( issues ) + 1 ]] <-
            .new_issue( "error", "no_gate_definition",
                        message = paste0( "Gate '", g, "' has no samples marked as gate.define = TRUE." ) )
        }

        # warning if only Unstained/Negative samples are used to define the gate
        is.stained <- !( toupper( g.rows$fluorophore ) %in% c( "AF", "NEGATIVE" ) )
        defining.stained <- is.stained & as.logical( g.rows$gate.define )

        if ( !any( defining.stained, na.rm = TRUE ) ) {
          issues[[ length( issues ) + 1 ]] <-
            .new_issue( "warning", "unstained_gate_definition",
                        message = paste0( "Gate '", g, "' is defined only by unstained/negative controls. ",
                                          "This will not work with landmark gating." ) )
        }

        # Existing Consistency Checks
        tryCatch({
          check.consistency( g.rows$control.type, paste( "gate", g, "control.type" ) )
          check.consistency( g.rows$large.gate, paste( "gate", g, "large.gate" ) )
          check.consistency( g.rows$is.viability, paste( "gate", g, "is.viability" ) )
        }, error = function( e ) {
          issues[[ length( issues ) + 1 ]] <- .new_issue( "error", "gate_inconsistency", message = e$message )
        })
      }
    }

    # gate.define must be logical (TRUE/FALSE/NA)
    if ( "gate.define" %in% colnames( ct ) ) {
      val.gd <- ct$gate.define
      if ( !is.logical( val.gd ) ) {
        is.valid.logical <- all( val.gd %in% c( "TRUE", "FALSE", "T", "F", NA, "" ) )
        if ( !is.valid.logical ) {
          issues[[ length( issues ) + 1 ]] <-
            .new_issue("error", "invalid_gate_define",
                       column = "gate.define",
                       message = "gate.define column may only contain TRUE, FALSE, or be blank.")
        }
      }
    }
  }

  # wrap up
  if ( length( issues ) == 0 ) {
    return( data.frame() )
  }

  return( do.call( rbind, issues ) )
}

