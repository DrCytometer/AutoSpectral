# clean_controls.r

#' @title Clean Controls
#'
#' @description
#' A multi-part function to clean single-color controls in order to extract
#' fluorophore signatures. Any part can be run independently:
#'
#' - **Stage 1**: Autofluorescence noise removal using PCA unmixing on matching
#' unstained (cells only).
#' - **Stage 2**: Brightest event selection from positive, universal negative
#' from matching negative, and downsampling to speed up RLM spectra optimization.
#'
#' @importFrom lifecycle deprecate_warn
#'
#' @param flow.control A list prepared using `define.flow.control`, containing
#' the data and essential information about the cytometer and data structure.
#' @param asp The AutoSpectral parameter list, prepared using
#' `get.autospectral.param`.
#' @param af.remove Logical, default is `TRUE`. Whether to remove intrusive
#' autofluorescence contamination from cell controls using PCA-based
#' identification and gating. Requires universal negatives to be defined in the
#' control file and in `flow.control`.
#' @param universal.negative Logical, default is `TRUE`. Whether to use a
#' universal negative sample as the negative for spectral extraction. Requires
#' universal negatives to be defined in the control file and in `flow.control`.
#' @param downsample Logical, default is `TRUE`. Whether to reduce cell and bead
#' control events to speed up processing.
#' @param drop.raw Logical, default `FALSE`. If `TRUE`, removes
#' `flow.control$expr.data` (the full, undownsampled per-event data from
#' every control) before returning, freeing memory once cleaning is done.
#' Only set this if you don't need `get.fluorophore.spectra(use.clean.expr =
#' FALSE)` or other functions that read the raw expression data afterward.
#' @param negative.n Integer. Number of events to include in the downsampled
#' negative population. Default is `asp$negative.n`.
#' @param positive.n Integer. Number of events to include in the downsampled
#' positive population. Default is `asp$positive.n`.
#' @param scatter.match Logical, default is `TRUE`. Whether to select negative
#' events based on scatter profiles matching the positive events.
#' @param k.neighbors Numeric, number of scatter-matched unstained events to
#' pair with every positive event for background determination. Default is `3`.
#' @param intermediate.figures Logical, if `TRUE` returns additional figures to
#' show the inner workings of the cleaning, including definition of low-AF cell
#' gates on the PCA-unmixed unstained and spectral ribbon plots of the AF
#' exclusion from the unstained. Default is `FALSE` to speed up processing.
#' @param main.figures Logical, if `TRUE` creates the main figures to show the
#' impact of intrusive autofluorescent event removal and scatter-matching for
#' the negatives.
#' @param parallel Logical, default is `FALSE`, in which case parallel processing
#' will not be used. Parallel processing will likely be faster when many small
#' files are read in. If the data is larger, parallel processing may not
#' accelerate the process much.
#' @param verbose Logical, default is `TRUE`. Set to `FALSE` to suppress messages.
#' @param threads Numeric, number of threads to use for parallel processing.
#' Default is `NULL` which will revert to `asp$worker.process.n` if
#' `parallel=TRUE`.
#' @param diagnostics.env Optional environment, default `NULL`. If supplied,
#' `remove.af()` populates it (keyed by sample name) with the objects used to
#' identify and exclude intrusive autofluorescence for each cell-based
#' AF-removal sample: `af.peak.channel`, `fluor.peak`, `af.boundaries`,
#' `expr.data.pos`/`expr.data.neg` (spectral channels only), and the
#' resulting gate indices. Intended for diagnostic/manuscript figures (see
#' `plot.spectra.legacy.steps()`); has no effect on the cleaning result.
#' Capture is unreliable when `parallel = TRUE`.
#' @param ... Ignored. Used to catch deprecated arguments.
#'
#' @return
#' Returns a modified `flow.control` with the original data intact. New, cleaned
#' data and corresponding factors are stored in new slots.
#'
#' @export

clean.controls <- function(
    flow.control,
    asp,
    af.remove = TRUE,
    universal.negative = TRUE,
    downsample = TRUE,
    drop.raw = FALSE,
    negative.n = asp$negative.n,
    positive.n = asp$positive.n,
    scatter.match = TRUE,
    k.neighbors = 3L,
    intermediate.figures = FALSE,
    main.figures = TRUE,
    parallel = FALSE,
    verbose = TRUE,
    threads = NULL,
    diagnostics.env = NULL,
    ...
) {

  if ( intermediate.figures & !main.figures ) main.figures <- TRUE

  # asp from get.autospectral.param( figures = FALSE ) carries no figure
  # folders; when figures are requested, fall back to the standard names
  if ( main.figures ) {
    if ( is.null( asp$figure.clean.control.dir ) )
      asp$figure.clean.control.dir <- "figure_clean_controls"
    if ( is.null( asp$figure.spectral.ribbon.dir ) )
      asp$figure.spectral.ribbon.dir <- "figure_spectral_ribbon"
    if ( is.null( asp$figure.scatter.dir.base ) )
      asp$figure.scatter.dir.base <- "figure_scatter"
  }

  if ( parallel ) {
    # set default thread value
    threads <- if (is.null(threads)) asp$worker.process.n else threads
    # cut whatever is suggested in half to deal with memory usage
    threads <- max( floor( threads / 2 ), 1 )
    warning( "Parallelization has not been fully optimized for `clean.controls`." )
  }

  # warn user if deprecated arguments are called
  dots <- list( ... )
  if ( length( dots ) > 0 ) {
    stop(
      paste(
        "Unknown or deprecated arguments detected:",
        paste( names( dots ), collapse = ", " )
      )
    )
  }

  # Initialize status tracking
  report <- list(
    af = list( status = "Skipped", msg = "" ),
    univ = list( status = "Skipped", msg = "" ),
    ds = list( status = "Skipped", msg = "" ),
    final.count = 0
  )

  # track events and factors
  flow.sample <- flow.control$sample
  flow.sample.n <- length( flow.sample )
  flow.control.type <- flow.control$control.type
  clean.event.type <- flow.control$event.type

  if ( !is.null( flow.control$clean.expr ) ) {
    clean.expr <- flow.control$clean.expr
    clean.event.sample <- flow.control$clean.event.sample
    if ( ! is.null( flow.control$clean.universal.negative ) ) {
      flow.negative <- flow.control$clean.universal.negative
      clean.universal.negative <- flow.control$clean.universal.negative
    } else {
      flow.negative <- flow.control$universal.negative
      clean.universal.negative <- NULL
    }
    asp$min.cell.warning.n <- asp$min.cell.warning.n / 2

  } else {
    clean.expr <- flow.control$expr.data
    clean.event.sample <- flow.control$event.sample
    flow.negative <- flow.control$universal.negative
    clean.universal.negative <- NULL
  }

  # Identify every sample whose own FCS file is used as another sample's
  # universal negative -- by file identity, not by fluorophore name -- so
  # that AF removal and universal-negative cleaning below never treat the
  # negative/AF source itself as a fluorophore control with a positive
  # population to clean. Reuses the same per-row resolution as
  # get.spectra.automated()/refine.fluorophore.spectra(), which covers both
  # `universal.negative` conventions: a literal filename on the referencing
  # row, and `TRUE` (every referencing row shares one global negative,
  # resolved to whichever row is marked TRUE). Relying on the referencing
  # rows' own values (`!= FALSE`) is not enough by itself: under the `TRUE`
  # convention the negative row's own value is also `TRUE`, not `FALSE`.
  uneg.bool.all <- suppressWarnings( as.logical( flow.negative ) )

  negative.source.file <- vapply( flow.negative, function( val ) {
    src <- .parse.unstained.source( val )
    if ( src$type == "file" ) return( src$file )
    if ( src$type == "global.true" ) {
      true.idx <- which( !is.na( uneg.bool.all ) & uneg.bool.all )
      if ( length( true.idx ) > 0 ) return( flow.control$filename[ true.idx[ 1L ] ] )
    }
    NA_character_
  }, character( 1L ), USE.NAMES = FALSE )

  negative.source.sample <- flow.control$sample[
    flow.control$filename %in% stats::na.omit( unique( negative.source.file ) ) ]

  # split expression data by sample into a list
  clean.expr <- lapply( flow.sample, function( fs ) {
    clean.expr[ clean.event.sample == fs, ]
  } )

  names( clean.expr ) <- flow.sample
  spectral.channel <- flow.control$spectral.channel

  all.channels <- flow.control$scatter.and.channel.original

  ### Remove Autofluorescence intrusions -----------------
  # clean by removing autofluorescence contamination
  # recommended for controls from tissues (e.g., mouse splenocytes)
  # not needed for PBMCs

  if ( af.remove ) {

    # create output folders
    if ( main.figures ) {
      if ( !dir.exists( asp$figure.clean.control.dir ) )
        dir.create( asp$figure.clean.control.dir )
      if ( !dir.exists( asp$figure.spectral.ribbon.dir ) )
        dir.create( asp$figure.spectral.ribbon.dir )
      if ( !dir.exists( asp$figure.scatter.dir.base ) )
        dir.create( asp$figure.scatter.dir.base )
    }

    # identify universal negative cell samples
    univ.neg <- unique( flow.negative )
    univ.neg <- univ.neg[ !is.null( univ.neg ) ]
    univ.neg <- univ.neg[ !is.na( univ.neg ) ]
    univ.neg <- univ.neg[ univ.neg != FALSE ]

    # create new negative slot
    clean.universal.negative <- flow.negative
    flow.control$clean.universal.negative <- clean.universal.negative

    if ( ( length( univ.neg ) > 0 ) ) {

      # select cell-based single-stained samples to be used
      # must be cells and must have a corresponding universal negative
      af.removal.sample <- flow.sample[
        flow.control.type == "cells" & flow.negative %in% univ.neg ]

      # don't remove AF from negatives (to allow scatter matching)
      af.removal.sample <- af.removal.sample[
        !( af.removal.sample %in% negative.source.sample ) ]

      # check that we have samples to work with
      if ( length( af.removal.sample ) > 0 ) {
        af.remove.peak.channels <- flow.control$channel[
          flow.control$sample %in% af.removal.sample ]

        execution <- try({
          # remove identified AF from single-color controls
          af.removed.expr <- run.af.removal(
            clean.expr = clean.expr,
            af.removal.sample = af.removal.sample,
            spectral.channel = spectral.channel,
            peak.channel = af.remove.peak.channels,
            universal.negative = flow.negative,
            asp = asp,
            scatter.param = flow.control$scatter.parameter,
            negative.n = negative.n,
            positive.n = positive.n,
            scatter.match = scatter.match,
            k.neighbors = k.neighbors,
            intermediate.figures = intermediate.figures,
            main.figures = main.figures,
            parallel = parallel,
            threads = threads,
            verbose = verbose,
            diagnostics.env = diagnostics.env
          )

          # store cleaned data
          cleaned.samples <- names( af.removed.expr )
          clean.expr[ cleaned.samples ] <- af.removed.expr[ cleaned.samples ]
        }, silent = TRUE )

        if ( inherits( execution, "try-error" ) ) {
          report$af$status <- "Error"
          report$af$msg <- attr(execution, "condition")$message
        } else {
          report$af$status <- "Success"
          report$univ$status <- "Success" # since this is done simultaneously
          report$af$msg <- paste( length( cleaned.samples ), "samples processed" )
        }

      } else {
        report$af$status <- "Warning"
        report$af$msg <- "No suitable cell samples found"

        warning(
          "No cell-based universal negative samples could be identified for `af.remove`.",
          call. = FALSE
        )
        warning.message <- paste(
          "No cell-based universal negative samples could be identified.",
          "To perform autofluorescence removal, you must specify a universal negative",
          "in the fcs_control_file, and you must have single-stained cell controls",
          "\n\n",
          "If you only have bead-based controls, set `af.remove` to FALSE and try again,",
          "skipping autofluorescence removal."
        )
        message(
          paste(
            "\033[31m", strwrap( warning.message, width = 80 ), "\033[0m",
            collapse = "\n"
          )
        )
      }
    } else {
      warning.message <- paste(
        "No cell-based universal negative samples could be identified.",
        "To perform autofluorescence removal, you must have single-stained cells,",
        "and specify a universal negative in the fcs_control_file."
      )
      warning(
        paste( strwrap( warning.message, width = 80 ), collapse = "\n" ),
        call. = FALSE
      )
      message(
        paste0(
          "\033[31m",
          "No cell-based universal negative samples could be identified.",
          "\n",
          "Skipping autofluorescence removal.",
          "\033[0m"
        )
      )
    }
  }

  ### Universal Negatives and Downsampling -----------------
  # clean by selecting universal negative (AF-removed if af.remove performed)
  # also selects brightest positive events
  # and downsamples to speed up subsequent calculations
  # recommended whenever you have an appropriate universal negative

  if ( universal.negative ) {
    if ( main.figures ) {
      if ( !dir.exists( asp$figure.scatter.dir.base ) )
        dir.create( asp$figure.scatter.dir.base )
      if ( !dir.exists( asp$figure.spectral.ribbon.dir ) )
        dir.create( asp$figure.spectral.ribbon.dir )
    }

    # use AF-removed universal negative samples if available
    if ( !is.null( clean.universal.negative ) )
      flow.negative <- clean.universal.negative
    else
      flow.negative

    # select fluorophore samples to be used. Filtering is still done against
    # `fluorophore` (the dye identity), but the values kept are `sample` (the
    # unique per-control identifier used to key `clean.expr`)
    univ.sample <- flow.control$sample[
      !grepl(
        "negative",
        flow.control$fluorophore,
        ignore.case = TRUE
      ) & flow.negative != FALSE ]

    # exclude AF and any sample whose own file supplies another sample's
    # universal negative -- identified by file identity rather than by
    # fluorophore name, since a "TRUE"-convention negative row's own
    # `universal.negative` value is not FALSE and would otherwise pass
    # the filter above
    univ.sample <- univ.sample[
      univ.sample != "AF" & !( univ.sample %in% negative.source.sample ) ]

    # if AF removal has been done with scatter-matching, run only on beads
    if ( af.remove ) {
      univ.sample.type <- flow.control.type[
        names( flow.control.type ) %in% univ.sample ]
      univ.sample <- univ.sample[ univ.sample.type == "beads" ]
    }

    # check for remaining samples
    if ( length( univ.sample ) != 0 ) {

      univ.peak.channels <- flow.control$channel[
        flow.control$sample %in% univ.sample ]

      execution <- try({
        univ.neg.expr <- run.universal.negative(
          clean.expr = clean.expr,
          univ.sample = univ.sample,
          universal.negatives = flow.negative,
          scatter.param = flow.control$scatter.parameter,
          peak.channels = univ.peak.channels,
          downsample = downsample,
          negative.n = negative.n,
          positive.n = positive.n,
          spectral.channel = spectral.channel,
          asp = asp,
          control.type = flow.control.type,
          scatter.match = scatter.match,
          k.neighbors = k.neighbors,
          intermediate.figures = intermediate.figures,
          main.figures = main.figures,
          verbose = verbose )

        # merge in cleaned data
        clean.expr[ names( univ.neg.expr ) ] <- univ.neg.expr

      }, silent = TRUE )

      if ( inherits( execution, "try-error" ) ) {
        report$univ$status <- "Error"
        report$univ$msg <- attr( execution, "condition" )$message
      } else {
        report$univ$status <- "Success"
      }
    }

    # simply downsample AF to speed up calculations -- only when an "AF"
    # sample actually exists.
    if ( "AF" %in% flow.sample ) {
      af.expr <- clean.expr[[ "AF" ]]

      if ( nrow( af.expr ) > negative.n ) {
        set.seed( asp$bird.seed )
        downsample.idx <- sample( 1:nrow( af.expr ), negative.n )
        clean.expr[[ "AF" ]] <- af.expr[ downsample.idx, ]
      }
    }
  }

  # downsample only
  if ( !universal.negative & downsample ) {
    if ( main.figures ) {
      if ( !dir.exists( asp$figure.scatter.dir.base ) )
        dir.create( asp$figure.scatter.dir.base )
      if ( !dir.exists( asp$figure.spectral.ribbon.dir ) )
        dir.create( asp$figure.spectral.ribbon.dir )
    }

    # select fluorophore samples to be used
    downsample.sample <- flow.control$sample[
      !grepl( "^AF$|^Negative", flow.control$fluorophore, ignore.case = TRUE ) ]

    downsample.peak.channels <- flow.control$channel[
      flow.control$sample %in% downsample.sample ]

    execution <- try({
      downsample.expr <- run.downsample(
        clean.expr.data = clean.expr,
        downsample.sample = downsample.sample,
        peak.channels = downsample.peak.channels,
        negative.n = negative.n,
        positive.n = positive.n,
        verbose = verbose
      )

      # merge in cleaned data
      clean.expr[ names( downsample.expr ) ] <- downsample.expr
    }, silent = TRUE )

    if ( inherits( execution, "try-error" ) ) {
      report$ds$status <- "Error"
      report$ds$msg <- attr( execution, "condition" )$message
    } else {
      report$ds$status <- "Success"
    }
  }

  # merge data and re-establish corresponding factors
  names( clean.expr ) <- flow.sample

  # get maximum number of events per sample to adjust event numbering
  flow.sample.event.number.max <- 0

  for ( fs.idx in 1 : flow.sample.n ) {
    flow.sample.event.number <- nrow( clean.expr[[ fs.idx ]]  )

    rownames( clean.expr[[ fs.idx ]] ) <- paste(
      flow.sample[ fs.idx ],
      seq_len( flow.sample.event.number ),
      sep = "_"
    )

    if ( flow.sample.event.number < asp$min.cell.warning.n ) {
      warning(
        paste0(
          "\033[31m",
          "Fewer than ",
          asp$min.cell.warning.n,
          " gated events in ",
          names( clean.expr )[ fs.idx ],
          "\033[0m",
          "\n"
        )
      )
    }

    if ( flow.sample.event.number > flow.sample.event.number.max )
      flow.sample.event.number.max <- flow.sample.event.number
  }

  flow.event.number.width <-
    floor( log10( flow.sample.event.number.max ) ) + 1
  flow.event.regexp <- sprintf( "\\.[0-9]{%d}$", flow.event.number.width )

  # set rownames
  for ( fs.idx in 1 : flow.sample.n ) {
    flow.sample.event.number <- nrow( clean.expr[[ fs.idx ]]  )
    flow.the.sample <- flow.sample[ fs.idx ]

    flow.the.event <- sprintf(
      "%s.%0*d", flow.the.sample,
      flow.event.number.width, 1 : flow.sample.event.number
    )
    rownames( clean.expr[[ fs.idx ]] ) <- flow.the.event
  }

  clean.expr <- do.call( rbind, clean.expr )
  report$final.count <- nrow( clean.expr )

  # set events
  flow.event <- rownames( clean.expr )
  flow.event.n <- length( flow.event )

  flow.event.sample <- sub( flow.event.regexp, "", flow.event )
  flow.event.sample <- factor( flow.event.sample, levels = flow.sample )

  event.type.factor <- flow.sample
  names( event.type.factor ) <- flow.control$control.type
  flow.event.type <- factor(
    flow.event.sample,
    levels = event.type.factor,
    labels = names( event.type.factor )
  )

  # store in flow.control
  flow.control$clean.expr <- clean.expr
  flow.control$clean.event.sample <- flow.event.sample
  flow.control$clean.event.type <- flow.event.type

  # report for user
  if ( verbose ) {
    cat( rep( "=", 30 ), "\n" )
    message( "\033[32m", "Cleaning summary:", "\033[0m" )

    # Helper to print status lines
    print.status <- function( label, res ) {
      color <- switch( res$status, "Success" = "\033[32m", "Error" = "\033[31m", "Warning" = "\033[33m", "\033[37m" )
      message( sprintf( "%-25s [%s%s\033[0m] %s", label, color, res$status, res$msg ) )
    }

    print.status( "Autofluorescence Removal", report$af )
    print.status( "Universal Negative", report$univ)
    message( "\033[32m", paste( "Total Events Retained:   ", report$final.count ), "\033[0m" )

    # Final verdict
    if ( report$af$status == "Error" || report$univ$status == "Error" ) {
      message( "\033[31mProcess completed with errors. Check specific stages above.\033[0m" )
    } else {
      message( "\033[32mAll stages completed successfully.\033[0m" )
    }
    cat( rep( "=", 30 ), "\n\n" )
  }

  if ( drop.raw ) flow.control$expr.data <- NULL

  return( flow.control )
}
