# get_fluorophore_spectra.r

#' @title Get Fluorophore Spectra
#'
#' @description
#' This function retrieves the fluorophore spectra for flow cytometry data,
#' optionally using cleaned expression data.
#' It also plots and saves the spectra, and performs cosine similarity QC for
#' controls.
#'
#' @param flow.control A list containing flow cytometry control data.
#' @param asp The AutoSpectral parameter list.
#' Prepare using `get.autospectral.param`
#' @param use.clean.expr Logical indicating whether to use cleaned expression
#' data, default is `TRUE`
#' @param af.spectra Optional autofluorescence spectra to include.
#' @param title Optional prefix for plot titles, default is `NULL`, which gives
#' "Initial" when `use.clean.expr` is `FALSE` and "Clean" when `use.clean.expr`
#' is `TRUE`.
#' @param figures Logical, default is `TRUE`. Whether to produce plots of the
#' fluorophore spectra and cosine similarity.
#' @param refine Logical, default `FALSE`. Whether to re-measure each row
#' directly on its own single-color control after the first pass, via
#' `refine.fluorophore.spectra()`. Unlike the first pass, this re-reads the
#' controls fresh from `control.dir`/`control.def.file`, one file at a time,
#' rather than using `flow.control`'s already-gated and possibly downsampled
#' data -- checking a spectrum against the same selection it was fit from
#' cannot surface bias that selection introduced. Requires `control.dir` and
#' `control.def.file`.
#' @param control.dir,control.def.file As in `define.flow.control()`. Ignored
#' unless `refine = TRUE`, in which case both are required and should
#' normally be the same files `flow.control` was built from.
#' @param refine.args Named list of further arguments passed to
#' `refine.fluorophore.spectra()` when `refine = TRUE`.
#' @param check.condition Logical, default `TRUE`. Whether to warn when the
#' condition number of the spectra exceeds the number of fluorophores (or 10,
#' for panels of fewer than 10 fluorophores). `get.spectra.automated()` sets
#' it to `FALSE` when it re-extracts a subset of its controls, since the
#' subset's condition number says nothing about the panel.
#'
#' @return A matrix with the fluorophore spectra. When `refine = TRUE`, also
#' carries `attr(., "refine.log")` and `attr(., "refine.crosstalk")` with the
#' per-iteration diagnostics.
#'
#' @export

get.fluorophore.spectra <- function(
    flow.control,
    asp,
    use.clean.expr = TRUE,
    af.spectra = NULL,
    title = NULL,
    figures = TRUE,
    refine = FALSE,
    control.dir = NULL,
    control.def.file = NULL,
    refine.args = list(),
    check.condition = TRUE
) {

  if ( refine && ( is.null( control.dir ) || is.null( control.def.file ) ) )
    stop( paste0( "`refine = TRUE` requires `control.dir` and ",
                  "`control.def.file`, the same files `flow.control` was ",
                  "built from -- the refine step re-reads the controls ",
                  "fresh, one file at a time." ), call. = FALSE )

  # Shared timestamp for this run's outputs (spectra CSV, trace, heatmap,
  # similarity/hotspot/unmixing-matrix plots, library reference report), so
  # repeated calls -- including a routine "Initial" pass followed by a
  # "Clean" pass against the same `asp$figure.spectra.dir` /
  # `asp$table.spectra.dir` -- never overwrite each other's output.
  run.timestamp <- format( Sys.time(), "%Y%m%d_%H%M%S" )

  # asp from get.autospectral.param( figures = FALSE ) carries no figure
  # folders; when figures are requested, fall back to the standard names
  if ( figures ) {
    if ( is.null( asp$figure.spectra.dir ) )
      asp$figure.spectra.dir <- "figure_spectra"
    if ( is.null( asp$figure.similarity.heatmap.dir ) )
      asp$figure.similarity.heatmap.dir <- "figure_similarity_heatmap"
  }

  # empty collection vector
  spectra.zero <- rep( 0, flow.control$spectral.channel.n )
  names( spectra.zero ) <- flow.control$spectral.channel

  if ( is.null( title ) & use.clean.expr )
    title <- "Clean"
  else if ( is.null( title ) )
    title <- "Initial"

  # iterate only over non-negative samples. Filtering is done against
  # `fluorophore` (the dye identity), but the values iterated over are
  # `sample` (the unique per-control identifier), since a single fluorophore
  # may now have more than one control
  fluorophore.samples <- flow.control$sample[
    !grepl( "negative", flow.control$fluorophore, ignore.case = TRUE ) ]

  fluorophore.channels <- flow.control$channel[
    !grepl( "negative", flow.control$fluorophore, ignore.case = TRUE ) ]

  # true dye identity per row, aligned with fluorophore.samples -- carried as
  # an attribute on the output matrix so check.spectra.duplicates() can catch
  # duplicate fluorophores before unmixing, independent of the `sample` label
  fluorophore.identity <- flow.control$fluorophore[
    !grepl( "negative", flow.control$fluorophore, ignore.case = TRUE ) ]

  if ( anyDuplicated( fluorophore.samples ) != 0 )
    stop( "flow.control$sample is not unique; cannot extract fluorophore spectra.",
          call. = FALSE )

  # check for data
  if ( use.clean.expr ) {
    if ( is.null( flow.control$clean.expr ) )
      stop( "Cleaned control data could not be found.
            Run `clean.controls()` first." )
  } else {
    if ( is.null( flow.control$expr.data ) )
      stop( "Control data could not be found in `flow.control`.
            Run `define.flow.control()` first." )
  }

  # extract fluophore spectra using original "dirty" data
  if ( !use.clean.expr ) {
    message(
      paste0( "\033[34m",
              "Using original `dirty` expression data to get spectra",
              "\033[0m"
      )
    )

    # identify data corresponding to fluorophores (not negatives)
    fluorophore.event.samples <- flow.control$event.sample[
      flow.control$event.sample %in% fluorophore.samples ]
    fluorophore.event.samples <- droplevels( fluorophore.event.samples )

    expr.data <- flow.control$expr.data[
      flow.control$event.sample %in% fluorophore.event.samples, ]

    # loop over all of these
    marker.spectra <- lapply( fluorophore.samples, function( samp ) {

      message( paste0( "\033[32m", "Processing ", samp, "\033[0m" ) )

      peak.channel <- fluorophore.channels[ fluorophore.samples == samp ]

      peak.channel.expr <- expr.data[
        which( fluorophore.event.samples == samp ),
        peak.channel ]

      fluor.spectra.coef <- spectra.zero

      for ( channel in flow.control$spectral.channel ) {
        if ( channel == peak.channel ) {
          fluor.spectra.coef[ channel ] <- 1.0
        } else {
          channel.expr <- expr.data[
            which( fluorophore.event.samples == samp ), channel ]

          # fit robust linear model
          spectra.model.result <- fit.robust.linear.model(
            peak.channel.expr, channel.expr,
            peak.channel, channel, asp$rlm.iter.max )

          fluor.spectra.coef[ channel ] <- spectra.model.result[ 2 ]
        }
      }

      # normalize fluor.spectra.coef (L-infinity)
      fluor.spectra.coef <- fluor.spectra.coef / max( fluor.spectra.coef )

      fluor.spectra.coef

    } )

    marker.spectra <- do.call( rbind, marker.spectra )
    rownames( marker.spectra ) <- fluorophore.samples
    attr( marker.spectra, "fluorophore" ) <- fluorophore.identity

  } else {
    # extract fluorophore spectra using "cleaned" data
    message(
      paste0( "\033[34m",
              "Using cleaned expression data to get spectra",
              "\033[0m"
      )
    )

    # identify data corresponding to fluorophores (not negatives)
    fluorophore.event.samples <- flow.control$clean.event.sample[
      flow.control$clean.event.sample %in% fluorophore.samples ]
    fluorophore.event.samples <- droplevels( fluorophore.event.samples )

    expr.data <- flow.control$clean.expr[
      flow.control$clean.event.sample %in% fluorophore.event.samples, ]

    # loop over all of these
    marker.spectra <- lapply( fluorophore.samples, function( samp ) {

      message( paste0( "\033[32m", "Processing ", samp, "\033[0m" ) )

      peak.channel <- fluorophore.channels[ fluorophore.samples == samp ]

      peak.channel.expr <- expr.data[
        which( fluorophore.event.samples == samp ),
        peak.channel ]

      fluor.spectra.coef <- spectra.zero

      for ( channel in flow.control$spectral.channel ) {
        if ( channel == peak.channel ) {
          fluor.spectra.coef[ channel ] <- 1.0
        } else {
          channel.expr <- expr.data[
            which( fluorophore.event.samples == samp ),
            channel ]

          # fit robust linear model
          spectra.model.result <- fit.robust.linear.model(
            peak.channel.expr, channel.expr,
            peak.channel, channel, asp$rlm.iter.max )

          fluor.spectra.coef[ channel ] <- spectra.model.result[ 2 ]
        }
      }

      # normalize fluor.spectra.coef (L-infinity)
      fluor.spectra.coef <- fluor.spectra.coef / max( fluor.spectra.coef )

      fluor.spectra.coef

    } )

    marker.spectra <- do.call( rbind, marker.spectra )
    rownames( marker.spectra ) <- fluorophore.samples
    attr( marker.spectra, "fluorophore" ) <- fluorophore.identity
  }

  # optional second pass: re-measure each row directly on its own
  # single-color control, read fresh one file at a time, using the
  # raw-signature engine fix.my.unmix() uses for its own phase two
  if ( refine ) {
    message( paste0( "\033[32m", "Refining spectra on single-color controls", "\033[0m" ) )

    refine.result <- do.call(
      refine.fluorophore.spectra,
      utils::modifyList(
        list(
          marker.spectra   = marker.spectra,
          control.dir      = control.dir,
          control.def.file = control.def.file,
          asp              = asp
        ),
        refine.args
      )
    )

    marker.spectra <- refine.result$spectra
    attr( marker.spectra, "fluorophore" ) <- fluorophore.identity
    attr( marker.spectra, "refine.log" ) <- refine.result$log
    attr( marker.spectra, "refine.crosstalk" ) <- refine.result$crosstalk
  }

  # plot spectra
  if ( figures ) {
    message( paste0( "\033[32m", "Plotting figures", "\033[0m" ) )

    # create output folders
    if ( !dir.exists( asp$figure.spectra.dir ) ) dir.create( asp$figure.spectra.dir )
    if ( !dir.exists( asp$figure.similarity.heatmap.dir ) ) dir.create( asp$figure.similarity.heatmap.dir )


    fluorophore.spectra.plot <- marker.spectra

    if ( !is.null( af.spectra ) )
      fluorophore.spectra.plot <- rbind( fluorophore.spectra.plot, af.spectra )

    # error handling so plotting never causes the function to abort
    tryCatch(
      expr = {
        spectral.trace(
          spectral.matrix = fluorophore.spectra.plot,
          asp = asp,
          title = paste( title, asp$spectra.file.name, run.timestamp, sep = "_" ),
          plot.dir = asp$figure.spectra.dir,
          split.lasers = TRUE,
          figure.spectra.line.size = asp$figure.spectra.line.size,
          figure.spectra.point.size = asp$figure.spectra.point.size
        )

        spectral.heatmap(
          fluorophore.spectra.plot,
          title = paste( title, asp$spectra.file.name, run.timestamp, sep = "_" ),
          plot.dir = asp$figure.spectra.dir
        )

        cosine.similarity.plot(
          fluorophore.spectra.plot,
          filename = asp$similarity.heatmap.file.name,
          paste( title, run.timestamp, sep = "_" ),
          output.dir = asp$figure.similarity.heatmap.dir,
          figure.width = asp$figure.similarity.width,
          figure.height = asp$figure.similarity.height
        )

        hotspot.matrix <- calculate.hotspot.matrix( marker.spectra )
        hotspot.max <- max( 4, hotspot.matrix )

        create.heatmap(
          hotspot.matrix,
          title = paste( title, "Hotspot_Matrix", run.timestamp, sep = "_" ),
          legend.label = expression( "Hotspot Matrix"^"TM" ),
          triangular = TRUE,
          plot.dir = asp$figure.similarity.heatmap.dir,
          fixed.scale = TRUE,
          scale.min = 0,
          scale.max = hotspot.max,
          color.palette = "inferno",
          figure.width = asp$figure.similarity.width,
          figure.height = asp$figure.similarity.height
        )

        utils::write.csv(
          hotspot.matrix,
          file = file.path(
            asp$figure.similarity.heatmap.dir,
            paste0( asp$hotspot.matrix.file.name, ".csv" )
          )
        )
        utils::write.csv(
          cosine.similarity( fluorophore.spectra.plot ),
          file = file.path(
            asp$figure.similarity.heatmap.dir,
            paste0( asp$similarity.heatmap.file.name, ".csv" )
          )
        )

        # calculate OLS unmixing matrix using singular value decomposition
        sv <- svd( t( marker.spectra ) )
        unmixing.matrix <- sv$v %*% ( t( sv$u ) / sv$d )
        colnames( unmixing.matrix ) <- colnames( marker.spectra )
        rownames( unmixing.matrix ) <- rownames( marker.spectra )

        # plot the unmixing matrix as a heatmap
        spectral.heatmap(
          spectra = unmixing.matrix,
          title = paste( title, "unmixing_matrix", run.timestamp, sep = "_" ),
          plot.dir = asp$figure.spectra.dir,
          legend.label = "Coefficients",
          color.palette = "mako"
        )
      },
      error = function( e ) {
        message( "Error in plotting fluorophore spectra: ", e$message )
        return( NULL )
      }
    )

  }

  # save the spectra as a CSV file
  if ( !dir.exists( asp$table.spectra.dir ) ) dir.create( asp$table.spectra.dir )
  utils::write.csv(
    marker.spectra,
    file = file.path(
      asp$table.spectra.dir,
      paste0( title, "_", asp$spectra.file.name, "_", run.timestamp, ".csv" )
    )
  )

  # cosine similarity QC for controls
  similarity.matrix <- cosine.similarity( marker.spectra )

  unique.similarity <- similarity.matrix * lower.tri( similarity.matrix )

  similarity.idx <- which(
    unique.similarity > asp$similarity.warning.n,
    arr.ind = TRUE
  )

  similarity.error <- nrow( similarity.idx ) > 0

  if ( similarity.error ) {
    fluor1 <- rownames( similarity.matrix )[ similarity.idx[ , 1 ] ]
    fluor2 <- colnames( similarity.matrix )[ similarity.idx[ , 2 ] ]
    similarity.values <- similarity.matrix[ similarity.idx ]

    similarity.qc <- data.frame(
      Fluor1 = fluor1,
      Fluor2 = fluor2,
      Similarity = similarity.values
    )

    print( similarity.qc )

    warning.message <- paste(
      "\033[31m",
      "Similarity over 0.95 detected for one or more pairs of fluorophores.",
      "\n\n",
      "Check the printed table in the console for problematic combinations. If both",
      "Fluor1 and Fluor2 are fluorophores, manually inspect the controls to confirm",
      "they have been prepared correctly. Check the fcs_control_file to be sure you",
      "have set it up properly. If one of the pair is AF, the other likely has",
      "minimal signal. In this case, run clean.controls and set use.clean.expr to TRUE.",
      "If you have already done that, manually inspect the control for real signal.",
      "\033[0m"
    )

    message( "\033[33m", paste( strwrap( warning.message, width = 80 ), collapse = "\n" ), "\033[0m" )
  }

  # condition number QC on mixing matrix
  if ( check.condition ) {
    condition.number <- calculate.condition.number( marker.spectra )
    condition.limit <- max( nrow( marker.spectra ), .CONDITION.NUMBER.WARNING.MIN )
    if ( condition.number > condition.limit ) {
      warning(
        sprintf(
          paste(
            "Mixing matrix (spectra) condition number (%.2f) exceeds %d (the number",
            "of fluorophores, or %d for smaller panels). This indicates a poorly",
            "conditioned spectral panel and may result in inaccurate unmixing. Check",
            "for high similarity/collinearity between fluorophore spectra."
          ),
          condition.number, condition.limit, .CONDITION.NUMBER.WARNING.MIN
        ),
        call. = FALSE
      )
    }
  }

  # library reference QC
  tryCatch(
    expr = {
      spectral.reference.plot(
        marker.spectra, asp,
        fluorophore = attr( marker.spectra, "fluorophore" ),
        plot.dir    = asp$figure.spectra.dir,
        filename    = paste0( title, "_spectral_qc_report_", run.timestamp, ".pdf" )
      )
    },
    error = function( e ) {
      message( "Error in plotting fluorophore spectra: ", e$message )
      return( NULL )
    }
  )

  return( marker.spectra )
}

