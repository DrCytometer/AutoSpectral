# spectral_reference_plot.r

#' @title Spectral Reference Plot
#'
#' @description
#' This function plots a comparison between the user's fluorophore spectrum,
#' from `spectra`, and a known reference spectrum (if available) for the same
#' fluorophore. Quality control is performed using cosine similarity between the
#' two spectral profiles.
#'
#' @importFrom ggplot2 ggplot aes geom_line scale_x_continuous labs scale_linetype_manual
#' @importFrom ggplot2 theme_minimal theme element_text scale_color_manual
#'
#' @param spectra Matrix or dataframe containing spectral data. This
#' should be in format fluorophores x detectors. Row names are used to label
#' each trace (e.g. `sample` identifiers, which may disambiguate multiple
#' controls for the same fluorophore) and column names will be used as the
#' detectors (channels).
#' @param fluorophore Optional character vector, the same length and order as
#' `nrow(spectra)`, giving the true fluorophore identity of each row. Used to
#' look up the library reference spectrum and any `comparison.spectra`.
#' Defaults to `rownames(spectra)`, matching the previous behavior when each
#' row already corresponds to a single, uniquely-named fluorophore.
#' @param asp The AutoSpectral parameter list. Used to determine which cytometer
#' produced the data.
#' @param qc.threshold.warn Numeric, default `0.98`. The similarity value to trigger
#' a QC warning.
#' @param qc.threshold.fail Numeric, default `0.90`. The similarity value to trigger
#' a QC failure.
#' @param experiment.control.color Color for the line representing the user's
#' fluorophore spectrum from the single-stained reference control. Default is
#' `black`.
#' @param library.reference.color Color for the line representing the library
#' reference standard fluorophore spectrum. Default is `"blue"`.
#' @param comparison.color Color for the optional comparison spectrum. Default
#' is `"red"`.
#' @param experiment.line.type Line style for the line representing the user's
#' fluorophore spectrum from the single-stained reference control. Default is
#' `"solid"`.
#' @param library.line.type Line style for the line representing the library
#' reference standard fluorophore spectrum. Default is `"dotted"`.
#' @param comparison.line.type Line style for the line representing the optional
#' comparison spectrum. Default is `"dashed"`.
#' @param pass.color Color to label similarity values above the `qc.threshold.warn`,
#' i.e., fluorophores passing QC. Default is `darkgreen`.
#' @param warn.color Color to label similarity values above the `qc.threshold.fail`
#' but below the `qc.threshold.warn`, i.e., fluorophores in a potentially
#' problematic zone. Default is `darkorange`.
#' @param fail.color Color to label similarity values below the `qc.threshold.fail`,
#' i.e., fluorophores failing QC. Default is `red`.
#' @param linewidth Width of the line for the spectral traces. Default is `1`.
#' @param plot.dir Directory where the files will be saved.
#' Default is `./figure_spectra`.
#' @param filename Name for the output PDF file. Default is `spectral_qc_report.pdf`.
#' @param comparison.spectra Optional matrix of additional spectral profiles to
#' be plotted as comparisons. Used for `get.spectra.automated` for legacy fallback.
#' @param comparison.label Optional character string, default `"Pre-refinement"`,
#' for the `comparison.spectra`.
#' @param highlight.fluors Optional numeric for differentiating comparison fluors
#' in the plots with the "refined" tag.
#'
#' @param color.by.laser Logical, default `TRUE`. Colour the detector axis
#'   labels by excitation laser (from `cytometer_database.csv`). Falls back to
#'   black labels if the detectors do not all map to the instrument's detectors.
#' @return None. Plots are saved to a PDF in `plot.dir`.
#'
#' @export

spectral.reference.plot <- function(
    spectra,
    asp,
    fluorophore = rownames( spectra ),
    qc.threshold.warn = 0.98,
    qc.threshold.fail = 0.90,
    experiment.control.color = "black",
    library.reference.color = "blue",
    comparison.color = "red",
    experiment.line.type = "solid",
    library.line.type = "dotted",
    comparison.line.type = "dashed",
    pass.color = "darkgreen",
    warn.color = "darkorange",
    fail.color = "red",
    linewidth = 1,
    plot.dir = "./figure_spectra",
    filename = "spectral_qc_report.pdf",
    comparison.spectra = NULL,
    comparison.label = "Pre-refinement",
    highlight.fluors = character( 0L ),
    color.by.laser = TRUE
) {

  # which cytometer is being used, its QC thresholds and library spectra
  cyt <- .reference.library.cytometer( asp )
  thresholds <- .spectral.qc.thresholds( asp, qc.threshold.warn, qc.threshold.fail )
  detector.names <- colnames( spectra )
  reference.fluors <- .reference.library.spectra( asp, detector.names )

  # match to fluorophores in spectra, excluding AF. `fluorophores` (sample
  # identifiers) are used for display and to index `spectra`; `ref.lookup`
  # (true dye identity) is used to find the matching library/comparison
  # spectrum, so multiple controls sharing a fluorophore each compare against
  # the same reference
  keep.row     <- rownames( spectra ) != "AF"
  fluorophores <- rownames( spectra )[ keep.row ]
  ref.lookup   <- fluorophore[ keep.row ]
  ref.plots <- list()

  # summary data frame of cosine similarity QC values
  qc <- .spectral.qc.table( spectra[ keep.row, , drop = FALSE ], reference.fluors, ref.lookup, thresholds )
  summary.df <- qc[ , c( "Fluorophore", "Similarity", "Status" ) ]

  # laser-coloured detector labels (same for every fluorophore)
  laser.labels <- .laser.axis.labels(
    x = seq_along( detector.names ), labels = detector.names, asp = asp,
    color.by.laser = color.by.laser, angle = 45, hjust = 1, vjust = 1
  )
  label.clip <- if ( laser.labels$mapped ) "off" else "on"

  # for loop, generate all plots
  for ( i in seq_along( fluorophores ) ) {

    f <- fluorophores[ i ]
    ref.f <- ref.lookup[ i ]
    simil.value <- qc$similarity[ i ]
    simil.color <- switch( qc$Status[ i ], PASS = pass.color, WARNING = warn.color, FAIL = fail.color, "black" )
    lib.spec <- if ( ref.f %in% rownames( reference.fluors ) ) reference.fluors[ ref.f, ] else rep( NA, ncol( spectra ) )

    # Optional: comparison (automated pre-legacy) spectrum for this fluorophore
    has.comparison <- !is.null( comparison.spectra ) &&
      ref.f %in% rownames( comparison.spectra ) &&
      ref.f %in% highlight.fluors

    comp.spec <- if ( has.comparison ) comparison.spectra[ ref.f, ] else rep( NA_real_, ncol( spectra ) )

    plot.df <- data.frame(
      detector.n  = seq_len( ncol( spectra ) ),
      detector    = factor( detector.names, levels = detector.names ),
      experiment  = spectra[ f, ],
      library     = lib.spec,
      comparison  = comp.spec
    )

    refined.tag <- if ( f %in% highlight.fluors ) " [REFINED]" else ""
    qc.text <- if ( is.na( simil.value ) ) {
      paste0( "No Reference Available", refined.tag )
    } else {
      paste0( "Cosine Similarity: ", round( simil.value, 4 ), refined.tag )
    }

    color.values    <- c( "Experiment" = experiment.control.color,
                          "Library Reference" = library.reference.color )
    linetype.values <- c( "Experiment" = experiment.line.type,
                          "Library Reference" = library.line.type )

    if ( has.comparison ) {
      color.values[[ comparison.label ]]    <- comparison.color
      linetype.values[[ comparison.label ]] <- comparison.line.type
    }

    p <- ggplot( plot.df, aes( x = detector.n ) ) +
      geom_line(
        aes( y = experiment, color = "Experiment", linetype = "Experiment" ),
        linewidth = linewidth, na.rm = TRUE
      ) +
      geom_line(
        aes( y = library, color = "Library Reference", linetype = "Library Reference" ),
        linewidth = linewidth, na.rm = TRUE
      )

    if ( has.comparison )
      p <- p + geom_line(
        aes( y = comparison,
             color    = comparison.label,
             linetype = comparison.label ),
        linewidth = linewidth, na.rm = TRUE
      )

    # create and store plot
    ref.plots[[ f ]] <- p +
      scale_x_continuous( breaks = plot.df$detector.n, labels = plot.df$detector ) +
      scale_color_manual(   name = f, values = color.values    ) +
      scale_linetype_manual( name = f, values = linetype.values ) +
      labs(
        title    = f,
        subtitle = qc.text,
        x        = "Detector",
        y        = "Intensity"
      ) +
      theme_minimal() +
      theme(
        axis.text.x    = element_text( angle = 45, hjust = 1 ),
        plot.subtitle  = element_text( color = simil.color, face = "bold" ),
        legend.position = "top"
      ) +
      coord_cartesian( clip = label.clip ) +
      laser.labels$components
  }

  # console output
  cat( "\n--- Spectral QC Compared to Library References ---\n" )
  cat( "Note: This report is for guidance only. Spectra are expected to vary by\n" )
  cat( "instrument and protocol; minor deviations from library references are normal.\n" )
  if ( isTRUE( cyt == "ID7000" ) ) {
    cat( "ID7000: thresholds relaxed (warn < 0.85, fail < 0.70) due to variable detector voltages.\n" )
  }
  cat( "\n" )
  print( summary.df )
  cat( "---------------------------\n" )


  # save to pdf
  if ( !dir.exists( plot.dir ) ) dir.create( plot.dir, recursive = TRUE )
  pdf.path <- file.path( plot.dir, filename )

  # A4 landscape PDF for QC summary
  grDevices::pdf( pdf.path, width = 11.7, height = 8.3 )

  # split into multiple pages if there are many fluorophores
  n.fluors <- nrow( summary.df )
  pages <- split( 1:n.fluors, ceiling( seq_along( 1:n.fluors ) / 20 ) )

  id7000.note <- isTRUE( cyt == "ID7000" )
  guidance.text <- paste0(
    "This QC report is for guidance only. Spectra are expected to vary somewhat",
    " by instrument and protocol; minor deviations from library references are normal.",
    if ( id7000.note )
      " Note: thresholds are relaxed for the ID7000 because detector voltages are not standardised."
    else
      ""
  )

  for( idx in seq_along( pages ) ) {
    grid::grid.newpage()
    grid::grid.text(
      "Spectral QC Summary Report",
      y = 0.95,
      gp = grid::gpar( fontsize = 16, fontface = "bold" )
    )

    grid::grid.text(
      guidance.text,
      x   = 0.5,
      y   = 0.91,
      gp  = grid::gpar( fontsize = 8, col = "grey40" ),
      just = "centre"
    )

    # subheader for multi-page reports
    if( length( pages ) > 1 ) {
      grid::grid.text(
        paste( "Page", idx, "of", length( pages ) ),
        y = 0.88,
        gp = grid::gpar( fontsize = 10 )
      )
    }

    y.pos <- seq( 0.84, by = -0.035, length.out = length( pages[[ idx ]] ) + 1 )
    cols <- c( 0.2, 0.5, 0.8 )
    headers <- colnames( summary.df )

    # draw headers
    for( j in 1:3 ) {
      grid::grid.text(
        headers[ j ],
        x = cols[ j ],
        y = y.pos[ 1 ],
        gp = grid::gpar( fontface = "bold" )
      )
    }

    # draw rows for this chunk
    for( i in seq_along( pages[[ idx ]] ) ) {
      row.idx <- pages[[ idx ]][ i ]
      row.y <- y.pos[ i+1 ]
      row.color <- switch(
        summary.df$Status[ row.idx ],
        "PASS" = pass.color,
        "WARNING" = warn.color,
        "FAIL" = fail.color,
        "black"
      )

      grid::grid.text(
        summary.df$Fluorophore[ row.idx ],
        x = cols[ 1 ],
        y = row.y,
        gp = grid::gpar( fontsize = 10 )
      )
      grid::grid.text(
        ifelse( is.na( summary.df$Similarity[ row.idx ] ), "N/A", summary.df$Similarity[ row.idx ] ),
        x = cols[ 2 ],
        y = row.y,
        gp = grid::gpar( fontsize = 10 )
      )
      grid::grid.text(
        summary.df$Status[ row.idx ],
        x = cols[ 3 ],
        y = row.y,
        gp = grid::gpar( col = row.color, fontsize = 10, fontface = "bold" )
      )
    }
  }

  # add the plots
  for ( p in ref.plots ) print( p )
  grDevices::dev.off()

  message( "\033[32mQC Report saved to: ", pdf.path, "\033[0m" )

}


# The cytometer whose reference library is used (the A8 and S8 share one).
.reference.library.cytometer <- function( asp ) {
  cyt <- asp$cytometer
  if ( grepl( "Discover", cyt ) ) cyt <- "Discover"
  cyt
}

# The QC thresholds (warn, fail). The ID7000 has no fixed detector voltage
# standard, so spectral shapes vary more than on fixed-voltage instruments:
# its thresholds are relaxed to at most 0.85 and 0.70.
.spectral.qc.thresholds <- function( asp, warn = 0.98, fail = 0.90 ) {
  if ( isTRUE( .reference.library.cytometer( asp ) == "ID7000" ) ) {
    warn <- min( warn, 0.85 )
    fail <- min( fail, 0.70 )
  }
  c( warn = warn, fail = fail )
}

# The library reference spectra of the cytometer on `detector.names`, each
# scaled to a peak of 1 over those detectors (fluorophores x detectors; NA for
# detectors the library lacks, rows with no matched detector left all NA).
.reference.library.spectra <- function( asp, detector.names ) {
  cyt <- .reference.library.cytometer( asp )
  database.path <- system.file( "extdata", package = "AutoSpectral" )
  library.file <- file.path( database.path, paste0( cyt, "_spectral_reference_library.csv" ) )
  # no library for this cytometer (e.g. the Bigfoot): every fluorophore is
  # reported as having no reference
  if ( !file.exists( library.file ) )
    return( matrix( numeric( 0 ), 0L, length( detector.names ), dimnames = list( NULL, detector.names ) ) )
  reference.fluors <- utils::read.csv( library.file, row.names = 1, check.names = FALSE )

  # CytoStellar's reference library stores base detector names (no -A/-H
  # suffix), since users may acquire either or both; match on the base name
  # for that cytometer instead. Note: match() can return NA for detectors
  # missing from the reference file, and indexing a data.frame's columns
  # with an NA-laden vector throws "undefined columns selected" (unlike a
  # matrix, which tolerates it) -- so the matched matrix is built manually
  # rather than by subsetting reference.fluors[, matched.cols].
  ref.fluor.names <- rownames( reference.fluors )
  ref.cols        <- colnames( reference.fluors )

  # some ID7000 instruments write different laser labels into the channel names;
  # express the library detectors in the spelling used by the acquired channels
  if ( identical( cyt, "ID7000" ) ) ref.cols <- .align.id7000.channels( ref.cols, detector.names )

  base.detector.names <- if ( identical( cyt, "CytoStellar" ) ) sub( "-[AH]$", "", detector.names ) else detector.names
  matched.idx <- match( base.detector.names, ref.cols )
  out <- sapply( matched.idx, function( idx ) {
    if ( is.na( idx ) ) rep( NA_real_, length( ref.fluor.names ) ) else reference.fluors[[ idx ]]
  } )
  out <- matrix( out, nrow = length( ref.fluor.names ) )
  dimnames( out ) <- list( ref.fluor.names, detector.names )

  # re-normalize (rows with no matched detectors at all are left as all-NA)
  out <- t( apply( out, 1, function( x ) {
    mx <- suppressWarnings( max( x, na.rm = TRUE ) )
    if ( !is.finite( mx ) || mx <= 0 ) return( x )
    x / mx
  } ) )
  dimnames( out ) <- list( ref.fluor.names, detector.names )
  out
}

# Cosine similarity of each row of `spectra` to the library spectrum of its
# fluorophore (`fluorophore`, one per row), with the QC status: FAIL below the
# fail threshold, WARNING between the thresholds, otherwise PASS; "No
# Reference Available" when the library has no spectrum for it. Returns
# Fluorophore (row name), Similarity (rounded to 4 places), Status, and
# similarity (unrounded).
.spectral.qc.table <- function( spectra, reference.fluors, fluorophore = rownames( spectra ),
                                thresholds = c( warn = 0.98, fail = 0.90 ) ) {
  n <- nrow( spectra )
  out <- data.frame( Fluorophore = rownames( spectra ), Similarity = rep( NA_real_, n ),
                     Status = rep( "No Reference Available", n ), similarity = rep( NA_real_, n ),
                     stringsAsFactors = FALSE )
  for ( i in seq_len( n ) ) {
    ref.f <- fluorophore[ i ]
    if ( !ref.f %in% rownames( reference.fluors ) ) next
    simil.value <- cosine.similarity( rbind( spectra[ i, ], reference.fluors[ ref.f, ] ) )[ 1, 2 ]
    out$similarity[ i ] <- simil.value
    out$Similarity[ i ] <- round( simil.value, 4 )
    out$Status[ i ] <- if ( !is.na( simil.value ) && simil.value < thresholds[[ "fail" ]] ) "FAIL" else
      if ( !is.na( simil.value ) && simil.value < thresholds[[ "warn" ]] && simil.value > thresholds[[ "fail" ]] ) "WARNING" else
        "PASS"
  }
  out
}
