# review_page.R
#
# Review page: what a run folder holds, whether the run was started from the
# app or from R: its stages, control file issues, sample table, unmixed
# files, spectral QC (each spectrum against the cytometer's library), the
# spillover spread heatmap, the variant terms, the spectral corrections (with
# an Active tick per corrected row, saved to corrections_active.csv for the
# next Start), an interactive biaxial plot of an unmixed file, the figures
# and the model summary.

# The figures of a run folder (images and PDFs outside unmixed/ and
# run_inputs/), with the folder each is in relative to the run folder.
.app.run.figures <- function( dir ) {
  f <- list.files( dir, pattern = "\\.(png|jpe?g|pdf)$", ignore.case = TRUE, recursive = TRUE )
  f <- f[ !grepl( "^(unmixed|run_inputs)/", f ) ]
  if ( !length( f ) ) return( data.frame( file = character( 0 ), group = character( 0 ) ) )
  data.frame( file = f, group = ifelse( dirname( f ) == ".", "(run folder)", dirname( f ) ), stringsAsFactors = FALSE )
}

# A seeded random subsample of at most `n` events of an FCS file.
.app.read.events <- function( path, n, seed ) {
  total <- as.numeric( readFCSheader( path, keyword = "$TOT" )[[ 1 ]] )
  readFCS( path, rows = .subsample.idx( total, n, seed ) )
}

# ---- Spectral QC ----
# As spectral.reference.plot() (the QC report) and Honeychrome's Spectral QC
# viewer: each fluorophore's spectrum against the cytometer's library
# spectrum, by cosine similarity, with its peak detector and the one the
# control file expects (the `channel` column).

.app.spectral.qc <- function( spectra, asp, control.file = NULL ) {
  thresholds <- .spectral.qc.thresholds( asp )
  reference <- .reference.library.spectra( asp, colnames( spectra ) )
  qc <- .spectral.qc.table( spectra, reference, rownames( spectra ), thresholds )
  peak <- colnames( spectra )[ apply( spectra, 1, which.max ) ]
  expected <- rep( NA_character_, nrow( spectra ) )
  if ( !is.null( control.file ) && file.exists( control.file ) ) {
    ct <- tryCatch( utils::read.csv( control.file, stringsAsFactors = FALSE ), error = function( e ) NULL )
    if ( !is.null( ct ) && all( c( "fluorophore", "channel" ) %in% names( ct ) ) )
      expected <- ct$channel[ match( rownames( spectra ), ct$fluorophore ) ]
  }
  expected[ !is.na( expected ) & !nzchar( expected ) ] <- NA_character_
  table <- data.frame( fluorophore = rownames( spectra ), cosine = qc$Similarity, status = qc$Status,
                       peak = peak, expected.peak = expected,
                       peak.match = ifelse( is.na( expected ), "", ifelse( peak == expected, "yes", "no" ) ),
                       stringsAsFactors = FALSE )
  list( table = table, reference = reference, thresholds = thresholds )
}

# The spectrum of `fluorophore` (purple) and its library spectrum (green),
# both scaled to a peak of 1.
.app.cosine.qc.plot <- function( spectra, qc, fluorophore, asp ) {
  det <- colnames( spectra )
  s <- spectra[ fluorophore, ]
  s <- s / max( s )
  ref <- if ( fluorophore %in% rownames( qc$reference ) ) qc$reference[ fluorophore, ] else rep( NA_real_, length( det ) )
  row <- qc$table[ qc$table$fluorophore == fluorophore, ]
  df <- data.frame( n = rep( seq_along( det ), 2 ), value = c( s, ref ),
                    trace = rep( c( "Calculated spectrum", "Reference spectrum" ), each = length( det ) ) )
  subtitle <- paste0( "Cosine: ", if ( is.na( row$cosine ) ) "N/A (no library spectrum)" else
                        sprintf( "%.4f (%s)", row$cosine, row$status ),
                      "   |   peak: ", row$peak,
                      if ( !is.na( row$expected.peak ) ) paste0( " (expected: ", row$expected.peak, ")",
                                                                 if ( row$peak.match == "no" ) "  peak mismatch" else "" ) )
  labels <- .laser.axis.labels( x = seq_along( det ), labels = det, asp = asp,
                                angle = 90, hjust = 1, vjust = 0.5, verbose = FALSE )
  ggplot2::ggplot( df, ggplot2::aes( n, value, colour = trace ) ) +
    ggplot2::geom_line( linewidth = 1, na.rm = TRUE ) +
    ggplot2::scale_colour_manual( NULL, values = c( "Calculated spectrum" = "#a032dc", "Reference spectrum" = "#50c850" ) ) +
    ggplot2::scale_x_continuous( breaks = seq_along( det ), labels = det, expand = c( 0.01, 0.01 ) ) +
    ggplot2::scale_y_continuous( limits = c( 0, 1.02 ) ) +
    ggplot2::labs( title = fluorophore, subtitle = subtitle, x = NULL, y = "Normalised intensity" ) +
    ggplot2::theme_minimal( base_size = 12 ) +
    ggplot2::theme( axis.text.x = ggplot2::element_text( angle = 90, hjust = 1, vjust = 0.5 ),
                    legend.position = "top", panel.grid.minor = ggplot2::element_blank() ) +
    ggplot2::coord_cartesian( clip = if ( labels$mapped ) "off" else "on" ) +
    labels$components
}

# ---- Variant terms ----
# As Honeychrome's Spectral Variants plot: the dye's spectrum (upper panel)
# and, per detector, the SD of the detector noise the noise model predicts
# (yellow, wide bar) and the SD of the learnt term (red, narrow bar), both at
# the brightness the term is judged at (the 99th percentile of the dye's
# positives in its control, `dye.q99`) and in units of the spectrum's peak.
# Noise SD: sqrt( V( a s ) ) / a, with a that brightness, s the spectrum and
# V the noise model's variance. Term SD: sqrt( sum over shapes of shape^2 x
# variance ).

.app.variant.term.parts <- function( model, fluorophore ) {
  vt <- model$variant.terms
  desc <- vt$dyes[ vt$dyes$fluorophore == fluorophore, , drop = FALSE ]
  s <- model$spectra[ fluorophore, ]
  a <- if ( nrow( desc ) ) desc$dye.q99[ 1 ] else 0
  noise.sd <- NULL
  if ( !is.null( model$noise.model ) && isTRUE( a > 0 ) ) {
    noise <- .af.noise.arrays( model$noise.model, desc$particle[ 1 ], model$detectors )
    noise.sd <- sqrt( as.vector( .m2pg.noise.variance( matrix( a * s, nrow = 1 ), noise ) ) ) / a
  }
  term <- vt$terms[[ fluorophore ]]
  term.sd <- if ( is.null( term ) ) NULL else sqrt( colSums( term$shapes^2 * term$var ) )
  notes <- c(
    if ( !is.null( noise.sd ) ) sprintf( "SDs at the 99th percentile of the positives in %s (%s).", desc$file[ 1 ],
                                         format( round( a ), big.mark = "," ) ) else
      if ( is.null( model$noise.model ) ) "No noise model: the detector noise is not drawn." else
        "No brightness recorded for this dye: the detector noise is not drawn.",
    if ( !is.null( term ) ) sprintf( "Term: %d shape(s), rho_q99 %.1f.", length( term$var ), desc$rho.q99[ 1 ] ) else
      paste0( "No term: ", if ( nrow( desc ) && nzchar( desc$reason[ 1 ] ) ) desc$reason[ 1 ] else "none learnt", "." ) )
  list( spectrum = s, noise.sd = noise.sd, term.sd = term.sd, notes = notes )
}

.app.variant.term.plot <- function( model, fluorophore, asp ) {
  parts <- .app.variant.term.parts( model, fluorophore )
  det <- names( parts$spectrum )
  if ( is.null( det ) ) det <- model$detectors
  n <- seq_along( det )
  panels <- c( "Spectrum", "SD (fraction of peak)" )
  spec <- data.frame( n = n, value = parts$spectrum, panel = factor( panels[ 1 ], panels ) )
  bars <- rbind(
    if ( !is.null( parts$noise.sd ) ) data.frame( n = n, value = parts$noise.sd, what = "Detector noise SD", width = 0.8 ),
    if ( !is.null( parts$term.sd ) ) data.frame( n = n, value = parts$term.sd, what = "Learnt term SD", width = 0.4 ) )
  labels <- .laser.axis.labels( x = n, labels = det, asp = asp, angle = 90, hjust = 1, vjust = 0.5,
                                facet = data.frame( panel = factor( panels[ 2 ], panels ) ), verbose = FALSE )
  p <- ggplot2::ggplot() +
    ggplot2::geom_line( data = spec, ggplot2::aes( n, value ), colour = "#1f2d3d", linewidth = 1 )
  if ( !is.null( bars ) ) {
    bars$panel <- factor( panels[ 2 ], panels )
    bars$what <- factor( bars$what, c( "Detector noise SD", "Learnt term SD" ) )
    p <- p + ggplot2::geom_tile( data = bars, ggplot2::aes( x = n, y = value / 2, height = value, width = width, fill = what ),
                                 colour = "grey20", linewidth = 0.2 ) +
      ggplot2::scale_fill_manual( NULL, values = c( "Detector noise SD" = "#f2c12e", "Learnt term SD" = "#d7301f" ), drop = TRUE )
  }
  p + ggplot2::facet_grid( panel ~ ., scales = "free_y", switch = "y" ) +
    ggplot2::scale_x_continuous( breaks = n, labels = det, expand = c( 0.01, 0.01 ) ) +
    ggplot2::labs( title = fluorophore, subtitle = paste( parts$notes, collapse = "\n" ), x = NULL, y = NULL ) +
    ggplot2::theme_minimal( base_size = 12 ) +
    ggplot2::theme( axis.text.x = ggplot2::element_text( angle = 90, hjust = 1, vjust = 0.5 ),
                    strip.placement = "outside", legend.position = "top",
                    panel.grid.minor = ggplot2::element_blank(), panel.spacing = grid::unit( 1, "lines" ) ) +
    ggplot2::coord_cartesian( clip = if ( labels$mapped ) "off" else "on" ) +
    labels$components
}

# The table of the variant terms: one row per dye.
.app.variant.term.table <- function( model ) {
  d <- model$variant.terms$dyes
  data.frame( fluorophore = d$fluorophore, control = d$file, particle = d$particle, events = d$events,
              term = ifelse( d$term, "yes", "no" ), shapes = d$shapes, rho.q99 = round( d$rho.q99, 1 ),
              var.angle = round( d$var.angle, 1 ), reason = d$reason, stringsAsFactors = FALSE )
}

# ---- Spectral correction ----

# The ticks the run will use: corrections_active.csv when it lists a row,
# else the model's flag.
.app.correction.ticks <- function( model, dir ) {
  tab <- .correction.active.table( model )
  if ( is.null( tab ) ) return( NULL )
  f <- file.path( dir, .RUN.ACTIVE.FILE )
  saved <- if ( file.exists( f ) ) tryCatch( utils::read.csv( f, stringsAsFactors = FALSE ), error = function( e ) NULL )
  if ( !is.null( saved ) && all( c( "group", "fluorophore", "active" ) %in% names( saved ) ) ) {
    hit <- match( paste( tab$group, tab$fluorophore ), paste( saved$group, saved$fluorophore ) )
    tab$active[ !is.na( hit ) ] <- as.logical( saved$active[ hit[ !is.na( hit ) ] ] )
  }
  tab
}

# A corrected row against its base row, both scaled to a peak of 1.
.app.correction.plot <- function( model, group, fluorophore, asp ) {
  det <- model$detectors
  base <- model$spectra[ fluorophore, ]
  corrected <- model$corrections$groups[[ group ]]$spectra[ fluorophore, ]
  df <- data.frame( n = rep( seq_along( det ), 2 ), value = c( base / max( base ), corrected / max( corrected ) ),
                    trace = rep( c( "Base spectrum", "Corrected spectrum" ), each = length( det ) ) )
  angle <- .sc.row.angle( base, corrected )
  labels <- .laser.axis.labels( x = seq_along( det ), labels = det, asp = asp, angle = 90, hjust = 1, vjust = 0.5,
                                verbose = FALSE )
  ggplot2::ggplot( df, ggplot2::aes( n, value, colour = trace ) ) +
    ggplot2::geom_line( linewidth = 1 ) +
    ggplot2::scale_colour_manual( NULL, values = c( "Base spectrum" = "grey55", "Corrected spectrum" = "#d6604d" ) ) +
    ggplot2::scale_x_continuous( breaks = seq_along( det ), labels = det, expand = c( 0.01, 0.01 ) ) +
    ggplot2::scale_y_continuous( limits = c( 0, 1.02 ) ) +
    ggplot2::labs( title = fluorophore, subtitle = sprintf( "Group %s: %.2f degrees from the base spectrum", group, angle ),
                   x = NULL, y = "Normalised intensity" ) +
    ggplot2::theme_minimal( base_size = 12 ) +
    ggplot2::theme( axis.text.x = ggplot2::element_text( angle = 90, hjust = 1, vjust = 0.5 ),
                    legend.position = "top", panel.grid.minor = ggplot2::element_blank() ) +
    ggplot2::coord_cartesian( clip = if ( labels$mapped ) "off" else "on" ) +
    labels$components
}

# ---- Page ----

review.page.ui <- function( id ) {
  ns <- NS( id )
  plot.card <- function( title, dot, ... ) div( class = "as-card", div( class = "as-card-header", span( class = dot ), title ), ... )
  div( class = "as-outer",
       div( class = "as-sidebar",
            div( class = "as-section-label", "Run folder" ),
            shinyFiles::shinyDirButton( ns( "run_dir" ), label = "Choose a run folder",
                                        title = "Select a run folder", class = "btn-dir" ),
            div( class = "dir-display", textOutput( ns( "run_dir_display" ) ) ),
            selectInput( ns( "recent" ), "Recent runs", choices = c( "(choose)" = "" ) ),
            hr( class = "as-hr" ),
            div( class = "as-section-label", "Instructions" ),
            tags$ul( class = "as-instructions",
                     tags$li( "Open any run folder, from the app or from run.autospectral() in R. A run going on is followed as it writes." ),
                     tags$li( "Spectral QC compares each spectrum with the cytometer's library spectrum (cosine similarity); click a row or pick a fluorophore to plot it." ),
                     tags$li( "Variant terms: per detector, the noise the noise model predicts and the spread the dye's learnt term adds, at the dye's brightness." ),
                     tags$li( paste( "Spectral correction: each group's corrected rows, with what phase two decided for every row phase one",
                                     "changed. Untick a row and save to unmix the group's files with its base row; Start on the Run page",
                                     "then unmixes those files again." ) ),
                     tags$li( paste( "Biaxial: pick the file and the two channels. Drag an axis to change its scale: near zero to widen",
                                     "or narrow the linear region, towards the top to rescale. Double-click an axis to reset it." ) ),
                     tags$li( "Figures are listed by the folder the step saved them in; PDFs open in a new browser tab." ) )
       ),
       div( class = "as-main",
            div( class = "as-card",
                 div( class = "as-card-header", span( class = "dot" ), textOutput( ns( "status_title" ), inline = TRUE ) ),
                 div( class = "as-dt-wrapper as-resizable", DT::DTOutput( ns( "stages_table" ) ) ),
                 uiOutput( ns( "issues_ui" ) ) ),
            plot.card( "Samples", "dot", div( class = "as-dt-wrapper as-resizable", DT::DTOutput( ns( "samples_table" ) ) ) ),
            plot.card( "Unmixed files", "dot", div( class = "as-dt-wrapper as-resizable", DT::DTOutput( ns( "files_table" ) ) ) ),
            plot.card( "Spectral QC", "dot dot-green",
                       div( class = "as-dt-wrapper as-resizable as-resizable-short", DT::DTOutput( ns( "qc_table" ) ) ),
                       uiOutput( ns( "qc_note" ) ),
                       selectInput( ns( "qc_fluor" ), "Fluorophore", choices = character( 0 ), width = "260px" ),
                       plotOutput( ns( "qc_plot" ), height = "360px" ) ),
            plot.card( "Spillover spread", "dot dot-amber",
                       uiOutput( ns( "spread_note" ) ),
                       plotOutput( ns( "spread_plot" ), height = "460px", width = "560px" ) ),
            plot.card( "Variant terms", "dot dot-violet",
                       div( class = "as-dt-wrapper as-resizable as-resizable-short", DT::DTOutput( ns( "terms_table" ) ) ),
                       selectInput( ns( "term_fluor" ), "Fluorophore", choices = character( 0 ), width = "260px" ),
                       plotOutput( ns( "term_plot" ), height = "460px" ) ),
            plot.card( "Spectral correction", "dot dot-amber",
                       uiOutput( ns( "correction_note" ) ),
                       selectInput( ns( "correction_group" ), "Group", choices = character( 0 ), width = "300px" ),
                       div( class = "as-dt-wrapper as-resizable as-resizable-short", DT::DTOutput( ns( "correction_table" ) ) ),
                       checkboxGroupInput( ns( "correction_active" ), "Used when unmixing the group's files", choices = character( 0 ),
                                           inline = TRUE ),
                       actionButton( ns( "correction_save" ), "Save the ticks", class = "btn-tool" ),
                       selectInput( ns( "correction_fluor" ), "Fluorophore", choices = character( 0 ), width = "260px" ),
                       plotOutput( ns( "correction_plot" ), height = "360px" ) ),
            plot.card( "Biaxial plot", "dot dot-violet",
                       div( class = "as-biaxial-controls",
                            selectInput( ns( "plot_file" ), "Unmixed file", choices = c( "(choose)" = "" ), width = "300px" ),
                            selectInput( ns( "plot_x" ), "x", choices = character( 0 ), width = "170px" ),
                            selectInput( ns( "plot_y" ), "y", choices = character( 0 ), width = "170px" ),
                            numericInput( ns( "plot_events" ), "Events", value = 50000, min = 1000, step = 10000, width = "120px" ) ),
                       div( id = ns( "biaxial" ), class = "as-biaxial", tags$canvas( width = 600, height = 560 ) ),
                       div( class = "row-editor-hint", id = ns( "biaxial_info" ) ) ),
            div( class = "as-card",
                 div( class = "as-card-header", span( class = "dot" ), "Figures" ),
                 selectInput( ns( "figure_group" ), NULL, choices = character( 0 ), width = "420px" ),
                 uiOutput( ns( "figures_ui" ) ) ),
            div( class = "as-card",
                 tags$details( class = "as-notes",
                               tags$summary( class = "as-card-header as-notes-summary", span( class = "dot dot-green" ), "Model" ),
                               div( class = "as-check-output", textOutput( ns( "model_text" ), container = pre ) ) ) )
       )
  )
}

# `run.dir`: the app's current run folder (reactiveVal, shared with Run).
review.page.server <- function( id, cytometer, run.dir ) {
  moduleServer( id, function( input, output, session ) {

    roots <- .app.roots()
    shinyFiles::shinyDirChoose( input, "run_dir", roots = roots, session = session, allowDirCreate = FALSE )
    state <- .app.run.poller( run.dir )
    prefix <- reactiveVal( NULL )

    observe( {
      runs <- .app.recent.runs()
      updateSelectInput( session, "recent", choices = c( "(choose)" = "", stats::setNames( runs, runs ) ),
                         selected = if ( !is.null( run.dir() ) && run.dir() %in% runs ) run.dir() else "" )
    } )
    observeEvent( input$run_dir, {
      p <- shinyFiles::parseDirPath( roots, input$run_dir )
      if ( length( p ) ) run.dir( normalizePath( as.character( p ) ) )
    } )
    observeEvent( input$recent, if ( nzchar( input$recent ) && !identical( input$recent, run.dir() ) ) run.dir( input$recent ) )
    output$run_dir_display <- renderText( if ( is.null( run.dir() ) ) "No run folder chosen" else run.dir() )

    # The run folder is served read-only to the browser for its figures.
    observeEvent( run.dir(), {
      d <- run.dir()
      req( d, dir.exists( d ) )
      p <- paste0( "run_", gsub( "[^A-Za-z0-9]", "_", d ) )
      addResourcePath( p, d )
      prefix( p )
      .app.remember.run( d )
    } )

    asp <- reactive( {
      req( cytometer() )
      suppressMessages( get.autospectral.param( .CYTOMETER.CHOICES[[ cytometer() ]] ) )
    } )

    output$status_title <- renderText( {
      st <- state()
      if ( is.null( st ) ) "Stages" else paste0( "Stages: ", st$overall )
    } )
    output$stages_table <- DT::renderDT( {
      st <- state()
      req( st, !is.null( st$stages ), nrow( st$stages ) > 0 )
      DT::datatable( st$stages[ , c( "stage", "status", "seconds", "started", "finished", "messages" ) ],
                     rownames = FALSE, selection = "none", options = list( dom = "t", paging = FALSE, ordering = FALSE ),
                     class = "stripe hover compact" )
    } )
    output$issues_ui <- renderUI( {
      st <- state()
      req( run.dir() )
      f <- file.path( run.dir(), "control_file_issues.csv" )
      if ( !file.exists( f ) ) return( NULL )
      x <- tryCatch( utils::read.csv( f, stringsAsFactors = FALSE ), error = function( e ) NULL )
      if ( is.null( x ) || !nrow( x ) ) return( NULL )
      tagList( div( class = "as-subhead", "Control file issues" ),
               tags$ul( lapply( unique( paste0( x$severity, ": ", x$message ) ), tags$li ) ) )
    } )
    output$samples_table <- DT::renderDT( {
      st <- state()
      req( run.dir() )
      f <- file.path( run.dir(), "samples.csv" )
      req( file.exists( f ) )
      x <- utils::read.csv( f, stringsAsFactors = FALSE )
      x$file <- basename( x$file )
      DT::datatable( x, rownames = FALSE, selection = "none", options = list( dom = "ft", paging = FALSE ),
                     class = "stripe hover compact" )
    } )
    output$files_table <- DT::renderDT( {
      st <- state()
      req( st, !is.null( st$files ), nrow( st$files ) > 0 )
      DT::datatable( st$files[ , c( "file", "folder", "status", "events", "seconds", "output", "messages" ) ],
                     rownames = FALSE, selection = "none", options = list( dom = "ft", paging = FALSE ),
                     class = "stripe hover compact" )
    } )

    # ---- Model ----
    # Read again only when the model file changes.
    model <- reactive( {
      st <- state()
      req( st, !is.na( st$model ), file.exists( st$model ) )
      file.mtime( st$model )
      tryCatch( readRDS( st$model ), error = function( e ) e )
    } )
    model.ok <- reactive( {
      m <- model()
      req( inherits( m, "autospectral.model" ) )
      m
    } )
    output$model_text <- renderText( {
      m <- model()
      if ( inherits( m, "error" ) ) return( paste( "The model could not be read:", conditionMessage( m ) ) )
      paste( utils::capture.output( print( m ) ), collapse = "\n" )
    } )

    # ---- Spectral QC ----
    control.file <- reactive( {
      req( run.dir() )
      f <- file.path( run.dir(), .RUN.SETTINGS.FILE )
      s <- if ( file.exists( f ) ) tryCatch( readRDS( f ), error = function( e ) NULL ) else NULL
      s$args$control.def.file
    } )
    qc <- reactive( {
      m <- model.ok()
      req( !is.null( m$spectra ), nrow( m$spectra ) > 0 )
      tryCatch( .app.spectral.qc( m$spectra, asp(), control.file() ), error = function( e ) e )
    } )
    output$qc_table <- DT::renderDT( {
      q <- qc()
      req( !inherits( q, "error" ) )
      dt <- DT::datatable( q$table, rownames = FALSE, selection = list( mode = "single", target = "row" ),
                           options = list( dom = "t", paging = FALSE, ordering = FALSE ), class = "stripe hover compact" )
      DT::formatStyle( dt, "status", fontWeight = "600",
                       color = DT::styleEqual( c( "PASS", "WARNING", "FAIL" ), c( "#1a7f37", "#d97706", "#c0392b" ) ) )
    } )
    output$qc_note <- renderUI( {
      q <- qc()
      if ( inherits( q, "error" ) ) return( p( class = "row-editor-hint", "Spectral QC failed: ", conditionMessage( q ) ) )
      p( class = "row-editor-hint",
         sprintf( paste( "Cosine similarity to the %s library spectrum: PASS at %.2f or more, WARNING down to %.2f, FAIL below.",
                         "For guidance only: spectra vary somewhat by instrument and protocol." ),
                  cytometer(), q$thresholds[[ "warn" ]], q$thresholds[[ "fail" ]] ) )
    } )
    observe( {
      q <- qc()
      req( !inherits( q, "error" ) )
      fl <- q$table$fluorophore
      cur <- isolate( input$qc_fluor )
      updateSelectInput( session, "qc_fluor", choices = fl, selected = if ( length( cur ) && cur %in% fl ) cur else fl[ 1 ] )
    } )
    observeEvent( input$qc_table_rows_selected, {
      q <- qc()
      updateSelectInput( session, "qc_fluor", selected = q$table$fluorophore[ input$qc_table_rows_selected ] )
    } )
    output$qc_plot <- renderPlot( {
      q <- qc()
      req( !inherits( q, "error" ), input$qc_fluor %in% q$table$fluorophore )
      .app.cosine.qc.plot( model.ok()$spectra, q, input$qc_fluor, asp() )
    } )

    # ---- Spillover spread ----
    spread <- reactive( {
      req( run.dir() )
      state()
      f <- file.path( run.dir(), "spillover_spread.rds" )
      req( file.exists( f ) )
      file.mtime( f )
      x <- tryCatch( readRDS( f ), error = function( e ) NULL )
      req( !is.null( x$spillover.spread ) )
      x$spillover.spread
    } )
    output$spread_note <- renderUI( {
      ss <- spread()
      zero <- rownames( ss )[ apply( ss, 1, function( r ) all( r[ !is.na( r ) ] == 0 ) ) ]
      tagList(
        p( class = "row-editor-hint", paste( "Each row is the spread a fluorophore (row) adds to the others (columns),",
                                             "scaled to unit length per row; the diagonal is blank." ) ),
        if ( length( zero ) )
          p( class = "row-editor-hint", style = "color:#c0392b",
             paste0( "No measurable spread from: ", paste( zero, collapse = ", " ), " (every entry fitted at 0)." ) ) )
    } )
    output$spread_plot <- renderPlot( {
      ss <- spread()
      spectral.heatmap( .spread.display.matrix( ss ), title = "Spillover spread", legend.label = "Normalized spread",
                        color.palette = "magma", save = FALSE )
    } )

    # ---- Variant terms ----
    observe( {
      m <- model.ok()
      req( !is.null( m$variant.terms ) )
      fl <- m$variant.terms$dyes$fluorophore
      cur <- isolate( input$term_fluor )
      first <- fl[ m$variant.terms$dyes$term ][ 1 ]
      updateSelectInput( session, "term_fluor", choices = fl,
                         selected = if ( length( cur ) && cur %in% fl ) cur else if ( !is.na( first ) ) first else fl[ 1 ] )
    } )
    output$terms_table <- DT::renderDT( {
      m <- model.ok()
      validate( need( !is.null( m$variant.terms ), "This run learnt no variant terms." ) )
      DT::datatable( .app.variant.term.table( m ), rownames = FALSE, selection = list( mode = "single", target = "row" ),
                     options = list( dom = "t", paging = FALSE, ordering = FALSE ), class = "stripe hover compact" )
    } )
    observeEvent( input$terms_table_rows_selected, {
      m <- model.ok()
      updateSelectInput( session, "term_fluor", selected = m$variant.terms$dyes$fluorophore[ input$terms_table_rows_selected ] )
    } )
    output$term_plot <- renderPlot( {
      m <- model.ok()
      req( !is.null( m$variant.terms ), input$term_fluor %in% rownames( m$spectra ) )
      .app.variant.term.plot( m, input$term_fluor, asp() )
    } )

    # ---- Spectral correction ----
    ticks <- reactiveVal( NULL )
    observe( {
      m <- model.ok()
      req( run.dir() )
      ticks( .app.correction.ticks( m, run.dir() ) )
    } )
    observe( {
      m <- model.ok()
      g <- names( m$corrections$groups )
      cur <- isolate( input$correction_group )
      updateSelectInput( session, "correction_group", choices = g, selected = if ( length( cur ) && cur %in% g ) cur else g[ 1 ] )
    } )
    output$correction_note <- renderUI( {
      m <- model.ok()
      if ( is.null( m$corrections ) || !length( m$corrections$groups ) )
        return( p( class = "row-editor-hint", "This run made no spectral correction (no correction group)." ) )
      g <- m$corrections$groups[[ req( input$correction_group ) ]]
      req( g )
      p( class = "row-editor-hint", sprintf(
        "%d file(s), %s events, unstained %s; %d round(s), %s. Corrected rows are used only when ticked.",
        length( g$samples ), format( sum( g$events ), big.mark = "," ), basename( g$unstained ), g$smooth.rounds,
        g$stop.reason ) )
    } )
    output$correction_table <- DT::renderDT( {
      m <- model.ok()
      g <- m$corrections$groups[[ req( input$correction_group ) ]]
      req( g, !is.null( g$table ) )
      x <- g$table
      x$angle <- round( x$angle, 2 )
      x$phase.one.angle <- round( x$phase.one.angle, 2 )
      DT::datatable( x, rownames = FALSE, selection = list( mode = "single", target = "row" ),
                     options = list( dom = "t", paging = FALSE, ordering = FALSE ), class = "stripe hover compact" )
    } )
    observe( {
      tk <- ticks()
      req( tk, input$correction_group )
      mine <- tk[ tk$group == input$correction_group, , drop = FALSE ]
      updateCheckboxGroupInput( session, "correction_active", choices = mine$fluorophore,
                                selected = mine$fluorophore[ mine$active ], inline = TRUE )
      cur <- isolate( input$correction_fluor )
      updateSelectInput( session, "correction_fluor", choices = mine$fluorophore,
                         selected = if ( length( cur ) && cur %in% mine$fluorophore ) cur else mine$fluorophore[ 1 ] )
    } )
    observeEvent( input$correction_table_rows_selected, {
      m <- model.ok()
      g <- m$corrections$groups[[ req( input$correction_group ) ]]
      f <- g$table$fluorophore[ input$correction_table_rows_selected ]
      if ( f %in% g$fluorophores$fluorophore ) updateSelectInput( session, "correction_fluor", selected = f )
    } )
    observeEvent( input$correction_save, {
      tk <- ticks()
      req( tk, input$correction_group, run.dir() )
      mine <- tk$group == input$correction_group
      tk$active[ mine ] <- tk$fluorophore[ mine ] %in% input$correction_active
      ok <- tryCatch( {
        utils::write.csv( tk, file.path( run.dir(), .RUN.ACTIVE.FILE ), row.names = FALSE )
        TRUE
      }, error = function( e ) FALSE )
      ticks( tk )
      showNotification( if ( ok ) "Ticks saved. Start the run again to unmix the group's files with them." else
        "The ticks could not be saved in the run folder.", type = if ( ok ) "message" else "error", duration = 8 )
    } )
    output$correction_plot <- renderPlot( {
      m <- model.ok()
      g <- m$corrections$groups[[ req( input$correction_group ) ]]
      req( g, input$correction_fluor %in% g$fluorophores$fluorophore )
      .app.correction.plot( m, input$correction_group, input$correction_fluor, asp() )
    } )

    # ---- Figures ----
    figures <- reactive( {
      st <- state()
      req( run.dir() )
      .app.run.figures( run.dir() )
    } )
    observe( {
      g <- unique( figures()$group )
      cur <- isolate( input$figure_group )
      updateSelectInput( session, "figure_group", choices = g,
                         selected = if ( length( cur ) && cur %in% g ) cur else g[ 1 ] )
    } )
    output$figures_ui <- renderUI( {
      f <- figures()
      req( nrow( f ), prefix(), input$figure_group )
      f <- f[ f$group == input$figure_group, , drop = FALSE ]
      url <- function( x ) paste0( prefix(), "/", paste( vapply( strsplit( x, "/" )[[ 1 ]], utils::URLencode, character( 1 ),
                                                               reserved = TRUE ), collapse = "/" ) )
      is.pdf <- grepl( "\\.pdf$", f$file, ignore.case = TRUE )
      tagList(
        if ( any( is.pdf ) ) tags$ul( lapply( f$file[ is.pdf ], function( x )
          tags$li( tags$a( href = url( x ), target = "_blank", basename( x ) ) ) ) ),
        div( class = "as-gallery", lapply( f$file[ !is.pdf ], function( x )
          tags$figure( tags$a( href = url( x ), target = "_blank", tags$img( src = url( x ), loading = "lazy" ) ),
                       tags$figcaption( basename( x ) ) ) ) ) )
    } )

    # ---- Biaxial plot ----
    # The events of the chosen file are read once per file and event count;
    # the two channels are sent to the browser, which draws them (biaxial.js)
    # with a logicle scale per channel that the axis drags change.
    observe( {
      st <- state()
      out <- if ( is.null( st$files ) ) character( 0 ) else st$files$output[ st$files$status %in% c( "done", "reused" ) ]
      out <- out[ !is.na( out ) & file.exists( out ) ]
      cur <- isolate( input$plot_file )
      updateSelectInput( session, "plot_file", choices = c( "(choose)" = "", stats::setNames( out, basename( out ) ) ),
                         selected = if ( length( cur ) && cur %in% out ) cur else "" )
    } )
    observeEvent( input$plot_file, {
      req( nzchar( input$plot_file ) )
      ch <- colnames( readFCS( input$plot_file, start.row = 1, end.row = 1 ) )
      ch <- ch[ !grepl( "^(Time|TIME|FSC|SSC)", ch ) ]
      keep.x <- isolate( input$plot_x )
      keep.y <- isolate( input$plot_y )
      updateSelectInput( session, "plot_x", choices = ch, selected = if ( isTRUE( keep.x %in% ch ) ) keep.x else ch[ 1 ] )
      updateSelectInput( session, "plot_y", choices = ch,
                         selected = if ( isTRUE( keep.y %in% ch ) ) keep.y else ch[ min( 2, length( ch ) ) ] )
    } )
    n.events <- debounce( reactive( {
      n <- input$plot_events
      if ( is.null( n ) || is.na( n ) || n < 1000 ) 1000L else as.integer( n )
    } ), 800 )
    events <- reactive( {
      req( nzchar( input$plot_file ), file.exists( input$plot_file ) )
      n <- n.events()
      withProgress( message = "Reading events", value = 0.3, .app.read.events( input$plot_file, n, asp()$bird.seed ) )
    } )
    observe( {
      dat <- events()
      x <- input$plot_x
      y <- input$plot_y
      req( x %in% colnames( dat ), y %in% colnames( dat ) )
      top <- asp()$expr.data.max
      session$sendCustomMessage( "as-biaxial", list(
        id = session$ns( "biaxial" ), info = session$ns( "biaxial_info" ),
        title = paste0( basename( isolate( input$plot_file ) ), " (", format( nrow( dat ), big.mark = "," ), " events)" ),
        x = list( name = x, values = signif( unname( as.numeric( dat[ , x ] ) ), 6 ) ),
        y = list( name = y, values = signif( unname( as.numeric( dat[ , y ] ) ), 6 ) ),
        top = if ( is.null( top ) ) max( abs( dat[ , c( x, y ) ] ) ) else top ) )
    } )
  } )
}
