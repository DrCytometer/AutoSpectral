# review_page.R
#
# Review page: what a run folder holds, whether the run was started from the
# app or from R: its stages, control file issues, sample table, unmixed
# files, model summary and figures, and biaxial plots of an unmixed file
# drawn on request with create.biplot().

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

review.page.ui <- function( id ) {
  ns <- NS( id )
  div( class = "as-outer",
       div( class = "as-sidebar",
            div( class = "as-section-label", "Run folder" ),
            shinyFiles::shinyDirButton( ns( "run_dir" ), label = "Choose a run folder",
                                        title = "Select a run folder", class = "btn-dir" ),
            div( class = "dir-display", textOutput( ns( "run_dir_display" ) ) ),
            selectInput( ns( "recent" ), "Recent runs", choices = c( "(choose)" = "" ) ),
            div( class = "as-section-label", "Biaxial plot" ),
            selectInput( ns( "plot_file" ), "Unmixed file", choices = c( "(choose)" = "" ) ),
            selectInput( ns( "plot_x" ), "x", choices = character( 0 ) ),
            selectInput( ns( "plot_y" ), "y", choices = character( 0 ) ),
            numericInput( ns( "plot_events" ), "Events drawn (random subsample)", value = 50000, min = 1000, step = 10000 ),
            actionButton( ns( "draw" ), "Draw", class = "btn-as-primary" ),
            hr( class = "as-hr" ),
            div( class = "as-section-label", "Instructions" ),
            tags$ul( class = "as-instructions",
                     tags$li( "Open any run folder, from the app or from run.autospectral() in R. A run going on is followed as it writes." ),
                     tags$li( "Figures are listed by the folder the step saved them in; PDFs open in a new browser tab." ),
                     tags$li( "Biaxials are drawn on request from a random subsample of the chosen file; raise the number of events for rarer populations." ) )
       ),
       div( class = "as-main",
            div( class = "as-card",
                 div( class = "as-card-header", span( class = "dot" ), textOutput( ns( "status_title" ), inline = TRUE ) ),
                 div( class = "as-dt-wrapper as-resizable", DT::DTOutput( ns( "stages_table" ) ) ),
                 uiOutput( ns( "issues_ui" ) ) ),
            div( class = "as-card",
                 div( class = "as-card-header", span( class = "dot" ), "Samples" ),
                 div( class = "as-dt-wrapper as-resizable", DT::DTOutput( ns( "samples_table" ) ) ) ),
            div( class = "as-card",
                 div( class = "as-card-header", span( class = "dot" ), "Unmixed files" ),
                 div( class = "as-dt-wrapper as-resizable", DT::DTOutput( ns( "files_table" ) ) ) ),
            div( class = "as-card",
                 div( class = "as-card-header", span( class = "dot dot-violet" ), "Biaxial plot" ),
                 uiOutput( ns( "biaxial_ui" ) ) ),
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
    plot.request <- reactiveVal( NULL )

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
    output$model_text <- renderText( {
      st <- state()
      req( st, !is.na( st$model ) )
      m <- tryCatch( readRDS( st$model ), error = function( e ) e )
      if ( inherits( m, "error" ) ) return( paste( "The model could not be read:", conditionMessage( m ) ) )
      paste( utils::capture.output( print( m ) ), collapse = "\n" )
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
      updateSelectInput( session, "plot_x", choices = ch, selected = ch[ 1 ] )
      updateSelectInput( session, "plot_y", choices = ch, selected = ch[ min( 2, length( ch ) ) ] )
    } )
    observeEvent( input$draw, {
      req( nzchar( input$plot_file ), input$plot_x, input$plot_y )
      n <- input$plot_events
      if ( is.null( n ) || is.na( n ) || n < 1000 ) n <- 1000
      plot.request( list( file = input$plot_file, x = input$plot_x, y = input$plot_y, n = as.integer( n ) ) )
    } )
    output$biaxial_ui <- renderUI( {
      if ( is.null( plot.request() ) )
        p( class = "row-editor-hint", "Choose an unmixed file and two channels on the left, then Draw." ) else
        plotOutput( session$ns( "biaxial" ), height = "520px", width = "520px" )
    } )
    output$biaxial <- renderPlot( {
      r <- plot.request()
      req( r )
      asp <- suppressMessages( get.autospectral.param( .CYTOMETER.CHOICES[[ cytometer() ]] ) )
      dat <- withProgress( message = "Reading events", value = 0.3, .app.read.events( r$file, r$n, asp$bird.seed ) )
      create.biplot( dat, r$x, r$y, asp, save = FALSE, max.points = r$n,
                     title = paste0( basename( r$file ), " (", format( nrow( dat ), big.mark = "," ), " events)" ) )
    } )
  } )
}
