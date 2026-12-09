# run_page.R
#
# Run page: starts run.autospectral() on the control file, samples and
# additional unstained samples set on the other pages, in a separate R
# process that keeps going when the app is closed, and follows it.
#
# A run folder holds what the page wrote (run_settings.rds, the inputs in
# run_inputs/, the script run_autospectral.R and its log run_log.txt) beside
# what the run writes (stages.csv, unmixed_files.csv, the model, figures,
# unmixed files, spectral_correction/, run.lock while it goes on).
#
# Spectral correction settings offered (the others stay at their defaults):
# the groups, the events per group, smooth updates and what they keep, the
# positivity boundary (spread kappa, unstained quantile and margin), the
# plausibility floor, the shared-direction check and the fluorophores kept
# fixed, with Honeychrome's ranges.

.RUN.SETTINGS.FILE <- "run_settings.rds"
.RUN.SCRIPT.FILE   <- "run_autospectral.R"
.RUN.LOG.FILE      <- "run_log.txt"

.APP.CORRECTION.CHOICES <- c( "As set on the Samples page" = "table", "One group of all cell samples" = "all",
                              "One group per sample folder" = "folder", "None" = "none" )
# Spectral correction settings on the page: input id, setting, default.
.APP.CORRECTION.SETTINGS <- list(
  c( "sc_kappa", "spread.kappa", 3 ), c( "sc_quantile", "unstained.threshold", 0.95 ),
  c( "sc_margin", "unstained.margin", 1.3 ), c( "sc_floor", "plausibility.floor", 0.003 ) )

# ---- Recent runs ----
# Kept in the user's AutoSpectral settings folder, newest first.

.app.recent.file <- function() file.path( tools::R_user_dir( "AutoSpectral", "config" ), "recent_runs.csv" )

.app.recent.runs <- function() {
  f <- .app.recent.file()
  x <- if ( file.exists( f ) ) tryCatch( utils::read.csv( f, stringsAsFactors = FALSE ), error = function( e ) NULL )
  if ( is.null( x ) || !nrow( x ) ) return( character( 0 ) )
  x$dir[ dir.exists( x$dir ) ]
}

.app.remember.run <- function( dir ) {
  runs <- unique( c( normalizePath( dir ), .app.recent.runs() ) )
  runs <- utils::head( runs, 20 )
  f <- .app.recent.file()
  dir.create( dirname( f ), recursive = TRUE, showWarnings = FALSE )
  utils::write.csv( data.frame( dir = runs, stringsAsFactors = FALSE ), f, row.names = FALSE )
  invisible( runs )
}

# ---- Run state ----

# The run folder as it stands: stage and file tables, the lock, the last
# lines of the log, and one word for the run as a whole: "not started",
# "running", "finished", "stopped" (ended part way without an error, or
# killed) or "failed".
.app.run.state <- function( dir ) {
  status <- tryCatch( read.run.status( dir ), error = function( e ) NULL )
  lock <- .run.lock.info( dir )
  alive <- !is.null( lock ) && !isFALSE( lock$alive )
  log.path <- file.path( dir, .RUN.LOG.FILE )
  log <- if ( file.exists( log.path ) ) utils::tail( readLines( log.path, warn = FALSE ), 40 ) else character( 0 )
  stages <- if ( is.null( status ) ) NULL else status$stages
  overall <- if ( alive ) "running" else if ( is.null( stages ) || !nrow( stages ) ) "not started" else
    if ( any( stages$status == "failed" ) ) "failed" else
      if ( any( stages$status %in% c( "running", "stopped" ) ) ) "stopped" else
        if ( "unmix" %in% stages$stage && all( stages$status %in% c( "done", "reused", "skipped" ) ) ) "finished" else
          "stopped"
  if ( !alive && !is.null( stages ) && nrow( stages ) )
    stages$status[ stages$status == "running" ] <- "ended (process gone)"
  list( overall = overall, stages = stages, files = if ( is.null( status ) ) NULL else status$files,
        model = if ( is.null( status ) ) NA_character_ else status$model, lock = lock, alive = alive, log = log )
}

# A reactive of the run folder's state. A timer checks the run files' times
# (every 2 seconds while a run is alive, every 5 otherwise) and re-reads the
# state only when they changed or the run is alive; the pages redraw only
# when the state itself differs, so a finished run leaves them still.
.app.run.poller <- function( run.dir ) {
  state <- reactiveVal( NULL )
  key <- NULL
  observe( {
    d <- run.dir()
    alive <- isTRUE( isolate( state() )$alive )
    invalidateLater( if ( alive ) 2000 else 5000 )
    if ( is.null( d ) || !dir.exists( d ) ) {
      key <<- NULL
      state( NULL )
      return( invisible() )
    }
    files <- file.path( d, c( .RUN.STAGE.FILE, .RUN.FILES.FILE, .RUN.LOCK.FILE, .RUN.LOG.FILE ) )
    new.key <- paste( d, paste( file.mtime( files ), collapse = "|" ) )
    if ( !identical( key, new.key ) || alive ) {
      key <<- new.key
      state( .app.run.state( d ) )
    }
  } )
  state
}

# ---- Starting a run ----

# The script that makes the run.autospectral() call of `settings`, readable
# and runnable without the app (Rscript run_autospectral.R).
.app.run.script <- function( settings ) {
  args <- settings$args
  lines <- vapply( names( args ), function( n ) paste0( "  ", n, " = ", paste( deparse( args[[ n ]] ), collapse = " " ) ),
                   character( 1 ) )
  c( paste0( "# AutoSpectral run written by the AutoSpectral app on ", format( settings$written, "%Y-%m-%d %H:%M" ), "." ),
     "# Run it again from R with source() or from a terminal with: Rscript run_autospectral.R",
     "# A run that stopped carries on from its last finished stage.",
     "",
     "library( AutoSpectral )",
     "",
     paste0( "asp <- get.autospectral.param( ", deparse( settings$cytometer ), " )" ),
     "",
     "run.autospectral(",
     "  asp = asp,",
     paste0( lines, c( rep( ",", length( lines ) - 1L ), "" ) ),
     ")" )
}

# Writes the inputs, settings and script into the run folder and starts the
# script in a separate R process that is not tied to the app. On macOS the
# computer is kept from idle sleep while the process runs. Returns the
# callr process.
.app.start.run <- function( dir, settings, samples, unstained ) {
  inputs <- file.path( dir, "run_inputs" )
  dir.create( inputs, recursive = TRUE, showWarnings = FALSE )
  samples.path <- file.path( inputs, "samples.csv" )
  utils::write.csv( samples[ , c( "file", "particle", "af.profile", "correction.group" ) ], samples.path, row.names = FALSE )
  settings$args$samples <- normalizePath( samples.path )
  unstained.path <- .app.write.unstained( unstained, inputs )
  settings$args$unstained.samples <- if ( is.null( unstained.path ) ) NULL else normalizePath( unstained.path )
  settings$args <- settings$args[ !vapply( settings$args, is.null, logical( 1 ) ) ]
  settings$written <- Sys.time()
  .app.save.rds( settings, file.path( dir, .RUN.SETTINGS.FILE ) )
  script <- file.path( dir, .RUN.SCRIPT.FILE )
  writeLines( .app.run.script( settings ), script )

  log <- file.path( dir, .RUN.LOG.FILE )
  if ( file.exists( log ) ) {
    cat( readLines( log, warn = FALSE ), sep = "\n", file = file.path( dir, "run_log_previous.txt" ), append = TRUE )
    unlink( log )
  }
  proc <- callr::r_bg( function( script ) source( script, echo = FALSE ), args = list( script = normalizePath( script ) ),
                       stdout = log, stderr = "2>&1", supervise = FALSE )
  if ( Sys.info()[[ "sysname" ]] == "Darwin" && nzchar( Sys.which( "caffeinate" ) ) )
    system2( "caffeinate", c( "-i", "-w", proc$get_pid() ), wait = FALSE, stdout = FALSE, stderr = FALSE )
  proc
}

# Ends the run's process: the one holding the folder's lock, or the one this
# page started when it has not taken the lock yet.
.app.stop.run <- function( dir, proc = NULL ) {
  lock <- .run.lock.info( dir )
  stopped <- FALSE
  if ( !is.null( lock ) && isTRUE( lock$alive ) ) stopped <- isTRUE( tools::pskill( lock$pid ) )
  if ( !is.null( proc ) && proc$is_alive() ) {
    proc$kill()
    stopped <- TRUE
  }
  stopped
}

# The arguments of set.model.corrections() the page sets: only settings
# changed from their defaults, held to the page's ranges.
.app.correction.args <- function( input ) {
  if ( identical( input$correction, "none" ) ) return( NULL )
  settings <- list()
  lim <- list( spread.kappa = c( 2, 4 ), unstained.threshold = c( 0.95, 0.99 ), unstained.margin = c( 1.3, 2 ),
               plausibility.floor = c( 0.003, 0.01 ) )
  for ( x in .APP.CORRECTION.SETTINGS ) {
    v <- input[[ x[ 1 ] ]]
    if ( is.null( v ) || is.na( v ) ) next
    v <- min( max( v, lim[[ x[ 2 ] ]][ 1 ] ), lim[[ x[ 2 ] ]][ 2 ] )
    if ( !isTRUE( all.equal( v, as.numeric( x[ 3 ] ) ) ) ) settings[[ x[ 2 ] ]] <- v
  }
  if ( isTRUE( input$sc_shared ) ) settings$shared.direction <- TRUE
  if ( identical( input$sc_mode, "consensus" ) ) settings$smooth.mode <- "consensus"
  fixed <- trimws( strsplit( if ( is.null( input$sc_fixed ) ) "" else input$sc_fixed, "," )[[ 1 ]] )
  ev <- input$sc_events
  out <- list( max.events = if ( is.null( ev ) || is.na( ev ) ) 400000L else as.integer( max( ev, 10000 ) ),
               smooth.updates = !isFALSE( input$sc_smooth ),
               fixed.fluorophores = if ( any( nzchar( fixed ) ) ) fixed[ nzchar( fixed ) ] else NULL,
               settings = if ( length( settings ) ) settings else NULL )
  out[ !vapply( out, is.null, logical( 1 ) ) ]
}

# One line on the correction groups Start will use.
.app.correction.summary <- function( choice, tab ) {
  if ( identical( choice, "none" ) ) return( "none" )
  if ( identical( choice, "all" ) ) return( "one group of all cell samples" )
  if ( identical( choice, "folder" ) ) return( "one group per sample folder" )
  g <- if ( is.null( tab ) ) character( 0 ) else stats::na.omit( tab$correction.group[ tab$particle %in% "cells" ] )
  g <- g[ nzchar( g ) ]
  if ( !length( g ) ) "none set on the Samples page" else
    paste0( length( unique( g ) ), " group(s) from the Samples page (", length( g ), " file(s))" )
}

# What stops a run before it starts, from the settings the other pages hold.
.app.run.problems <- function( ctl, samples, dir ) {
  out <- character( 0 )
  if ( is.null( ctl$control.file ) || !file.exists( ctl$control.file ) )
    out <- c( out, "No control file: save one on the Control file page, or choose one on the Samples page." )
  if ( is.null( ctl$control.dir ) || !dir.exists( ctl$control.dir ) ) out <- c( out, "No control folder." )
  tab <- samples$table
  if ( is.null( tab ) || !nrow( tab ) ) out <- c( out, "No sample files: add sample folders on the Samples page." ) else {
    open <- tab$particle %in% "cells" & tab$af.profile %in% "auto"
    if ( any( open ) ) out <- c( out, paste0( sum( open ), " cell file(s) have no AF profile yet (Samples page)." ) )
  }
  out
}

run.page.ui <- function( id ) {
  ns <- NS( id )
  stages <- c( "(run to the end)" = "", "control.file", "samples", "spectra", "af.profiles", "spread",
               "noise.model", "variant.terms", "settled.spread", "af.bend", "correction" )

  div( class = "as-outer",
       div( class = "as-sidebar",
            div( class = "as-section-label", "Run folder" ),
            div( class = "dir-display", textOutput( ns( "run_dir_display" ) ) ),
            conditionalPanel( "!output.existing_run", ns = ns,
                              textInput( ns( "run_name" ), "New run folder name", value = "" ),
                              shinyFiles::shinyDirButton( ns( "runs_base" ), label = "Choose where new runs go",
                                                          title = "Select the folder new run folders are made in",
                                                          class = "btn-dir" ) ),
            conditionalPanel( "output.existing_run", ns = ns,
                              actionButton( ns( "new_run" ), "Set up a new run instead", class = "btn-tool btn-sidebar-tool" ) ),
            shinyFiles::shinyDirButton( ns( "run_dir" ), label = "Open an existing run",
                                        title = "Select a run folder", class = "btn-dir btn-dir-gap" ),
            selectInput( ns( "recent" ), "Recent runs", choices = c( "(choose)" = "" ) ),

            div( class = "as-section-label", "Spectra" ),
            radioButtons( ns( "spectra_source" ), label = NULL,
                          choices = c( "Extract from the controls" = "extract", "Spectra CSV" = "csv" ) ),
            conditionalPanel( "input.spectra_source == 'csv'", ns = ns,
                              shinyFiles::shinyFilesButton( ns( "spectra_file" ), label = "Choose spectra CSV",
                                                            title = "Select a spectra CSV saved by AutoSpectral",
                                                            multiple = FALSE, class = "btn-dir" ),
                              div( class = "dir-display", textOutput( ns( "spectra_display" ) ) ) ),

            div( class = "as-section-label", "Preparation" ),
            checkboxInput( ns( "variants" ), "Learn spectral variant terms", value = TRUE ),
            checkboxInput( ns( "use_variants" ), "Use the variant terms when unmixing", value = TRUE ),
            checkboxInput( ns( "af_shape_bend" ), "Learn AF shape bends", value = TRUE ),

            div( class = "as-section-label", "Spectral correction" ),
            selectInput( ns( "correction" ), "Correction groups", choices = .APP.CORRECTION.CHOICES ),
            conditionalPanel( "input.correction != 'none'", ns = ns,
              tags$details( class = "as-advanced",
                            tags$summary( "Correction settings" ),
                            numericInput( ns( "sc_events" ), "Events per group", value = 400000, min = 10000, step = 50000 ),
                            checkboxInput( ns( "sc_smooth" ), "Smooth updates (rounds averaged; slower)", value = TRUE ),
                            selectInput( ns( "sc_mode" ), "Smooth updates: keep",
                                         choices = c( "Every round's result, averaged" = "damped",
                                                      "Only corrections the rounds agree on" = "consensus" ) ),
                            numericInput( ns( "sc_kappa" ), "Spread kappa (SDs)", value = 3, min = 2, max = 4, step = 0.5 ),
                            numericInput( ns( "sc_quantile" ), "Unstained quantile", value = 0.95, min = 0.95, max = 0.99, step = 0.01 ),
                            numericInput( ns( "sc_margin" ), "Unstained margin", value = 1.3, min = 1.3, max = 2, step = 0.1 ),
                            numericInput( ns( "sc_floor" ), "Plausible change: at least (peak = 1)", value = 0.003,
                                          min = 0.003, max = 0.01, step = 0.001 ),
                            checkboxInput( ns( "sc_shared" ), "Shrink coefficients unrelated dyes share (co-expression)",
                                           value = FALSE ),
                            textInput( ns( "sc_fixed" ), "Fluorophores kept fixed (comma-separated)", value = "" ) ) ),

            tags$details( class = "as-advanced",
                          tags$summary( "Advanced" ),
                          numericInput( ns( "prior_lambda" ), "Positivity prior strength", value = 1, min = 0, step = 0.5 ),
                          checkboxInput( ns( "figures" ), "Draw the steps' figures", value = TRUE ),
                          numericInput( ns( "threads" ), "Threads (empty: all but one core)", value = NA, min = 1, step = 1 ),
                          selectInput( ns( "stop_after" ), "Stop after", choices = stages ) ),

            div( class = "as-section-label", "Run" ),
            actionButton( ns( "start" ), "Start or resume the run", class = "btn-as-save" ),
            actionButton( ns( "stop" ), "Stop the run", class = "btn-tool-danger btn-sidebar-tool" ),
            hr( class = "as-hr" ),
            div( class = "as-section-label", "Instructions" ),
            tags$ul( class = "as-instructions",
                     tags$li( "Set the control file and the samples on their pages first; the run uses them as they stand when you press Start." ),
                     tags$li( paste( "Each new run gets its own folder, named with the date and time unless you rename it, made when you",
                                     "press Start. Its run_autospectral.R makes the same run from R or a terminal, without the app." ) ),
                     tags$li( "The run goes on in its own R process: closing the app or the browser does not stop it. Open its folder again to follow it." ),
                     tags$li( "Start on a stopped or finished run carries on: finished stages whose inputs are unchanged are kept, and finished files are not unmixed again." ),
                     tags$li( paste( "Spectral correction runs on each correction group's fully stained files and unmixes them with the",
                                     "group's corrected spectra; bead files and unstained samples are left out. Untick rows on the",
                                     "Review page, then Start again to unmix those groups again." ) ),
                     tags$li( "On a Mac the computer is kept from idle sleep during the run; closing the lid still puts it to sleep." ) )
       ),

       div( class = "as-main",
            div( class = "as-card",
                 div( class = "as-card-header", span( class = "dot" ), "What Start will use" ),
                 div( id = ns( "inputs_panel" ), class = "as-check-output", textOutput( ns( "inputs_text" ), container = pre ) ) ),
            div( class = "as-card",
                 div( class = "as-card-header", span( class = "dot dot-green" ), textOutput( ns( "status_title" ), inline = TRUE ) ),
                 div( class = "as-dt-wrapper as-resizable", DT::DTOutput( ns( "stages_table" ) ) ),
                 div( class = "as-subhead", "Unmixed files" ),
                 div( class = "as-dt-wrapper as-resizable as-resizable-short", DT::DTOutput( ns( "files_table" ) ) ),
                 div( class = "as-subhead", "Log (last lines)" ),
                 div( class = "as-check-output", textOutput( ns( "log_text" ), container = pre ) ) ),
            notes.panel.ui( ns )
       )
  )
}

# `cytometer`: the banner's selection (reactive label); `controls` and
# `samples`: the other pages' reactives; `unstained`: the shared list;
# `run.dir`: the app's current run folder (reactiveVal, shared with Review).
# `restore`: the page as the last session left it; `app.state`: the app's
# reactiveValues the page keeps its own part of the session in.
run.page.server <- function( id, cytometer, controls, samples, unstained, run.dir, restore = NULL, app.state = NULL ) {
  moduleServer( id, function( input, output, session ) {

    roots <- .app.roots()
    shinyFiles::shinyDirChoose( input, "run_dir", roots = roots, session = session, allowDirCreate = FALSE )
    shinyFiles::shinyDirChoose( input, "runs_base", roots = roots, session = session, allowDirCreate = FALSE )
    shinyFiles::shinyFileChoose( input, "spectra_file", roots = roots, session = session, filetypes = "csv" )
    notes <- .app.notes.server( input, output, session )
    # `base`: the folder new run folders are made in.
    rv <- reactiveValues( spectra.file = NULL, proc = NULL, base = .app.dir() )
    .new.run.name <- function() paste0( "AutoSpectral_run_", format( Sys.time(), "%Y%m%d_%H%M%S" ) )
    updateTextInput( session, "run_name", value = .new.run.name() )

    # The folder Start uses: the run opened, or a new one under `base`.
    target.dir <- reactive( {
      if ( !is.null( run.dir() ) ) return( run.dir() )
      nm <- trimws( if ( is.null( input$run_name ) ) "" else input$run_name )
      if ( !nzchar( nm ) ) nm <- .new.run.name()
      file.path( rv$base, gsub( "[/\\\\:]", "_", nm ) )
    } )
    output$existing_run <- reactive( !is.null( run.dir() ) )
    outputOptions( output, "existing_run", suspendWhenHidden = FALSE )
    observeEvent( input$runs_base, {
      p <- shinyFiles::parseDirPath( roots, input$runs_base )
      if ( length( p ) ) rv$base <- normalizePath( as.character( p ) )
    } )
    observeEvent( input$new_run, {
      run.dir( NULL )
      updateTextInput( session, "run_name", value = .new.run.name() )
    } )

    # Using the variant terms needs them learnt: unticking Learn unticks Use.
    observeEvent( input$variants, {
      if ( !isTRUE( input$variants ) ) updateCheckboxInput( session, "use_variants", value = FALSE )
      shinyjs::toggleState( "use_variants", condition = isTRUE( input$variants ) )
    } )
    state <- .app.run.poller( run.dir )

    .refresh.recent <- function( selected = "" ) {
      runs <- .app.recent.runs()
      updateSelectInput( session, "recent", choices = c( "(choose)" = "", stats::setNames( runs, runs ) ), selected = selected )
    }
    .refresh.recent()

    # Opening a run folder restores the settings it was started with.
    .open.folder <- function( d ) {
      run.dir( normalizePath( d ) )
      f <- file.path( d, .RUN.SETTINGS.FILE )
      if ( !file.exists( f ) ) return()
      s <- tryCatch( readRDS( f ), error = function( e ) NULL )
      if ( is.null( s ) ) return()
      a <- s$args
      updateRadioButtons( session, "spectra_source", selected = if ( is.null( a$spectra ) ) "extract" else "csv" )
      rv$spectra.file <- a$spectra
      updateCheckboxInput( session, "variants", value = !isFALSE( a$variants ) )
      updateCheckboxInput( session, "af_shape_bend", value = !isFALSE( a$af.shape.bend ) )
      updateCheckboxInput( session, "use_variants", value = isTRUE( a$use.variants ) && !isFALSE( a$variants ) )
      updateNumericInput( session, "prior_lambda", value = if ( is.null( a$prior.lambda ) ) 1 else a$prior.lambda )
      updateCheckboxInput( session, "figures", value = !isFALSE( a$figures ) )
      updateNumericInput( session, "threads", value = if ( is.null( a$threads ) ) NA else a$threads )
      updateSelectInput( session, "stop_after", selected = if ( is.null( a$stop.after ) ) "" else a$stop.after )
      updateSelectInput( session, "correction", selected = if ( is.null( a$correction ) ) "table" else a$correction )
      ca <- a$correction.args
      updateNumericInput( session, "sc_events", value = if ( is.null( ca$max.events ) ) 400000 else ca$max.events )
      updateCheckboxInput( session, "sc_smooth", value = !isFALSE( ca$smooth.updates ) )
      updateSelectInput( session, "sc_mode", selected = if ( is.null( ca$settings$smooth.mode ) ) "damped" else
        ca$settings$smooth.mode )
      for ( x in .APP.CORRECTION.SETTINGS ) {
        v <- ca$settings[[ x[ 2 ] ]]
        updateNumericInput( session, x[ 1 ], value = if ( is.null( v ) ) as.numeric( x[ 3 ] ) else v )
      }
      updateCheckboxInput( session, "sc_shared", value = isTRUE( ca$settings$shared.direction ) )
      updateTextInput( session, "sc_fixed", value = paste( ca$fixed.fluorophores, collapse = ", " ) )
      if ( !is.null( s$cytometer.label ) && !identical( s$cytometer.label, cytometer() ) )
        notes( "Opening the run", paste0( "This run was started for the ", s$cytometer.label,
                                          "; the cytometer at the top is set to ", cytometer(), "." ) )
    }

    observeEvent( input$run_dir, {
      p <- shinyFiles::parseDirPath( roots, input$run_dir )
      if ( length( p ) ) .open.folder( as.character( p ) )
    } )
    observeEvent( input$recent, if ( nzchar( input$recent ) ) .open.folder( input$recent ) )

    # ---- The last session ----
    if ( !is.null( restore$base ) && dir.exists( restore$base ) ) rv$base <- restore$base
    if ( !is.null( restore$run.dir ) && dir.exists( restore$run.dir ) ) isolate( .open.folder( restore$run.dir ) )
    if ( !is.null( app.state ) )
      observe( app.state$run <- list( run.dir = run.dir(), base = rv$base ) )
    observeEvent( input$spectra_file, {
      p <- shinyFiles::parseFilePaths( roots, input$spectra_file )
      if ( nrow( p ) ) rv$spectra.file <- as.character( p$datapath[ 1 ] )
    } )

    output$run_dir_display <- renderText(
      if ( is.null( run.dir() ) ) paste0( "New run (made at Start):\n", target.dir() ) else paste0( "Run:\n", run.dir() ) )
    output$spectra_display <- renderText( if ( is.null( rv$spectra.file ) ) "No spectra chosen" else rv$spectra.file )

    # ---- What the run will use ----
    ctl <- reactive( {
      s <- samples()
      list( control.dir = s$control.dir, control.file = s$control.file )
    } )
    problems <- reactive( .app.run.problems( ctl(), samples(), target.dir() ) )

    output$inputs_text <- renderText( {
      s <- samples()
      tab <- s$table
      c1 <- ctl()
      lines <- c(
        paste0( "Cytometer:        ", cytometer() ),
        paste0( "Control file:     ", if ( is.null( c1$control.file ) ) "(none)" else c1$control.file ),
        paste0( "Control folder:   ", if ( is.null( c1$control.dir ) ) "(none)" else c1$control.dir ),
        paste0( "Sample folders:   ", if ( !length( s$folders ) ) "(none)" else paste( s$folders, collapse = "\n                  " ) ),
        paste0( "Sample files:     ", if ( is.null( tab ) ) 0 else nrow( tab ),
                if ( !is.null( tab ) ) paste0( " (", sum( tab$particle == "beads" ), " bead files)" ) else "" ),
        paste0( "Extra unstained:  ", nrow( unstained() ) ),
        paste0( "Correction:       ", .app.correction.summary( input$correction, tab ) ),
        paste0( "Spectra:          ", if ( input$spectra_source == "csv" )
          ( if ( is.null( rv$spectra.file ) ) "(no CSV chosen)" else rv$spectra.file ) else "extracted from the controls" ) )
      p <- problems()
      if ( length( p ) ) lines <- c( lines, "", "Before starting:", paste0( "  - ", p ) )
      paste( lines, collapse = "\n" )
    } )
    observe( .app.check.class( "inputs_panel", if ( length( problems() ) ) "has-warnings" else "all-ok" ) )

    # ---- Start, stop ----
    observeEvent( input$start, {
      p <- problems()
      if ( input$spectra_source == "csv" && is.null( rv$spectra.file ) ) p <- c( p, "Choose the spectra CSV." )
      if ( length( p ) ) {
        notes( "Starting the run", p )
        return()
      }
      d <- target.dir()
      if ( is.null( run.dir() ) ) {
        if ( dir.exists( d ) && length( list.files( d ) ) ) {
          notes( "Starting the run", paste0( d, " already exists and is not empty: rename the new run, or open it as an existing run." ) )
          return()
        }
        dir.create( d, recursive = TRUE, showWarnings = FALSE )
        if ( !dir.exists( d ) ) {
          notes( "Starting the run", paste0( "Could not make the folder ", d, "." ) )
          return()
        }
        run.dir( normalizePath( d ) )
        d <- run.dir()
      }
      st <- .app.run.state( d )
      if ( st$alive ) {
        notes( "Starting the run", "A run is already going on in this folder." )
        return()
      }
      s <- samples()
      thr <- input$threads
      settings <- list(
        cytometer = .CYTOMETER.CHOICES[[ cytometer() ]], cytometer.label = cytometer(),
        args = list(
          control.dir = normalizePath( ctl()$control.dir ), control.def.file = normalizePath( ctl()$control.file ),
          fcs.dir = normalizePath( s$folders ), output.dir = normalizePath( d ),
          spectra = if ( input$spectra_source == "csv" ) normalizePath( rv$spectra.file ) else NULL,
          variants = isTRUE( input$variants ), af.shape.bend = isTRUE( input$af_shape_bend ),
          use.variants = isTRUE( input$use_variants ),
          prior.lambda = if ( is.na( input$prior_lambda ) ) 1 else input$prior_lambda,
          figures = isTRUE( input$figures ),
          threads = if ( is.null( thr ) || is.na( thr ) ) NULL else as.integer( thr ),
          stop.after = if ( nzchar( input$stop_after ) ) input$stop_after else NULL,
          correction = input$correction,
          correction.args = .app.correction.args( input ) ) )
      proc <- tryCatch( .app.start.run( d, settings, s$table, unstained() ), error = function( e ) e )
      if ( inherits( proc, "error" ) ) {
        notes( "Starting the run", conditionMessage( proc ) )
        return()
      }
      rv$proc <- proc
      .app.remember.run( d )
      .refresh.recent( d )
      showNotification( paste0( "Run started (process ", proc$get_pid(), "). It goes on if the app is closed." ),
                        type = "message", duration = 8 )
    } )

    observeEvent( input$stop, {
      d <- run.dir()
      if ( is.null( d ) ) return()
      if ( .app.stop.run( d, rv$proc ) ) showNotification( "Run stopped. Start carries it on from its last finished stage.",
                                                           type = "warning", duration = 8 ) else
        showNotification( "No run is going on in this folder.", type = "message" )
    } )

    # ---- Progress ----
    output$status_title <- renderText( {
      st <- state()
      if ( is.null( st ) ) return( "Progress" )
      paste0( "Progress: ", st$overall,
              if ( st$alive && !is.null( st$lock ) && !is.na( st$lock$pid ) ) paste0( " (process ", st$lock$pid, ", started ", st$lock$started, ")" ) )
    } )
    output$stages_table <- DT::renderDT( {
      st <- state()
      req( st, !is.null( st$stages ), nrow( st$stages ) > 0 )
      x <- st$stages[ , c( "stage", "status", "seconds", "started", "finished", "messages" ) ]
      DT::datatable( x, rownames = FALSE, selection = "none",
                     options = list( dom = "t", paging = FALSE, ordering = FALSE ), class = "stripe hover compact" )
    } )
    output$files_table <- DT::renderDT( {
      st <- state()
      req( st, !is.null( st$files ), nrow( st$files ) > 0 )
      x <- st$files[ , c( "file", "folder", "status", "events", "seconds", "messages" ) ]
      DT::datatable( x, rownames = FALSE, selection = "none",
                     options = list( dom = "t", paging = FALSE, ordering = FALSE ), class = "stripe hover compact" )
    } )
    output$log_text <- renderText( {
      st <- state()
      if ( is.null( st ) || !length( st$log ) ) "No log yet." else paste( gsub( "\033\\[[0-9;]*m", "", st$log ), collapse = "\n" )
    } )
  } )
}
