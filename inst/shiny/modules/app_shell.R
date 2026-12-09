# app_shell.R
#
# The app's frame (banner with the cytometer, page tabs: Control file,
# Samples, Run, Review), the parts shared by the pages (notes panel,
# additional unstained samples) and helpers.

# The folder the app was started in (launch.autospectral.app( dir = )).
.app.dir <- function() getOption( "autospectral.app.dir", default = getwd() )

# Places offered when browsing for files: the start folder, home, and the
# drives (Windows) or the file system root.
.app.roots <- function() {
  base <- c( "Working dir" = .app.dir(), "Home" = normalizePath( "~" ) )
  base <- base[ !duplicated( base ) ]
  if ( .Platform$OS.type == "windows" ) {
    ok <- vapply( LETTERS, function( L ) {
      tryCatch( isTRUE( file.info( paste0( L, ":/" ) )$isdir ),
                warning = function( w ) FALSE, error = function( e ) FALSE )
    }, logical( 1 ) )
    if ( any( ok ) ) {
      drives <- stats::setNames( paste0( LETTERS[ ok ], ":/" ), paste0( LETTERS[ ok ], ":" ) )
      base <- c( base, drives[ !drives %in% base ] )
    }
  } else {
    base <- c( base, "/" = "/" )
  }
  base
}

# FCS files in a folder and its subfolders, relative to the folder.
.app.list.fcs <- function( dir ) {
  sort( list.files( dir, pattern = "\\.fcs$", ignore.case = TRUE, recursive = TRUE ) )
}

# Runs `expr`, keeping its warnings and its messages highlighted in yellow
# or red (notes and failures; routine matches are green or cyan) as plain
# text, and returns list( value, notes ).
.app.with.notes <- function( expr ) {
  notes <- character( 0 )
  keep <- function( text ) notes <<- c( notes, trimws( gsub( "\033\\[[0-9;]*m", "", text ) ) )
  value <- withCallingHandlers(
    expr,
    warning = function( w ) {
      keep( conditionMessage( w ) )
      invokeRestart( "muffleWarning" )
    },
    message = function( m ) {
      if ( grepl( "\033\\[3[13]m", conditionMessage( m ) ) ) keep( conditionMessage( m ) )
      invokeRestart( "muffleMessage" )
    } )
  list( value = value, notes = unique( notes[ nzchar( notes ) ] ) )
}

# Sets the colour of a check panel: "has-errors", "has-warnings", "all-ok" or "".
.app.check.class <- function( id, cls ) {
  for ( k in c( "has-errors", "has-warnings", "all-ok" ) ) shinyjs::removeClass( id, k )
  if ( nzchar( cls ) ) shinyjs::addClass( id, cls )
}

# Writes `obj` with saveRDS() through a temporary file in the same folder,
# so the file is never left half written.
.app.save.rds <- function( obj, path ) {
  tmp <- tempfile( tmpdir = dirname( path ), fileext = ".rds.tmp" )
  saveRDS( obj, tmp )
  if ( !file.rename( tmp, path ) ) {
    unlink( tmp )
    stop( "Could not write ", path, call. = FALSE )
  }
  invisible( path )
}

# ---- Notes panel ----
# A collapsible list of the notes and warnings a page collected (loading
# files, suggestions, saving), kept until cleared.

notes.panel.ui <- function( ns ) {
  div( class = "as-card",
       tags$details( id = ns( "notes_details" ), class = "as-notes",
                     tags$summary( class = "as-card-header as-notes-summary",
                                   span( class = "dot dot-amber" ), textOutput( ns( "notes_title" ), inline = TRUE ) ),
                     div( class = "as-notes-body",
                          uiOutput( ns( "notes_list" ) ),
                          actionButton( ns( "clear_notes" ), "Clear notes", class = "btn-tool" ) ) ) )
}

# Returns a function add( source, text ): adds notes under a heading and
# opens the panel.
.app.notes.server <- function( input, output, session ) {
  notes <- reactiveVal( data.frame( time = character( 0 ), source = character( 0 ), text = character( 0 ),
                                    stringsAsFactors = FALSE ) )
  output$notes_title <- renderText( {
    n <- nrow( notes() )
    if ( n ) paste0( "Notes and warnings (", n, ")" ) else "Notes and warnings (none)"
  } )
  output$notes_list <- renderUI( {
    x <- notes()
    if ( !nrow( x ) ) return( p( class = "row-editor-hint", "Nothing to review." ) )
    groups <- unique( x[ , c( "time", "source" ) ] )
    lapply( rev( seq_len( nrow( groups ) ) ), function( i ) {
      g <- x[ x$time == groups$time[ i ] & x$source == groups$source[ i ], , drop = FALSE ]
      div( class = "as-notes-group",
           div( class = "as-notes-head", paste( groups$time[ i ], groups$source[ i ], sep = "  " ) ),
           tags$ul( lapply( g$text, tags$li ) ) )
    } )
  } )
  observeEvent( input$clear_notes, notes( notes()[ 0, ] ) )
  function( source, text ) {
    text <- text[ nzchar( text ) ]
    if ( !length( text ) ) return( invisible( NULL ) )
    notes( rbind( notes(), data.frame( time = format( Sys.time(), "%H:%M:%S" ), source = source, text = text,
                                       stringsAsFactors = FALSE ) ) )
    shinyjs::runjs( sprintf( "document.getElementById('%s').open = true;", session$ns( "notes_details" ) ) )
    showNotification( paste0( length( text ), " note(s) from ", tolower( source ), ": see Notes and warnings." ),
                      type = "warning", duration = 6 )
    invisible( NULL )
  }
}

# ---- Additional unstained samples ----
# Unstained cell files outside the control file, each giving an AF profile
# (run.autospectral( unstained.samples = )). The list is shared by the pages.

.UNSTAINED.EMPTY <- data.frame( af.profile = character( 0 ), file = character( 0 ), stringsAsFactors = FALSE )

# Adds files to the list, each named by its file stem, made unique against
# the names already taken.
.app.add.unstained <- function( current, files, taken = character( 0 ) ) {
  files <- files[ !files %in% current$file ]
  if ( !length( files ) ) return( current )
  stems <- sub( "\\.fcs$", "", basename( files ), ignore.case = TRUE )
  all <- make.unique( c( taken, current$af.profile, stems ), sep = "_" )
  names.new <- utils::tail( all, length( stems ) )
  rbind( current, data.frame( af.profile = names.new, file = files, stringsAsFactors = FALSE ) )
}

unstained.card.ui <- function( ns ) {
  div( class = "as-card",
       div( class = "as-card-header", span( class = "dot dot-violet" ),
            "Additional unstained samples (AF profiles from files outside the control file)" ),
       div( class = "tbl-toolbar",
            shinyFiles::shinyFilesButton( ns( "add_unstained" ), label = "Add unstained files",
                                          title = "Select unstained cell FCS files", multiple = TRUE,
                                          class = "btn-tool" ),
            actionButton( ns( "remove_unstained" ), "Remove selected", class = "btn-tool-danger" ) ),
       div( class = "as-dt-wrapper as-resizable as-resizable-short", DT::DTOutput( ns( "unstained_table" ) ) ),
       p( class = "row-editor-hint",
          "Double-click a profile name to rename it. Shared by the Control file and Samples pages; saved as unstained_samples.csv." ) )
}

# Server part of the card. `unstained` is the shared reactiveVal; `taken` a
# reactive of profile names already in use elsewhere.
.app.unstained.server <- function( input, output, session, unstained, roots, taken, notes ) {
  shinyFiles::shinyFileChoose( input, "add_unstained", roots = roots, session = session, filetypes = "fcs" )
  observeEvent( input$add_unstained, {
    p <- shinyFiles::parseFilePaths( roots, input$add_unstained )
    if ( !nrow( p ) ) return()
    unstained( .app.add.unstained( unstained(), normalizePath( as.character( p$datapath ) ), taken() ) )
  } )
  output$unstained_table <- DT::renderDT( {
    x <- unstained()
    DT::datatable( data.frame( af.profile = x$af.profile, file = basename( x$file ), folder = dirname( x$file ),
                               stringsAsFactors = FALSE ),
                   selection = list( mode = "multiple", target = "row" ),
                   editable = list( target = "cell", disable = list( columns = c( 1, 2 ) ) ),
                   rownames = FALSE, escape = TRUE,
                   options = list( dom = "t", paging = FALSE, ordering = FALSE,
                                   language = list( emptyTable = "None added" ) ),
                   class = "stripe hover compact" )
  }, server = TRUE )
  observeEvent( input$unstained_table_cell_edit, {
    info <- input$unstained_table_cell_edit
    x <- unstained()
    new <- trimws( info$value )
    if ( !nzchar( new ) || new %in% c( taken(), x$af.profile[ -info$row ] ) ) {
      notes( "Additional unstained samples", paste0( "The name \"", new, "\" is empty or already used; not changed." ) )
      unstained( x )
      return()
    }
    x$af.profile[ info$row ] <- new
    unstained( x )
  } )
  observeEvent( input$remove_unstained, {
    sel <- input$unstained_table_rows_selected
    if ( length( sel ) ) unstained( unstained()[ -sel, , drop = FALSE ] )
  } )
}

# Writes the list beside `path` as unstained_samples.csv (removes an old one
# when the list is empty). Returns the path written, or NULL.
.app.write.unstained <- function( unstained, dir ) {
  path <- file.path( dir, "unstained_samples.csv" )
  if ( !nrow( unstained ) ) {
    if ( file.exists( path ) ) unlink( path )
    return( NULL )
  }
  utils::write.csv( unstained, path, row.names = FALSE )
  path
}

# ---- App ----

app.ui <- function() {
  fluidPage(
    title = "AutoSpectral",
    tags$head(
      tags$link( rel = "stylesheet",
                 href = paste0( "https://fonts.googleapis.com/css2?family=DM+Mono:ital,wght@0,300;0,400;",
                                "0,500;1,400&family=DM+Sans:opsz,wght@9..40,300;9..40,400;9..40,500;",
                                "9..40,600&display=swap" ) ),
      tags$link( rel = "stylesheet", href = "autospectral.css" )
    ),
    shinyjs::useShinyjs(),
    div( class = "as-banner",
         h1( "AutoSpectral" ),
         span( class = "as-subtitle", paste( "version", as.character( utils::packageVersion( "AutoSpectral" ) ) ) ),
         div( class = "as-banner-cytometer",
              selectInput( "cytometer", "Cytometer", choices = names( .CYTOMETER.CHOICES ), width = "200px" ) ) ),
    tabsetPanel(
      id = "page", type = "tabs",
      tabPanel( "Control file", value = "control", control.file.page.ui( "control" ) ),
      tabPanel( "Samples", value = "samples", samples.page.ui( "samples" ) ),
      tabPanel( "Run", value = "run", run.page.ui( "run" ) ),
      tabPanel( "Review", value = "review", review.page.ui( "review" ) )
    )
  )
}

app.server <- function( input, output, session ) {
  asp <- reactive( {
    req( input$cytometer )
    tryCatch( suppressMessages( get.autospectral.param( .CYTOMETER.CHOICES[[ input$cytometer ]] ) ),
              error = function( e ) NULL )
  } )
  cytometer <- reactive( input$cytometer )
  unstained <- reactiveVal( .UNSTAINED.EMPTY )
  run.dir <- reactiveVal( NULL )
  controls <- control.file.page.server( "control", asp = asp, unstained = unstained )
  samples <- samples.page.server( "samples", asp = asp, controls = controls, unstained = unstained )
  run.page.server( "run", cytometer = cytometer, controls = controls, samples = samples, unstained = unstained,
                   run.dir = run.dir )
  review.page.server( "review", cytometer = cytometer, run.dir = run.dir )
}
