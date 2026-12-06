# app_shell.R
#
# The app's frame (banner and page tabs) and helpers shared by the pages.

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
         span( class = "as-subtitle", paste( "version", as.character( utils::packageVersion( "AutoSpectral" ) ) ) ) ),
    tabsetPanel(
      id = "page", type = "tabs",
      tabPanel( "Control file", value = "control", control.file.page.ui( "control" ) ),
      tabPanel( "Samples", value = "samples", samples.page.ui( "samples" ) )
    )
  )
}

app.server <- function( input, output, session ) {
  controls <- control.file.page.server( "control" )
  samples.page.server( "samples", controls = controls )
}
