# samples_page.R
#
# Samples page: the per-sample table of the noise-model unmixing (one row per
# sample FCS file: AF profile, cells or beads, correction group), saved as a
# CSV for run.autospectral( samples = ) and, when a model was opened, into
# the model with set.model.samples() for unmix.folder(). AF profiles can be
# suggested from scatter (suggest.af.profiles()), and sample files can be
# added as unstained samples giving AF profiles of their own.

.SAMPLE.COLUMNS <- c( "file", "particle", "af.profile", "correction.group" )

# The table for the FCS files in `folders` and their subfolders:
# define.sample.table() defaults, with the rows of `existing` (matched on
# file name) kept.
.app.sample.rows <- function( folders, profiles, existing = NULL ) {
  files <- unlist( lapply( folders, function( d ) file.path( d, .app.list.fcs( d ) ) ) )
  if ( !length( files ) ) return( NULL )
  tab <- define.sample.table( files, af.profile = if ( length( profiles ) == 1L ) profiles else NULL )
  .merge.sample.rows( tab, existing )
}

# A sample table read from a CSV or a model, in the app's column types.
.app.sample.table <- function( x ) {
  x <- as.data.frame( x, stringsAsFactors = FALSE )
  need <- c( "file", "particle", "af.profile" )
  if ( !all( need %in% names( x ) ) )
    stop( "A sample list needs the columns ", paste( need, collapse = ", " ), ".", call. = FALSE )
  if ( !"correction.group" %in% names( x ) ) x$correction.group <- NA_character_
  x <- x[ , .SAMPLE.COLUMNS ]
  for ( cn in .SAMPLE.COLUMNS ) {
    x[[ cn ]] <- as.character( x[[ cn ]] )
    x[[ cn ]][ x[[ cn ]] %in% "" ] <- NA_character_
  }
  rownames( x ) <- NULL
  x
}

.NO.SOURCES <- data.frame( name = character( 0 ), path = character( 0 ), source = character( 0 ),
                           stringsAsFactors = FALSE )

# The AF profiles offered and the unstained file each comes from:
# data frame name, path, source. From the control file: the profiles a run
# will extract (as run.autospectral(), with the additional unstained
# samples). From a model: its profiles, with the additional unstained
# samples not in it marked "to extract".
.app.profile.sources <- function( source, control.dir, control.file, model, unstained ) {
  extra <- stats::setNames( unstained$file, unstained$af.profile )
  if ( source == "model" ) {
    if ( is.null( model ) ) return( .NO.SOURCES )
    paths <- vapply( model$af.profiles, function( p ) {
      env <- attr( p, "af.envelope" )
      if ( is.null( env ) || is.null( env$unstained.path ) ) NA_character_ else as.character( env$unstained.path )
    }, character( 1 ) )
    out <- data.frame( name = names( model$af.profiles ), path = unname( paths ), source = "model",
                       stringsAsFactors = FALSE )
    new <- !names( extra ) %in% out$name
    return( rbind( out, data.frame( name = names( extra )[ new ], path = unname( extra[ new ] ),
                                    source = rep( "to extract", sum( new ) ), stringsAsFactors = FALSE ) ) )
  }
  if ( is.null( control.file ) || is.null( control.dir ) ) return( .NO.SOURCES )
  plan <- .unstained.plan( control.dir, control.file, unstained.samples = if ( length( extra ) ) extra else NULL )
  data.frame( name = plan$name, path = plan$path,
              source = ifelse( plan$path %in% unstained$file, "additional", "control file" ), stringsAsFactors = FALSE )
}

# Problems with the table: list( errors, warnings ), each a character vector.
.app.sample.issues <- function( tab, sources, store.in.model = FALSE ) {
  errors <- character( 0 )
  warnings <- character( 0 )
  short <- function( f ) {
    f <- basename( f )
    if ( length( f ) > 6 ) paste0( paste( f[ 1:6 ], collapse = ", " ), " and ", length( f ) - 6, " more" ) else
      paste( f, collapse = ", " )
  }
  if ( !is.null( attr( sources, "error" ) ) ) errors <- c( errors, attr( sources, "error" ) )
  if ( is.null( tab ) || !nrow( tab ) )
    return( list( errors = c( errors, "No sample files yet: add a sample folder." ), warnings = warnings ) )
  profiles <- sources$name
  if ( !length( profiles ) )
    errors <- c( errors, "No AF profiles known: choose a control file or a saved model." )
  unknown <- setdiff( stats::na.omit( tab$af.profile ), c( "auto", profiles ) )
  if ( length( profiles ) && length( unknown ) )
    errors <- c( errors, paste0( "AF profiles not given by the control file, model or additional unstained samples: ",
                                 paste( unknown, collapse = ", " ), "." ) )
  bad <- setdiff( unique( tab$particle ), c( "cells", "beads" ) )
  if ( length( bad ) ) errors <- c( errors, paste0( "Particle must be cells or beads, not: ", paste( bad, collapse = ", " ), "." ) )
  dup <- unique( basename( tab$file )[ duplicated( basename( tab$file ) ) ] )
  if ( length( dup ) ) errors <- c( errors, paste0( "File names must be unique across the folders: ", short( dup ), "." ) )

  open <- tab$particle %in% "cells" & tab$af.profile %in% "auto"
  if ( any( open ) )
    warnings <- c( warnings, paste0( sum( open ), " cell file(s) have no AF profile yet; unmix.folder() and ",
                                     "run.autospectral() stop until each has one: ", short( tab$file[ open ] ), "." ) )
  bead.af <- tab$particle %in% "beads" & !is.na( tab$af.profile )
  if ( any( bead.af ) )
    warnings <- c( warnings, paste0( "Bead files with an AF profile (beads are normally unmixed without AF): ",
                                     short( tab$file[ bead.af ] ), "." ) )
  pending <- intersect( stats::na.omit( tab$af.profile ), sources$name[ sources$source == "to extract" ] )
  if ( store.in.model && length( pending ) )
    warnings <- c( warnings, paste0( "AF profiles not yet in the model: ", paste( pending, collapse = ", " ),
                                     ". The sample list is saved, but not stored in the model until a run extracts them ",
                                     "(run.autospectral( unstained.samples = \"unstained_samples.csv\" ))." ) )
  gone <- !file.exists( tab$file )
  if ( any( gone ) ) warnings <- c( warnings, paste0( "Files not found: ", short( tab$file[ gone ] ), "." ) )
  list( errors = errors, warnings = warnings )
}

samples.page.ui <- function( id ) {
  ns <- NS( id )

  div( class = "as-outer",

       div( class = "as-sidebar",
            div( class = "as-section-label", "AF profiles from" ),
            radioButtons( ns( "profile_source" ), label = NULL,
                          choices = c( "Control file" = "control", "Saved model (.rds)" = "model" ) ),
            conditionalPanel(
              "input.profile_source == 'control'", ns = ns,
              shinyFiles::shinyFilesButton( ns( "control_file" ), label = "Choose control file",
                                            title = "Select the control file", multiple = FALSE, class = "btn-dir" ),
              div( class = "dir-display", textOutput( ns( "control_file_display" ) ) ),
              shinyFiles::shinyDirButton( ns( "control_dir" ), label = "Choose control folder",
                                          title = "Select the folder of the control FCS files", class = "btn-dir btn-dir-gap" ),
              div( class = "dir-display", textOutput( ns( "control_dir_display" ) ) ) ),
            conditionalPanel(
              "input.profile_source == 'model'", ns = ns,
              shinyFiles::shinyFilesButton( ns( "model_file" ), label = "Choose model file",
                                            title = "Select a saved AutoSpectral model (.rds)", multiple = FALSE,
                                            class = "btn-dir" ),
              div( class = "dir-display", textOutput( ns( "model_display" ) ) ) ),
            div( class = "as-hint", uiOutput( ns( "profile_list" ) ) ),

            div( class = "as-section-label", "Sample folders" ),
            shinyFiles::shinyDirButton( ns( "add_folder" ), label = "Add folder",
                                        title = "Select a folder of sample FCS files", class = "btn-dir" ),
            div( class = "dir-display", textOutput( ns( "folder_display" ) ) ),
            actionButton( ns( "clear_folders" ), "Remove all", class = "btn-tool btn-sidebar-tool" ),

            div( class = "as-section-label", "Sample list" ),
            shinyFiles::shinyFilesButton( ns( "open_list" ), label = "Open sample list",
                                          title = "Select a sample list (.csv)", multiple = FALSE, class = "btn-dir" ),

            div( class = "as-section-label", "Export" ),
            textInput( ns( "output_filename" ), label = "Output filename", value = "samples.csv" ),
            selectInput( ns( "save_location" ), "Save to",
                         choices = c( "Working directory" = "wd", "First sample folder" = "samples" ) ),
            conditionalPanel( "input.profile_source == 'model'", ns = ns,
                              checkboxInput( ns( "store_in_model" ), "Also store in the model file", value = TRUE ) ),
            actionButton( ns( "save_samples" ), "Save sample list", class = "btn-as-save" ),
            hr( class = "as-hr" ),
            div( class = "as-section-label", "Instructions" ),
            tags$ul( class = "as-instructions",
                     tags$li( "Choose where the AF profiles come from: the control file of the run, or a saved model." ),
                     tags$li( "Add the folders of sample FCS files; files in subfolders are included." ),
                     tags$li( "Select rows (the search box and 'Select all shown' help) and set their AF profile, cells or beads, and correction group." ),
                     tags$li( paste( "'Suggest AF profiles' matches each cell file's forward and side scatter to the unstained samples",
                                     "the profiles come from: the selected rows, or every cell file without a profile.",
                                     "Review the suggestions; poor fits are listed under Notes and warnings." ) ),
                     tags$li( "A sample file that is itself unstained can give an AF profile of its own: select it and tick 'Use as unstained sample'." ),
                     tags$li( paste( "Save: the list is written as a CSV for run.autospectral( samples = ), with unstained_samples.csv",
                                     "beside it; with a model, the list is also stored in the model for unmix.folder()." ) ) )
       ),

       div( class = "as-main",
            div( class = "as-card",
                 div( class = "as-card-header", span( class = "dot" ), "Samples" ),
                 div( class = "tbl-toolbar",
                      actionButton( ns( "select_shown" ), "Select all shown", class = "btn-tool" ),
                      actionButton( ns( "select_none" ), "Select none", class = "btn-tool" ),
                      actionButton( ns( "suggest" ), "Suggest AF profiles from scatter", class = "btn-tool" ) ),
                 div( class = "as-dt-wrapper as-resizable", DT::DTOutput( ns( "samples_table" ) ) ),

                 conditionalPanel(
                   "output.row_selected", ns = ns,
                   div( class = "row-editor",
                        div( class = "editor-grid editor-grid-samples",
                             div( class = "editor-field",
                                  tags$label( "AF profile" ),
                                  selectInput( ns( "edit_profile" ), label = NULL, choices = c( "(keep)" = "" ), width = "100%" ) ),
                             div( class = "editor-field",
                                  tags$label( "particle" ),
                                  selectInput( ns( "edit_particle" ), label = NULL,
                                               choices = c( "(keep)" = "", "cells", "beads" ), width = "100%" ) ),
                             div( class = "editor-field",
                                  tags$label( "correction.group" ),
                                  selectizeInput( ns( "edit_group" ), label = NULL, choices = c( "(keep)" = "" ), width = "100%",
                                                  options = list( create = TRUE, placeholder = "(keep)" ) ) ),
                             div( class = "editor-field",
                                  tags$label( "Clear group" ),
                                  checkboxInput( ns( "clear_group" ), label = NULL, value = FALSE ) ),
                             div( class = "editor-field",
                                  tags$label( "Use as unstained sample" ),
                                  checkboxInput( ns( "as_unstained" ), label = NULL, value = FALSE ) ) ),
                        div( class = "editor-apply-row",
                             actionButton( ns( "apply_edit" ), "Apply to selected row(s)", class = "btn-as-primary btn-inline" ),
                             p( class = "row-editor-hint",
                                paste( "Fields left at (keep) are not changed. 'Use as unstained sample' gives each selected",
                                       "cell file an AF profile of its own, named after the file, and unmixes it with that profile." ) ) ) ) )
            ),
            div( class = "as-card",
                 div( class = "as-card-header", span( class = "dot dot-green" ), "Check" ),
                 div( id = ns( "check_panel" ), class = "as-check-output",
                      textOutput( ns( "check_output" ), container = pre ) ) ),
            notes.panel.ui( ns ),
            unstained.card.ui( ns )
       )
  )
}

# `asp`: the app's parameter list (reactive); `controls`: the Control file
# page's reactive (control.dir, control.file); `unstained`: the shared list
# of additional unstained samples. Returns a reactive list: the sample table,
# the model path, the sample folders, and the control folder and file.
samples.page.server <- function( id, asp, controls, unstained ) {
  moduleServer( id, function( input, output, session ) {

    roots <- .app.roots()
    shinyFiles::shinyFileChoose( input, "control_file", roots = roots, session = session, filetypes = "csv" )
    shinyFiles::shinyDirChoose( input, "control_dir", roots = roots, session = session, allowDirCreate = FALSE )
    shinyFiles::shinyFileChoose( input, "model_file", roots = roots, session = session, filetypes = "rds" )
    shinyFiles::shinyDirChoose( input, "add_folder", roots = roots, session = session, allowDirCreate = FALSE )
    shinyFiles::shinyFileChoose( input, "open_list", roots = roots, session = session, filetypes = "csv" )
    notes <- .app.notes.server( input, output, session )

    # `kept`: rows of files whose folder was removed, so their settings come
    # back if the folder is added again. `fit`: share of each file's events
    # outside its suggested reference (from the last suggestion).
    rv <- reactiveValues( table = NULL, kept = NULL, folders = character( 0 ), model = NULL,
                          model.path = NULL, control.file = NULL, control.dir = NULL,
                          fit = stats::setNames( numeric( 0 ), character( 0 ) ) )

    .picked.file <- function( x ) {
      p <- shinyFiles::parseFilePaths( roots, x )
      if ( nrow( p ) ) as.character( p$datapath[ 1 ] ) else NULL
    }
    .picked.dir <- function( x ) {
      p <- shinyFiles::parseDirPath( roots, x )
      if ( length( p ) ) as.character( p ) else NULL
    }

    # ---- Where the AF profiles come from ----
    # The Control file page's saved file and folder, unless chosen here.
    observeEvent( controls(), {
      ctl <- controls()
      if ( !is.null( ctl$control.file ) ) rv$control.file <- ctl$control.file
      if ( !is.null( ctl$control.dir ) ) rv$control.dir <- ctl$control.dir
    } )
    observeEvent( input$control_file, {
      f <- .picked.file( input$control_file )
      if ( is.null( f ) ) return()
      rv$control.file <- f
      if ( is.null( rv$control.dir ) ) rv$control.dir <- dirname( f )
    } )
    observeEvent( input$control_dir, {
      d <- .picked.dir( input$control_dir )
      if ( !is.null( d ) ) rv$control.dir <- d
    } )
    observeEvent( input$model_file, {
      f <- .picked.file( input$model_file )
      if ( is.null( f ) ) return()
      m <- tryCatch( readRDS( f ), error = function( e ) e )
      if ( !inherits( m, "autospectral.model" ) ) {
        showNotification( paste0( "Not an AutoSpectral model: ", basename( f ),
                                  if ( inherits( m, "error" ) ) paste0( " (", conditionMessage( m ), ")" ) ),
                          type = "error" )
        return()
      }
      rv$model <- m
      rv$model.path <- f
      if ( !is.null( m$samples ) && nrow( m$samples ) && ( is.null( rv$table ) || !nrow( rv$table ) ) ) {
        stored <- .app.sample.table( m$samples )
        rv$folders <- unique( dirname( stored$file[ file.exists( stored$file ) ] ) )
        rv$table <- stored
        showNotification( paste0( "Loaded the model's sample table (", nrow( stored ), " files)." ), type = "message" )
      }
    } )

    output$control_file_display <- renderText( if ( is.null( rv$control.file ) ) "No control file chosen" else rv$control.file )
    output$control_dir_display <- renderText( if ( is.null( rv$control.dir ) ) "No control folder chosen" else rv$control.dir )
    output$model_display <- renderText( if ( is.null( rv$model.path ) ) "No model chosen" else rv$model.path )

    sources <- reactive( {
      req( input$profile_source )
      tryCatch( .app.profile.sources( input$profile_source, rv$control.dir, rv$control.file, rv$model, unstained() ),
                error = function( e ) {
                  out <- .NO.SOURCES
                  attr( out, "error" ) <- conditionMessage( e )
                  out
                } )
    } )
    profiles <- reactive( sources()$name )

    output$profile_list <- renderUI( {
      s <- sources()
      if ( !nrow( s ) ) return( "No AF profiles yet." )
      tagList( "AF profiles:",
               tags$ul( class = "as-profile-list",
                        lapply( seq_len( nrow( s ) ), function( i )
                          tags$li( s$name[ i ], span( class = "as-optional", paste0( " (", s$source[ i ], ")" ) ) ) ) ) )
    } )

    observe( {
      p <- profiles()
      updateSelectInput( session, "edit_profile",
                         choices = c( "(keep)" = "", stats::setNames( p, p ), "(no AF)" = "<none>" ) )
    } )

    .app.unstained.server( input, output, session, unstained, roots,
                           taken = reactive( setdiff( profiles(), unstained()$af.profile ) ), notes )

    # ---- Sample folders and lists ----
    # Rows earlier in the list win: the table, then rows kept from removed
    # folders, then the model's sample table.
    .known.rows <- function() {
      out <- NULL
      stored <- if ( is.null( rv$model$samples ) ) NULL else .app.sample.table( rv$model$samples )
      for ( part in list( rv$table, rv$kept, stored ) ) {
        if ( is.null( part ) || !nrow( part ) ) next
        out <- if ( is.null( out ) ) part else
          rbind( out, part[ !basename( part$file ) %in% basename( out$file ), , drop = FALSE ] )
      }
      out
    }

    .rebuild <- function( folders ) {
      existing <- .known.rows()
      rv$folders <- folders
      rv$table <- if ( length( folders ) ) .app.sample.rows( folders, profiles(), existing ) else NULL
      rv$kept <- if ( is.null( existing ) || is.null( rv$table ) ) existing else
        existing[ !basename( existing$file ) %in% basename( rv$table$file ), , drop = FALSE ]
    }

    observeEvent( input$add_folder, {
      d <- .picked.dir( input$add_folder )
      if ( is.null( d ) || d %in% rv$folders ) return()
      n <- length( .app.list.fcs( d ) )
      if ( !n ) {
        showNotification( paste0( "No FCS files in ", d, " or its subfolders." ), type = "warning" )
        return()
      }
      .rebuild( c( rv$folders, d ) )
      showNotification( paste0( n, " FCS file(s) added from ", basename( d ), "." ), type = "message" )
    } )

    observeEvent( input$clear_folders, .rebuild( character( 0 ) ) )

    observeEvent( input$open_list, {
      f <- .picked.file( input$open_list )
      if ( is.null( f ) ) return()
      tab <- tryCatch( .app.sample.table( utils::read.csv( f, stringsAsFactors = FALSE, check.names = FALSE ) ),
                       error = function( e ) {
                         showNotification( conditionMessage( e ), type = "error" )
                         NULL
                       } )
      if ( is.null( tab ) ) return()
      rv$table <- tab
      rv$folders <- unique( dirname( tab$file ) )
      extra.path <- file.path( dirname( f ), "unstained_samples.csv" )
      if ( file.exists( extra.path ) ) {
        extra <- tryCatch( utils::read.csv( extra.path, stringsAsFactors = FALSE )[ , c( "af.profile", "file" ) ],
                           error = function( e ) NULL )
        if ( !is.null( extra ) ) {
          cur <- unstained()
          unstained( rbind( cur, extra[ !extra$file %in% cur$file, , drop = FALSE ] ) )
        }
      }
      updateTextInput( session, "output_filename", value = basename( f ) )
      showNotification( paste0( "Opened ", basename( f ), " (", nrow( tab ), " files)." ), type = "message" )
    } )

    output$folder_display <- renderText( {
      if ( !length( rv$folders ) ) "No folders added" else paste( rv$folders, collapse = "\n" )
    } )

    # ---- Table ----
    output$samples_table <- DT::renderDT( {
      req( rv$table )
      tab <- rv$table
      fit <- unname( rv$fit[ basename( tab$file ) ] )
      display <- data.frame(
        file             = basename( tab$file ),
        folder           = basename( dirname( tab$file ) ),
        particle         = tab$particle,
        af.profile       = ifelse( is.na( tab$af.profile ), "(no AF)",
                                   ifelse( tab$af.profile == "auto", "not chosen", tab$af.profile ) ),
        correction.group = ifelse( is.na( tab$correction.group ), "", tab$correction.group ),
        scatter.fit      = ifelse( is.na( fit ), "",
                                   sprintf( "%.1f%% outside%s", 100 * fit,
                                            ifelse( !is.na( fit ) & fit >= .AF.ASSIGN.POOR.FIT.SHARE, ": check", "" ) ) ),
        stringsAsFactors = FALSE )
      dt <- DT::datatable( display,
                           selection = list( mode = "multiple", target = "row" ),
                           rownames = FALSE, escape = TRUE,
                           options = list( dom = "fti", paging = FALSE, ordering = FALSE, autoWidth = FALSE ),
                           class = "stripe hover compact" )
      DT::formatStyle( dt, "af.profile", color = DT::styleEqual( "not chosen", "#c0392b" ),
                       fontWeight = DT::styleEqual( "not chosen", "600" ) )
    }, server = TRUE )

    proxy <- DT::dataTableProxy( "samples_table" )
    observeEvent( input$select_shown, DT::selectRows( proxy, input$samples_table_rows_all ) )
    observeEvent( input$select_none, DT::selectRows( proxy, NULL ) )

    output$row_selected <- reactive( length( input$samples_table_rows_selected ) > 0 )
    outputOptions( output, "row_selected", suspendWhenHidden = FALSE )

    observe( {
      groups <- sort( unique( stats::na.omit( rv$table$correction.group ) ) )
      updateSelectizeInput( session, "edit_group", choices = c( "(keep)" = "", groups ), server = FALSE )
    } )

    # ---- Apply editor ----
    observeEvent( input$apply_edit, {
      req( rv$table )
      sel <- input$samples_table_rows_selected
      if ( !length( sel ) ) {
        showNotification( "No rows selected.", type = "warning" )
        return()
      }
      tab <- rv$table
      if ( nzchar( input$edit_particle ) ) {
        # beads take no AF; former bead files made cells wait for a profile
        was.beads <- sel[ tab$particle[ sel ] %in% "beads" ]
        tab$particle[ sel ] <- input$edit_particle
        if ( input$edit_particle == "beads" ) tab$af.profile[ sel ] <- NA_character_
        if ( input$edit_particle == "cells" ) tab$af.profile[ was.beads ] <- "auto"
      }
      if ( nzchar( input$edit_profile ) )
        tab$af.profile[ sel ] <- if ( input$edit_profile == "<none>" ) NA_character_ else input$edit_profile
      if ( isTRUE( input$clear_group ) ) {
        tab$correction.group[ sel ] <- NA_character_
      } else if ( length( input$edit_group ) && nzchar( input$edit_group ) ) {
        tab$correction.group[ sel ] <- input$edit_group
      }
      if ( isTRUE( input$as_unstained ) ) {
        cells <- sel[ tab$particle[ sel ] %in% "cells" ]
        if ( length( cells ) < length( sel ) ) notes( "Use as unstained sample", "Bead files were not added as unstained samples." )
        if ( length( cells ) ) {
          files <- normalizePath( tab$file[ cells ] )
          extra <- .app.add.unstained( unstained(), files, setdiff( profiles(), unstained()$af.profile ) )
          unstained( extra )
          tab$af.profile[ cells ] <- extra$af.profile[ match( files, extra$file ) ]
        }
      }
      rv$table <- tab
      updateCheckboxInput( session, "clear_group", value = FALSE )
      updateCheckboxInput( session, "as_unstained", value = FALSE )
      showNotification( paste0( "Applied to ", length( sel ), " row(s)." ), type = "message" )
    } )

    # ---- Suggest AF profiles from scatter ----
    observeEvent( input$suggest, {
      req( rv$table )
      tab <- rv$table
      sel <- input$samples_table_rows_selected
      targets <- if ( length( sel ) ) sel[ tab$particle[ sel ] %in% "cells" ] else
        which( tab$particle %in% "cells" & tab$af.profile %in% "auto" )
      src <- sources()
      refs <- src[ !is.na( src$path ) & file.exists( src$path ), , drop = FALSE ]
      if ( !length( targets ) ) {
        showNotification( "No cell files to suggest for: select rows, or leave some cell files without a profile.",
                          type = "warning" )
        return()
      }
      if ( !nrow( src ) ) {
        notes( "Suggest AF profiles", "No AF profiles yet: choose a control file or a saved model first." )
        return()
      }
      if ( !nrow( refs ) || is.null( asp() ) ) {
        notes( "Suggest AF profiles", paste( "None of the unstained files the AF profiles come from was found on this computer,",
                                             "so nothing can be suggested." ) )
        return()
      }
      res <- withProgress( message = "Suggesting AF profiles", value = 0, {
        n.steps <- length( unique( refs$path ) ) + length( targets )
        tryCatch( suggest.af.profiles( tab$file[ targets ], stats::setNames( refs$path, refs$name ), asp(),
                                       progress = function( text ) incProgress( 1 / n.steps, detail = text ) ),
                  error = function( e ) e )
      } )
      if ( inherits( res, "error" ) ) {
        notes( "Suggest AF profiles", conditionMessage( res ) )
        return()
      }
      s <- res$suggestions
      tab$af.profile[ match( s$file, tab$file ) ] <- s$af.profile
      rv$table <- tab
      fit <- rv$fit
      fit[ basename( s$file ) ] <- s$outside
      rv$fit <- fit
      used <- table( s$af.profile )
      out <- paste0( "Profiles suggested for ", nrow( s ), " of ", length( targets ), " cell file(s): ",
                     paste0( names( used ), " ", as.integer( used ), collapse = ", " ), "." )
      poor <- s[ s$poor.fit, , drop = FALSE ]
      if ( nrow( poor ) )
        out <- c( out, paste0( basename( poor$file ), ": ", sprintf( "%.1f%%", 100 * poor$outside ),
                               " of events outside the scatter of ", poor$references, "; check this file's profile." ) )
      if ( length( res$skipped ) ) out <- c( out, paste0( "Not scored: ", basename( names( res$skipped ) ), " (", res$skipped, ")." ) )
      if ( length( res$unused.references ) )
        out <- c( out, paste0( "Unstained file not used: ", basename( names( res$unused.references ) ), " (",
                               res$unused.references, ")." ) )
      out <- c( out, paste( "A file is matched to the unstained sample it most resembles in forward and side scatter,",
                            "which does not guarantee matching autofluorescence: review before saving." ) )
      notes( "Suggest AF profiles", out )
    } )

    # ---- Check ----
    in.model <- reactive( identical( input$profile_source, "model" ) && isTRUE( input$store_in_model ) && !is.null( rv$model ) )
    issues <- reactive( .app.sample.issues( rv$table, sources(), in.model() ) )
    output$check_output <- renderText( {
      x <- issues()
      parts <- character( 0 )
      if ( length( x$errors ) ) parts <- c( parts, paste0( "ERRORS:\n", paste( paste0( "  - ", x$errors ), collapse = "\n" ) ) )
      if ( length( x$warnings ) ) parts <- c( parts, paste0( "WARNINGS:\n", paste( paste0( "  - ", x$warnings ), collapse = "\n" ) ) )
      if ( !length( parts ) ) paste0( nrow( rv$table ), " files; every cell file has its AF profile." ) else
        paste( parts, collapse = "\n\n" )
    } )
    outputOptions( output, "check_output", suspendWhenHidden = FALSE )
    observe( {
      x <- issues()
      .app.check.class( "check_panel",
                        if ( length( x$errors ) ) "has-errors" else if ( length( x$warnings ) ) "has-warnings" else "all-ok" )
    } )

    # ---- Save ----
    .save.path <- reactive( {
      outname <- trimws( input$output_filename )
      if ( outname == "" ) outname <- "samples.csv"
      if ( !grepl( "\\.csv$", outname, ignore.case = TRUE ) ) outname <- paste0( outname, ".csv" )
      dir <- if ( input$save_location == "samples" && length( rv$folders ) ) rv$folders[ 1 ] else .app.dir()
      file.path( dir, outname )
    } )

    .write.samples <- function() {
      tab <- rv$table[ , .SAMPLE.COLUMNS ]
      path <- .save.path()
      pending <- intersect( stats::na.omit( tab$af.profile ), sources()$name[ sources()$source == "to extract" ] )
      store <- in.model() && !length( pending )
      model <- if ( store ) tryCatch( set.model.samples( rv$model, tab ), error = function( e ) e ) else NULL
      if ( inherits( model, "error" ) ) {
        showNotification( conditionMessage( model ), type = "error", duration = 12 )
        return()
      }
      utils::write.csv( tab, path, row.names = FALSE )
      extra <- .app.write.unstained( unstained(), dirname( path ) )
      msg <- paste0( "Saved: ", path, if ( !is.null( extra ) ) paste0( " and ", basename( extra ) ) )
      if ( store ) {
        .app.save.rds( model, rv$model.path )
        rv$model <- model
        msg <- paste0( msg, ", and the sample table in ", basename( rv$model.path ) )
      }
      showNotification( msg, type = "message", duration = 8 )
    }

    observeEvent( input$save_samples, {
      req( rv$table )
      x <- issues()
      if ( length( x$errors ) ) {
        showNotification( "The sample list has errors: not saved.", type = "error" )
        return()
      }
      if ( file.exists( .save.path() ) ) {
        showModal( modalDialog( title = "Replace file", paste0( basename( .save.path() ), " exists. Replace it?" ),
                                footer = tagList( modalButton( "Cancel" ),
                                                  actionButton( session$ns( "confirm_replace" ), "Replace",
                                                                class = "btn-danger" ) ) ) )
        return()
      }
      .write.samples()
    } )
    observeEvent( input$confirm_replace, {
      removeModal()
      .write.samples()
    } )

    reactive( list( table = rv$table, model.path = rv$model.path, folders = rv$folders,
                    control.dir = rv$control.dir, control.file = rv$control.file ) )
  } )
}
