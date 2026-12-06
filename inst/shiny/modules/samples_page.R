# samples_page.R
#
# Samples page: the per-sample table of the noise-model unmixing (one row per
# sample FCS file: AF profile, cells or beads, correction group), saved as a
# CSV for run.autospectral( samples = ) and, when a model was opened, into
# the model with set.model.samples() for unmix.folder().

.SAMPLE.COLUMNS <- c( "file", "particle", "af.profile", "correction.group" )

# The table for the FCS files directly inside `folders`: define.sample.table()
# defaults, with the rows of `existing` (matched on file name) kept.
.app.sample.rows <- function( folders, profiles, existing = NULL ) {
  files <- unlist( lapply( folders, list.files, pattern = "\\.fcs$", ignore.case = TRUE, full.names = TRUE ) )
  if ( !length( files ) ) return( NULL )
  tab <- define.sample.table( files, af.profile = if ( length( profiles ) == 1L ) profiles else NULL )
  if ( !is.null( existing ) && nrow( existing ) ) {
    hit <- match( basename( tab$file ), basename( existing$file ) )
    known <- !is.na( hit )
    cols <- setdiff( .SAMPLE.COLUMNS, "file" )
    tab[ known, cols ] <- existing[ hit[ known ], cols ]
  }
  tab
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

# The AF profiles a run with this control file will extract (named by file
# stem), as in run.autospectral().
.app.control.profiles <- function( control.dir, control.file ) {
  .unstained.plan( control.dir, control.file )$name
}

# Problems with the table: list( errors, warnings ), each a character vector.
.app.sample.issues <- function( tab, profiles ) {
  errors <- character( 0 )
  warnings <- character( 0 )
  short <- function( f ) {
    f <- basename( f )
    if ( length( f ) > 6 ) paste0( paste( f[ 1:6 ], collapse = ", " ), " and ", length( f ) - 6, " more" ) else
      paste( f, collapse = ", " )
  }

  if ( is.null( tab ) || !nrow( tab ) ) return( list( errors = "No sample files yet: add a sample folder.",
                                                      warnings = character( 0 ) ) )
  if ( !length( profiles ) )
    errors <- c( errors, "No AF profiles known: choose a control file or a saved model." )
  unknown <- setdiff( stats::na.omit( tab$af.profile ), c( "auto", profiles ) )
  if ( length( profiles ) && length( unknown ) )
    errors <- c( errors, paste0( "AF profiles not given by the control file or model: ",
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
              shinyFiles::shinyDirButton( ns( "control_dir" ), label = "Choose control folder",
                                          title = "Select the folder of the control FCS files", class = "btn-dir btn-dir-gap" ),
              div( class = "dir-display", textOutput( ns( "control_display" ) ) ) ),
            conditionalPanel(
              "input.profile_source == 'model'", ns = ns,
              shinyFiles::shinyFilesButton( ns( "model_file" ), label = "Choose model file",
                                            title = "Select a saved AutoSpectral model (.rds)", multiple = FALSE,
                                            class = "btn-dir" ),
              div( class = "dir-display", textOutput( ns( "model_display" ) ) ) ),
            div( class = "as-hint", textOutput( ns( "profile_list" ) ) ),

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
                     tags$li( "Add the folders of sample FCS files (files directly inside each folder)." ),
                     tags$li( "Select rows (the search box and 'Select all shown' help) and set their AF profile, cells or beads, and correction group." ),
                     tags$li( "Bead files are unmixed without AF. Cell files need an AF profile, or '(no AF)'." ),
                     tags$li( "Save: the list is written as a CSV for run.autospectral( samples = ); with a model, it is also stored in the model for unmix.folder()." ) )
       ),

       div( class = "as-main",
            div( class = "as-card",
                 div( class = "as-card-header", span( class = "dot" ), "Samples" ),
                 div( class = "tbl-toolbar",
                      actionButton( ns( "select_shown" ), "Select all shown", class = "btn-tool" ),
                      actionButton( ns( "select_none" ), "Select none", class = "btn-tool" ) ),
                 div( class = "as-dt-wrapper", DT::DTOutput( ns( "samples_table" ) ) ),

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
                                  checkboxInput( ns( "clear_group" ), label = NULL, value = FALSE ) ) ),
                        div( class = "editor-apply-row",
                             actionButton( ns( "apply_edit" ), "Apply to selected row(s)", class = "btn-as-primary btn-inline" ),
                             p( class = "row-editor-hint", "Fields left at (keep) are not changed." ) ) ) )
            ),
            div( class = "as-card",
                 div( class = "as-card-header", span( class = "dot dot-green" ), "Check" ),
                 div( id = ns( "check_panel" ), class = "as-check-output",
                      textOutput( ns( "check_output" ), container = pre ) ) )
       )
  )
}

# `controls`: the Control file page's reactive (control.dir, control.file).
samples.page.server <- function( id, controls ) {
  moduleServer( id, function( input, output, session ) {

    roots <- .app.roots()
    shinyFiles::shinyFileChoose( input, "control_file", roots = roots, session = session, filetypes = "csv" )
    shinyFiles::shinyDirChoose( input, "control_dir", roots = roots, session = session, allowDirCreate = FALSE )
    shinyFiles::shinyFileChoose( input, "model_file", roots = roots, session = session, filetypes = "rds" )
    shinyFiles::shinyDirChoose( input, "add_folder", roots = roots, session = session, allowDirCreate = FALSE )
    shinyFiles::shinyFileChoose( input, "open_list", roots = roots, session = session, filetypes = "csv" )

    # `kept`: rows of files whose folder was removed, so their settings come
    # back if the folder is added again.
    rv <- reactiveValues( table = NULL, kept = NULL, folders = character( 0 ), model = NULL,
                          model.path = NULL, control.file = NULL, control.dir = NULL )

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
      if ( !is.null( m$samples ) && nrow( m$samples ) ) {
        stored <- .app.sample.table( m$samples )
        if ( is.null( rv$table ) || !nrow( rv$table ) ) {
          rv$folders <- unique( dirname( stored$file[ file.exists( stored$file ) ] ) )
          rv$table <- stored
          showNotification( paste0( "Loaded the model's sample table (", nrow( stored ), " files)." ), type = "message" )
        }
      }
    } )

    output$control_display <- renderText( {
      if ( is.null( rv$control.file ) ) return( "No control file chosen" )
      paste0( rv$control.file, "\nControls in: ", if ( is.null( rv$control.dir ) ) "?" else rv$control.dir )
    } )
    output$model_display <- renderText( if ( is.null( rv$model.path ) ) "No model chosen" else rv$model.path )

    profiles <- reactive( {
      if ( input$profile_source == "model" ) {
        if ( is.null( rv$model ) ) return( character( 0 ) )
        return( names( rv$model$af.profiles ) )
      }
      if ( is.null( rv$control.file ) || is.null( rv$control.dir ) ) return( character( 0 ) )
      tryCatch( .app.control.profiles( rv$control.dir, rv$control.file ),
                error = function( e ) {
                  showNotification( conditionMessage( e ), type = "error" )
                  character( 0 )
                } )
    } )

    output$profile_list <- renderText( {
      p <- profiles()
      if ( !length( p ) ) "No AF profiles yet." else paste0( "AF profiles: ", paste( p, collapse = ", " ) )
    } )

    observe( {
      p <- profiles()
      updateSelectInput( session, "edit_profile",
                         choices = c( "(keep)" = "", stats::setNames( p, p ), "(no AF)" = "<none>" ) )
    } )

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
      n <- length( list.files( d, pattern = "\\.fcs$", ignore.case = TRUE ) )
      if ( !n ) {
        showNotification( paste0( "No FCS files directly inside ", d, "." ), type = "warning" )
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
      display <- data.frame(
        file             = basename( tab$file ),
        folder           = basename( dirname( tab$file ) ),
        particle         = tab$particle,
        af.profile       = ifelse( is.na( tab$af.profile ), "(no AF)",
                                   ifelse( tab$af.profile == "auto", "not chosen", tab$af.profile ) ),
        correction.group = ifelse( is.na( tab$correction.group ), "", tab$correction.group ),
        stringsAsFactors = FALSE )
      DT::formatStyle(
        DT::datatable( display,
                       selection = list( mode = "multiple", target = "row" ),
                       rownames = FALSE, escape = TRUE,
                       options = list( dom = "ftip", scrollX = TRUE, scrollY = "320px", scrollCollapse = TRUE,
                                       paging = FALSE, ordering = FALSE ),
                       class = "stripe hover compact" ),
        "af.profile", color = DT::styleEqual( "not chosen", "#c0392b" ),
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
      rv$table <- tab
      updateCheckboxInput( session, "clear_group", value = FALSE )
      showNotification( paste0( "Applied to ", length( sel ), " row(s)." ), type = "message" )
    } )

    # ---- Check ----
    issues <- reactive( .app.sample.issues( rv$table, profiles() ) )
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
      in.model <- input$profile_source == "model" && isTRUE( input$store_in_model ) && !is.null( rv$model )
      model <- if ( in.model ) tryCatch( set.model.samples( rv$model, tab ), error = function( e ) e ) else NULL
      if ( inherits( model, "error" ) ) {
        showNotification( conditionMessage( model ), type = "error", duration = 12 )
        return()
      }
      utils::write.csv( tab, path, row.names = FALSE )
      msg <- paste0( "Saved: ", path )
      if ( in.model ) {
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

    reactive( list( table = rv$table, model.path = rv$model.path ) )
  } )
}
