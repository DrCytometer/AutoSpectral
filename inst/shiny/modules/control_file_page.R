# control_file_page.R
#
# Control file page: builds the control table of a folder of single-stained
# controls (FCS files in the folder and its subfolders) with
# create.control.file(), lets the user edit it, checks it with
# check.control.file() and saves it.

# The control table of a folder, ready for editing: logical columns as
# logicals, gate.define TRUE where unset, and the unstained flag on the AF
# and Negative rows. Returns list( df, detectors, notes ).
.app.control.table <- function( control.dir, asp ) {
  files <- .app.list.fcs( control.dir )
  if ( length( files ) < 2 ) stop( "Fewer than two FCS files in ", control.dir, " and its subfolders.", call. = FALSE )
  made <- .app.with.notes(
    create.control.file( control.dir, asp, control.files = files, fill.gate.name = FALSE, write = FALSE ) )
  df <- made$value
  rownames( df ) <- NULL
  for ( cn in c( "large.gate", "is.viability", "gate.define" ) )
    df[[ cn ]] <- as.logical( df[[ cn ]] )
  df$gate.define[ is.na( df$gate.define ) ] <- TRUE
  df$is_unstained <- df$fluorophore %in% "AF" | grepl( "negative", df$fluorophore, ignore.case = TRUE )
  list( df = df, detectors = .app.detectors( control.dir, df$filename[ 1 ], asp ),
        notes = c( made$notes, .app.cytometer.notes( control.dir, files, asp ) ) )
}

# Stained controls sharing a fluorophore name (cells and beads of one
# conjugate, say), collapsed to one row each. The cells control is shown
# where there is one, otherwise the first; the others are kept aside in
# `alts`, by fluorophore, with their own settings, to be switched in from
# the filename drop-down. Returns list( df, alts ).
.app.collapse.duplicates <- function( df ) {
  key <- df$fluorophore
  stained <- !is.na( key ) & key != "" & key != "No match" & !( df$is_unstained %in% TRUE )
  dup <- stained & ( duplicated( key ) | duplicated( key, fromLast = TRUE ) )
  if ( !any( dup ) ) return( list( df = df, alts = list() ) )
  keep <- !dup
  alts <- list()
  for ( f in unique( key[ dup ] ) ) {
    idx <- which( dup & key == f )
    shown <- idx[ which.max( df$control.type[ idx ] %in% "cells" ) ]
    keep[ shown ] <- TRUE
    alts[[ f ]] <- df[ setdiff( idx, shown ), , drop = FALSE ]
  }
  out <- df[ keep, , drop = FALSE ]
  rownames( out ) <- NULL
  list( df = out, alts = alts )
}

.app.duplicate.note <- function( alts ) {
  if ( !length( alts ) ) return( character( 0 ) )
  paste0( length( alts ), " fluorophores have more than one control (", paste( names( alts ), collapse = ", " ),
          "). Each is shown as one row; the filename drop-down switches between its controls." )
}

# The filename cell of a row with alternative controls: a drop-down that
# reports the chosen file to `input.id` without selecting the table row.
.app.control.select <- function( input.id, row, current, files ) {
  files <- sort( unique( files ) )
  opts <- vapply( files, function( f )
    paste0( "<option value=\"", htmltools::htmlEscape( f, attribute = TRUE ), "\"",
            if ( identical( f, current ) ) " selected" else "", ">", htmltools::htmlEscape( f ), "</option>" ),
    character( 1 ) )
  paste0( "<select class=\"as-dup-select\"",
          " onmousedown=\"event.stopPropagation();\" onclick=\"event.stopPropagation();\"",
          " ondblclick=\"event.stopPropagation();\"",
          " onchange=\"Shiny.setInputValue('", input.id, "', {row: ", row,
          ", file: this.value}, {priority: 'event'});\">", paste( opts, collapse = "" ), "</select>" )
}

# Words of each cytometer's $CYT keyword, by a word of its parameter-set name.
.CYT.PATTERNS <- c( Aurora = "aurora|northern", ID7000 = "id7000|sony", Discover = "discover", Opteon = "opteon",
                    Mosaic = "mosaic", Xenith = "xenith", Bigfoot = "bigfoot", Symphony = "symphony", CytoStellar = "stellar" )

# A note naming the control files whose $CYT keyword does not look like the
# cytometer chosen at the top of the app.
.app.cytometer.notes <- function( control.dir, files, asp ) {
  hit <- vapply( names( .CYT.PATTERNS ), function( n ) grepl( n, asp$cytometer, ignore.case = TRUE ), logical( 1 ) )
  if ( !any( hit ) ) return( character( 0 ) )
  cyt <- vapply( files, function( f ) {
    k <- tryCatch( readFCSheader( file.path( control.dir, f ), keyword = "$CYT" )[[ 1 ]], error = function( e ) NULL )
    if ( is.null( k ) || !length( k ) ) NA_character_ else as.character( k[ 1 ] )
  }, character( 1 ) )
  off <- !is.na( cyt ) & !grepl( .CYT.PATTERNS[ hit ][ 1 ], cyt, ignore.case = TRUE )
  if ( !any( off ) ) return( character( 0 ) )
  vapply( unique( cyt[ off ] ), function( k )
    paste0( "Acquired on \"", k, "\", not the ", asp$cytometer, " chosen at the top: ",
            paste( basename( files[ off & cyt == k ] ), collapse = ", " ), "." ), character( 1 ) )
}

# A saved control file, in the page's column types.
.app.read.control.file <- function( path ) {
  df <- utils::read.csv( path, stringsAsFactors = FALSE, colClasses = "character", na.strings = character( 0 ) )
  need <- c( "filename", "fluorophore", "marker", "channel", "control.type", "universal.negative" )
  if ( !all( need %in% names( df ) ) )
    stop( "Not a control file: it needs the columns ", paste( need, collapse = ", " ), ".", call. = FALSE )
  for ( cn in c( "large.gate", "is.viability", "gate.name", "gate.define" ) ) if ( !cn %in% names( df ) ) df[[ cn ]] <- ""
  for ( cn in c( "large.gate", "is.viability", "gate.define" ) ) df[[ cn ]] <- as.logical( df[[ cn ]] )
  df$gate.define[ is.na( df$gate.define ) ] <- TRUE
  df$is_unstained <- df$fluorophore %in% "AF" | grepl( "negative", df$fluorophore, ignore.case = TRUE )
  df
}

# The spectral detectors of a control file, for the channel column.
.app.detectors <- function( control.dir, file, asp ) {
  ch <- colnames( readFCS( file.path( control.dir, file ), end.row = 1 ) )
  skip <- asp$non.spectral.channel
  if ( is.null( skip ) ) skip <- c( "Time", "FSC", "SSC" )
  ch[ !grepl( paste0( "^(", paste( skip, collapse = "|" ), ")" ), ch, ignore.case = TRUE ) ]
}

.app.check.result <- function( x ) {
  empty <- data.frame( severity = character( 0 ), rule = character( 0 ),
                       message = character( 0 ), stringsAsFactors = FALSE )
  if ( is.null( x ) || ( is.logical( x ) && isTRUE( x ) ) ) return( empty )
  if ( is.data.frame( x ) ) {
    if ( !nrow( x ) ) return( empty )
    for ( m in setdiff( c( "severity", "rule", "message" ), colnames( x ) ) ) x[[ m ]] <- NA_character_
    return( x[ , c( "severity", "rule", "message" ), drop = FALSE ] )
  }
  data.frame( severity = "error", rule = "unexpected_result",
              message = "check.control.file() returned an unexpected format",
              stringsAsFactors = FALSE )
}

.app.control.export <- function( df ) {
  df <- df[ , setdiff( colnames( df ), "is_unstained" ), drop = FALSE ]
  for ( cn in c( "large.gate", "is.viability", "gate.define" ) )
    if ( cn %in% colnames( df ) )
      df[[ cn ]] <- ifelse( is.na( df[[ cn ]] ), NA, as.character( df[[ cn ]] ) )
  df
}

.app.empty.row <- function( df ) {
  r <- df[ NA_integer_, , drop = FALSE ]
  for ( cn in colnames( r ) ) {
    if ( is.logical( r[[ cn ]] ) ) r[[ cn ]] <- FALSE
    else if ( is.numeric( r[[ cn ]] ) ) r[[ cn ]] <- NA_real_
    else r[[ cn ]] <- ""
  }
  r
}

# Editor fields: wrapper div id, table column, overwrite checkbox id.
.CONTROL.FIELDS <- list(
  list( div = "fld_control_type",  col = "control.type",       ow = "ow_control_type" ),
  list( div = "fld_channel",       col = "channel",            ow = "ow_channel" ),
  list( div = "fld_universal_neg", col = "universal.negative", ow = "ow_universal_neg" ),
  list( div = "fld_gate_name",     col = "gate.name",          ow = "ow_gate_name" ),
  list( div = "fld_is_unstained",  col = "is_unstained",       ow = "ow_is_unstained" ),
  list( div = "fld_large_gate",    col = "large.gate",         ow = "ow_large_gate" ),
  list( div = "fld_is_viability",  col = "is.viability",       ow = "ow_is_viability" ),
  list( div = "fld_gate_define",   col = "gate.define",        ow = "ow_gate_define" )
)

# `restore`: the page as the last session left it (see app_shell.R).
control.file.page.ui <- function( id, restore = NULL ) {
  ns <- NS( id )
  legacy <- "input.mode == 'legacy'"

  div( class = "as-outer",

       div( class = "as-sidebar",
            div( class = "as-section-label", "Control directory" ),
            shinyFiles::shinyDirButton( ns( "control_dir" ), label = "Browse",
                                        title = "Select control directory", class = "btn-dir" ),
            div( class = "dir-display", textOutput( ns( "selected_dir" ) ) ),
            actionButton( ns( "load_controls" ), "Load controls", class = "btn-as-primary" ),
            shinyFiles::shinyFilesButton( ns( "open_control_file" ), label = "Open a saved control file",
                                          title = "Select a control file (.csv)", multiple = FALSE,
                                          class = "btn-dir btn-dir-gap" ),
            hr( class = "as-hr" ),
            div( class = "as-section-label", "Mode" ),
            selectInput( ns( "mode" ), label = NULL,
                         choices = c( "Automated" = "automated", "Legacy (gating)" = "legacy" ),
                         selected = .app.or( restore$mode, "automated" ) ),
            div( class = "as-hint", paste( "Automated: spectra from get.spectra.automated(). Legacy: gating with",
                                           "define.flow.control(), with the large.gate, gate.name, is.viability",
                                           "and gate.define columns." ) ),
            div( class = "as-section-label", "Export" ),
            textInput( ns( "output_filename" ), label = "Output filename",
                       value = .app.or( restore$output.filename, "fcs_control_file.csv" ) ),
            selectInput( ns( "save_location" ), "Save to",
                         choices = c( "Working directory" = "wd", "Control directory" = "fcs" ),
                         selected = .app.or( restore$save.location, "wd" ) ),
            actionButton( ns( "save_controls" ), "Save control file", class = "btn-as-save" ),
            hr( class = "as-hr" ),
            div( class = "as-section-label", "Instructions" ),
            tags$ul( class = "as-instructions",
                     tags$li( "Select the cytometer (top right) and browse to the control folder; FCS files in its subfolders are included." ),
                     tags$li( "Click 'Load controls' to auto-fill the table." ),
                     tags$li( paste( "A fluorophore with more than one control (cells and beads, say) takes one row;",
                                     "the filename drop-down switches between its controls. Only the control shown is saved." ) ),
                     tags$li( "Select one or more rows to open the editor." ),
                     tags$li( paste( "When multiple rows are selected, fields that differ are greyed and inactive.",
                                     "Tick the corresponding overwrite checkbox to activate them." ) ),
                     tags$li( "Free-text cells (fluorophore, marker, gate.name) can also be double-clicked to edit inline." ),
                     tags$li( HTML( paste( "The <b>channel</b> (peak detector) column is optional in automated mode;",
                                           "the pipeline derives it from the data. It is required in legacy mode." ) ) ),
                     tags$li( "Save: the table is checked before it is written." ) )
       ),

       div( class = "as-main",

            div( class = "as-card",
                 div( class = "as-card-header", span( class = "dot" ), "Control table" ),

                 div( class = "tbl-toolbar",
                      actionButton( ns( "row_up" ), "Move up", class = "btn-tool" ),
                      actionButton( ns( "row_down" ), "Move down", class = "btn-tool" ),
                      actionButton( ns( "add_row" ), "Add row", class = "btn-tool" ),
                      actionButton( ns( "delete_row" ), "Delete selected", class = "btn-tool-danger" ),
                      actionButton( ns( "fill_control_type" ), "Fill control.type", class = "btn-tool" ),
                      actionButton( ns( "fill_universal_negative" ), "Fill universal.neg.", class = "btn-tool" ),
                      conditionalPanel( legacy, ns = ns,
                                        actionButton( ns( "fill_gate_names" ), "Auto gate names", class = "btn-tool" ) ),
                      actionButton( ns( "clear_table" ), "Clear all", class = "btn-tool-danger" )
                 ),

                 div( class = "as-dt-wrapper as-resizable", DT::DTOutput( ns( "controls_table" ) ) ),

                 conditionalPanel(
                   "output.row_selected", ns = ns,
                   div( class = "row-editor",
                        div( class = "editor-grid",
                             div( class = "editor-field", id = ns( "fld_control_type" ),
                                  tags$label( "control.type" ),
                                  selectInput( ns( "edit_control_type" ), label = NULL,
                                               choices = c( "", "cells", "beads" ), width = "100%" ) ),
                             div( class = "editor-field", id = ns( "fld_channel" ),
                                  tags$label( HTML( 'channel <span class="as-optional">(optional in automated mode)</span>' ) ),
                                  selectInput( ns( "edit_channel" ), label = NULL,
                                               choices = c( "(unknown / leave blank)" = "" ), width = "100%" ) ),
                             div( class = "editor-field", id = ns( "fld_universal_neg" ),
                                  tags$label( "universal.negative" ),
                                  selectInput( ns( "edit_universal_neg" ), label = NULL, choices = c( "" ), width = "100%" ) ),
                             conditionalPanel(
                               legacy, ns = ns,
                               div( class = "editor-field", id = ns( "fld_gate_name" ),
                                    tags$label( "gate.name" ),
                                    selectizeInput( ns( "edit_gate_name" ), label = NULL, choices = c( "" ), width = "100%",
                                                    options = list( create = TRUE, placeholder = "Select or type" ) ) ) ),
                             div( class = "editor-field", id = ns( "fld_is_unstained" ),
                                  tags$label( "Is unstained control" ),
                                  checkboxInput( ns( "edit_is_unstained" ), label = NULL, value = FALSE ) ),
                             conditionalPanel(
                               legacy, ns = ns,
                               div( class = "editor-field", id = ns( "fld_large_gate" ),
                                    tags$label( "large.gate" ),
                                    checkboxInput( ns( "edit_large_gate" ), label = NULL, value = FALSE ) ),
                               div( class = "editor-field", id = ns( "fld_is_viability" ),
                                    tags$label( "is.viability" ),
                                    checkboxInput( ns( "edit_is_viability" ), label = NULL, value = FALSE ) ),
                               div( class = "editor-field", id = ns( "fld_gate_define" ),
                                    tags$label( "gate.define" ),
                                    checkboxInput( ns( "edit_gate_define" ), label = NULL, value = TRUE ) ) )
                        ),

                        conditionalPanel(
                          "output.multi_row_selected", ns = ns,
                          div( class = "overwrite-row",
                               span( class = "overwrite-label-hdr", "Overwrite mixed:" ),
                               div( class = "overwrite-item",
                                    checkboxInput( ns( "ow_control_type" ), NULL, value = FALSE ), "control.type" ),
                               div( class = "overwrite-item",
                                    checkboxInput( ns( "ow_channel" ), NULL, value = FALSE ), "channel" ),
                               div( class = "overwrite-item",
                                    checkboxInput( ns( "ow_universal_neg" ), NULL, value = FALSE ), "universal.neg" ),
                               conditionalPanel(
                                 legacy, ns = ns,
                                 div( class = "overwrite-item",
                                      checkboxInput( ns( "ow_gate_name" ), NULL, value = FALSE ), "gate.name" ) ),
                               div( class = "overwrite-item",
                                    checkboxInput( ns( "ow_is_unstained" ), NULL, value = FALSE ), "unstained" ),
                               conditionalPanel(
                                 legacy, ns = ns,
                                 div( class = "overwrite-item",
                                      checkboxInput( ns( "ow_large_gate" ), NULL, value = FALSE ), "large.gate" ),
                                 div( class = "overwrite-item",
                                      checkboxInput( ns( "ow_is_viability" ), NULL, value = FALSE ), "viability" ),
                                 div( class = "overwrite-item",
                                      checkboxInput( ns( "ow_gate_define" ), NULL, value = FALSE ), "gate.define" ) )
                          )
                        ),

                        div( class = "editor-apply-row",
                             actionButton( ns( "apply_edit" ), "Apply to selected row(s)",
                                           class = "btn-as-primary btn-inline" ),
                             p( class = "row-editor-hint",
                                "Greyed fields differ across selected rows and won't be applied unless the overwrite checkbox is ticked." ) )
                   )
                 )
            ),

            div( class = "as-card",
                 div( class = "as-card-header", span( class = "dot dot-green" ), "Validation results" ),
                 div( id = ns( "check_panel" ), class = "as-check-output",
                      textOutput( ns( "check_output" ), container = pre ) )
            ),
            notes.panel.ui( ns ),
            unstained.card.ui( ns )
       )
  )
}

# `asp`: the app's parameter list (reactive); `unstained`: the shared list
# of additional unstained samples. Returns a reactive list: control.dir and
# control.file (the path last saved, or NULL).
# `restore`: the page as the last session left it; `app.state`: the app's
# reactiveValues the page keeps its own part of the session in.
control.file.page.server <- function( id, asp, unstained, restore = NULL, app.state = NULL ) {
  moduleServer( id, function( input, output, session ) {

    roots <- .app.roots()
    notes <- .app.notes.server( input, output, session )
    .app.unstained.server( input, output, session, unstained, roots, taken = reactive( character( 0 ) ), notes )
    shinyFiles::shinyDirChoose( input, "control_dir", roots = roots, session = session,
                                allowDirCreate = FALSE )
    shinyFiles::shinyFileChoose( input, "open_control_file", roots = roots, session = session, filetypes = "csv" )

    fcs_dir <- reactiveVal( NULL )
    saved_file <- reactiveVal( NULL )
    observeEvent( input$control_dir, {
      p <- shinyFiles::parseDirPath( roots, input$control_dir )
      if ( length( p ) > 0 ) fcs_dir( as.character( p ) )
    } )

    output$selected_dir <- renderText( {
      d <- fcs_dir()
      if ( is.null( d ) ) "No directory selected" else d
    } )

    rv <- reactiveValues( tbl = NULL, detectors = character( 0 ), alts = list() )

    # ---- The last session ----
    if ( !is.null( restore$control.dir ) && dir.exists( restore$control.dir ) ) fcs_dir( restore$control.dir )
    if ( !is.null( restore$control.file ) && file.exists( restore$control.file ) ) saved_file( restore$control.file )
    if ( is.data.frame( restore$table ) ) {
      detectors <- .app.or( restore$detectors, character( 0 ) )
      rv$tbl <- restore$table
      rv$alts <- .app.or( restore$alts, list() )
      rv$detectors <- detectors
      updateSelectInput( session, "edit_channel", choices = c( "(unknown / leave blank)" = "", detectors ) )
    }
    if ( !is.null( app.state ) )
      observe( app.state$control <- list( control.dir = fcs_dir(), control.file = saved_file(), table = rv$tbl,
                                          alts = rv$alts, detectors = rv$detectors, mode = input$mode,
                                          output.filename = input$output_filename,
                                          save.location = input$save_location ) )

    # ---- Load controls ----
    observeEvent( input$load_controls, {
      req( fcs_dir(), asp() )
      result <- withProgress( message = "Matching fluorophores and markers", value = 0.5,
                              tryCatch( .app.control.table( fcs_dir(), asp() ),
                                        error = function( e ) {
                                          showNotification( conditionMessage( e ), type = "error" )
                                          NULL
                                        } ) )
      if ( is.null( result ) ) return()
      collapsed <- .app.collapse.duplicates( result$df )
      rv$tbl <- collapsed$df
      rv$alts <- collapsed$alts
      rv$detectors <- result$detectors
      updateSelectInput( session, "edit_channel", choices = c( "(unknown / leave blank)" = "", result$detectors ) )
      notes( paste( "Loading", basename( fcs_dir() ) ), c( result$notes, .app.duplicate.note( collapsed$alts ) ) )
      showNotification( paste0( nrow( result$df ), " control files loaded." ), type = "message" )
    } )

    # ---- Open a saved control file ----
    # The control folder is the one chosen when it holds the file's controls,
    # otherwise the folder (the file's own, or one of its subfolders) that does.
    observeEvent( input$open_control_file, {
      p <- shinyFiles::parseFilePaths( roots, input$open_control_file )
      if ( !nrow( p ) ) return()
      f <- as.character( p$datapath[ 1 ] )
      df <- tryCatch( .app.read.control.file( f ), error = function( e ) {
        showNotification( conditionMessage( e ), type = "error" )
        NULL
      } )
      if ( is.null( df ) ) return()
      found <- .app.find.control.dir( f, fcs_dir() )
      if ( !identical( found$dir, fcs_dir() ) )
        notes( paste( "Opening", basename( f ) ), paste0( "Control folder set to ", found$dir, "." ) )
      notes( paste( "Opening", basename( f ) ), .app.control.dir.note( found ) )
      fcs_dir( found$dir )
      collapsed <- .app.collapse.duplicates( df )
      notes( paste( "Opening", basename( f ) ), .app.duplicate.note( collapsed$alts ) )
      df <- collapsed$df
      rv$tbl <- df
      rv$alts <- collapsed$alts
      first <- file.path( fcs_dir(), df$filename[ 1 ] )
      rv$detectors <- if ( file.exists( first ) ) tryCatch( .app.detectors( fcs_dir(), df$filename[ 1 ], asp() ),
                                                             error = function( e ) character( 0 ) ) else character( 0 )
      updateSelectInput( session, "edit_channel", choices = c( "(unknown / leave blank)" = "", rv$detectors ) )
      saved_file( normalizePath( f ) )
      updateTextInput( session, "output_filename", value = basename( f ) )
      showNotification( paste0( "Opened ", basename( f ), " (", nrow( df ), " controls)." ), type = "message" )
    } )

    # ---- Render DT ----
    output$controls_table <- DT::renderDT( {
      req( rv$tbl )
      df <- rv$tbl
      bool_cols <- intersect( c( "large.gate", "is.viability", "gate.define", "is_unstained" ), colnames( df ) )

      display <- df
      for ( cn in bool_cols ) display[[ cn ]] <- ifelse( is.na( display[[ cn ]] ), FALSE, display[[ cn ]] )
      display$filename <- htmltools::htmlEscape( display$filename )
      alts <- rv$alts
      for ( r in which( df$fluorophore %in% names( alts ) ) )
        display$filename[ r ] <- .app.control.select( session$ns( "swap_control" ), r, df$filename[ r ],
                                                      c( df$filename[ r ], alts[[ df$fluorophore[ r ] ]]$filename ) )

      editor_cols <- c( "channel", "control.type", "universal.negative",
                        "large.gate", "is.viability", "gate.define", "is_unstained" )
      disable_idx <- which( colnames( df ) %in% editor_cols ) - 1L
      bool_idx <- which( colnames( df ) %in% bool_cols ) - 1L

      bool_defs <- lapply( as.list( bool_idx ), function( i )
        list( targets = i, width = "55px", className = "dt-center",
              render = DT::JS( "function(data,type,row,meta){",
                               "  if(type!=='display') return data;",
                               "  return data ? '&#10003;' : '&#10007;';",
                               "}" ) ) )

      col_defs <- c( list( list( targets = 0, width = "190px" ) ),
                     list( list( targets = disable_idx, className = "text-muted" ) ),
                     bool_defs )

      DT::datatable( display,
                     selection = list( mode = "multiple", target = "row" ),
                     editable = list( target = "cell", disable = list( columns = disable_idx ) ),
                     rownames = FALSE, escape = setdiff( colnames( display ), "filename" ),
                     options = list( dom = "ti", paging = FALSE, ordering = FALSE, autoWidth = FALSE,
                                     columnDefs = col_defs ),
                     class = "stripe hover compact" )
    }, server = TRUE )

    # ---- Free-text cell edits ----
    observeEvent( input$controls_table_cell_edit, {
      info <- input$controls_table_cell_edit
      df <- rv$tbl
      col <- info$col + 1L
      if ( col < 1 || col > ncol( df ) ) return()
      cn <- colnames( df )[ col ]
      old <- df$fluorophore[ info$row ]
      has.alts <- old %in% names( rv$alts )
      if ( cn == "filename" && has.alts ) return()
      df[ info$row, col ] <- info$value
      if ( cn == "fluorophore" && has.alts && !info$value %in% names( rv$alts ) ) {
        alts <- rv$alts
        names( alts )[ names( alts ) == old ] <- info$value
        alts[[ info$value ]]$fluorophore <- info$value
        rv$alts <- alts
      }
      rv$tbl <- df
    } )

    # ---- Switch a fluorophore's control ----
    # The chosen control takes the row, keeping the row's fluorophore and
    # marker; the control it replaces is kept aside with its own settings.
    observeEvent( input$swap_control, {
      s <- input$swap_control
      df <- rv$tbl
      r <- as.integer( s$row )
      if ( is.null( df ) || is.na( r ) || r < 1 || r > nrow( df ) ) return()
      f <- df$fluorophore[ r ]
      alts <- rv$alts
      alt <- alts[[ f ]]
      i <- match( s$file, alt$filename )
      if ( is.null( alt ) || is.na( i ) ) return()
      incoming <- alt[ i, colnames( df ), drop = FALSE ]
      incoming$fluorophore <- df$fluorophore[ r ]
      incoming$marker <- df$marker[ r ]
      alts[[ f ]] <- rbind( alt[ -i, , drop = FALSE ], df[ r, colnames( alt ), drop = FALSE ] )
      df[ r, ] <- incoming
      rv$alts <- alts
      rv$tbl <- df
    } )

    # ---- Selection state ----
    output$row_selected <- reactive( length( input$controls_table_rows_selected ) > 0 )
    outputOptions( output, "row_selected", suspendWhenHidden = FALSE )
    output$multi_row_selected <- reactive( length( input$controls_table_rows_selected ) > 1 )
    outputOptions( output, "multi_row_selected", suspendWhenHidden = FALSE )

    # For logicals, NA and FALSE are both "not set".
    .uniform <- function( df, sel, col ) {
      vals <- df[[ col ]][ sel ]
      if ( is.logical( vals ) ) vals <- ifelse( is.na( vals ), FALSE, vals )
      length( unique( vals ) ) <= 1
    }

    .negative_choices <- function( df, r ) {
      ct <- df$control.type[ r ]
      c( "", df$filename[ !is.na( df$is_unstained ) & df$is_unstained &
                            ( df$control.type == ct | is.na( df$control.type ) ) ] )
    }

    # ---- Populate editor when selection changes ----
    observeEvent( input$controls_table_rows_selected, {
      sel <- input$controls_table_rows_selected
      if ( !length( sel ) ) return()
      df <- rv$tbl
      r <- sel[ 1 ]

      for ( spec in .CONTROL.FIELDS ) updateCheckboxInput( session, spec$ow, value = FALSE )

      updateSelectInput( session, "edit_control_type",
                         selected = if ( is.na( df$control.type[ r ] ) ) "" else df$control.type[ r ] )
      updateSelectInput( session, "edit_channel",
                         choices = c( "(unknown / leave blank)" = "", rv$detectors ),
                         selected = if ( is.na( df$channel[ r ] ) || df$channel[ r ] == "" ) "" else df$channel[ r ] )
      updateSelectInput( session, "edit_universal_neg", choices = .negative_choices( df, r ),
                         selected = if ( is.na( df$universal.negative[ r ] ) ) "" else df$universal.negative[ r ] )

      existing_gates <- sort( unique( df$gate.name[ !is.na( df$gate.name ) & df$gate.name != "" ] ) )
      current_gate <- if ( is.na( df$gate.name[ r ] ) || df$gate.name[ r ] == "" ) "" else df$gate.name[ r ]
      updateSelectizeInput( session, "edit_gate_name",
                            choices = unique( c( "", existing_gates, current_gate ) ),
                            selected = current_gate, server = FALSE )

      updateCheckboxInput( session, "edit_is_unstained", value = isTRUE( df$is_unstained[ r ] ) )
      updateCheckboxInput( session, "edit_large_gate", value = isTRUE( df$large.gate[ r ] ) )
      updateCheckboxInput( session, "edit_is_viability", value = isTRUE( df$is.viability[ r ] ) )
      updateCheckboxInput( session, "edit_gate_define", value = isTRUE( df$gate.define[ r ] ) )
    } )

    # ---- Grey mixed fields ----
    observe( {
      sel <- input$controls_table_rows_selected
      df <- rv$tbl
      ow <- vapply( .CONTROL.FIELDS, function( s ) isTRUE( input[[ s$ow ]] ), logical( 1 ) )
      for ( i in seq_along( .CONTROL.FIELDS ) ) {
        spec <- .CONTROL.FIELDS[[ i ]]
        mixed <- length( sel ) > 1 && !is.null( df ) && !.uniform( df, sel, spec$col ) && !ow[ i ]
        if ( mixed ) shinyjs::addClass( spec$div, "field-mixed" ) else shinyjs::removeClass( spec$div, "field-mixed" )
      }
    } )

    # ---- Apply editor ----
    # Field decisions are taken once on the unmodified table, before the row loop.
    observeEvent( input$apply_edit, {
      req( rv$tbl )
      sel <- input$controls_table_rows_selected
      if ( !length( sel ) ) {
        showNotification( "No rows selected.", type = "warning" )
        return()
      }
      df <- rv$tbl
      multi <- length( sel ) > 1
      decide <- function( col, ow_id ) !multi || .uniform( df, sel, col ) || isTRUE( input[[ ow_id ]] )

      do_control_type  <- decide( "control.type", "ow_control_type" )
      do_channel       <- decide( "channel", "ow_channel" )
      do_universal_neg <- decide( "universal.negative", "ow_universal_neg" )
      do_gate_name     <- decide( "gate.name", "ow_gate_name" )
      do_is_unstained  <- decide( "is_unstained", "ow_is_unstained" )
      do_large_gate    <- decide( "large.gate", "ow_large_gate" )
      do_is_viability  <- decide( "is.viability", "ow_is_viability" )
      do_gate_define   <- decide( "gate.define", "ow_gate_define" )

      for ( r in sel ) {
        if ( do_control_type )  df$control.type[ r ] <- input$edit_control_type
        if ( do_channel )       df$channel[ r ] <- input$edit_channel
        if ( do_universal_neg ) df$universal.negative[ r ] <- input$edit_universal_neg
        if ( do_gate_name )     df$gate.name[ r ] <- if ( is.null( input$edit_gate_name ) ) "" else input$edit_gate_name
        if ( do_is_unstained )  df$is_unstained[ r ] <- isTRUE( input$edit_is_unstained )
        if ( do_large_gate )    df$large.gate[ r ] <- isTRUE( input$edit_large_gate )
        if ( do_is_viability )  df$is.viability[ r ] <- isTRUE( input$edit_is_viability )
        if ( do_gate_define )   df$gate.define[ r ] <- isTRUE( input$edit_gate_define )
      }
      rv$tbl <- df

      updateSelectInput( session, "edit_universal_neg", choices = .negative_choices( df, sel[ 1 ] ) )
      existing_gates <- sort( unique( df$gate.name[ !is.na( df$gate.name ) & df$gate.name != "" ] ) )
      updateSelectizeInput( session, "edit_gate_name", choices = unique( c( "", existing_gates ) ), server = FALSE )
      showNotification( paste0( "Applied to ", length( sel ), " row(s)." ), type = "message" )
    } )

    # ---- Move rows ----
    .swap <- function( step ) {
      req( rv$tbl )
      sel <- input$controls_table_rows_selected
      if ( !length( sel ) ) {
        showNotification( "Select a row first.", type = "warning" )
        return()
      }
      r <- sel[ 1 ]
      to <- r + step
      if ( to < 1 || to > nrow( rv$tbl ) ) return()
      df <- rv$tbl
      tmp <- df[ to, ]
      df[ to, ] <- df[ r, ]
      df[ r, ] <- tmp
      rv$tbl <- df
    }
    observeEvent( input$row_up, .swap( -1L ) )
    observeEvent( input$row_down, .swap( 1L ) )

    # ---- Add and delete rows ----
    observeEvent( input$add_row, {
      req( rv$tbl )
      rv$tbl <- rbind( rv$tbl, .app.empty.row( rv$tbl ) )
    } )

    observeEvent( input$delete_row, {
      req( rv$tbl )
      sel <- input$controls_table_rows_selected
      if ( !length( sel ) ) {
        showNotification( "Select one or more rows first.", type = "warning" )
        return()
      }
      showModal( modalDialog( title = "Delete rows", paste0( "Delete ", length( sel ), " selected row(s)?" ),
                              footer = tagList( modalButton( "Cancel" ),
                                                actionButton( session$ns( "confirm_delete" ), "Delete",
                                                              class = "btn-danger" ) ) ) )
    } )
    observeEvent( input$confirm_delete, {
      req( rv$tbl )
      rv$tbl <- rv$tbl[ -input$controls_table_rows_selected, , drop = FALSE ]
      rv$alts <- rv$alts[ names( rv$alts ) %in% rv$tbl$fluorophore ]
      removeModal()
    } )

    # ---- Fill control.type ----
    observeEvent( input$fill_control_type, {
      req( rv$tbl )
      showModal( modalDialog( title = "Fill empty control.type",
                              radioButtons( session$ns( "fill_ct_choice" ), "Fill empty cells with:",
                                            choices = c( "cells", "beads" ) ),
                              footer = tagList( modalButton( "Cancel" ),
                                                actionButton( session$ns( "confirm_fill_ct" ), "Fill",
                                                              class = "btn-primary" ) ) ) )
    } )
    observeEvent( input$confirm_fill_ct, {
      req( rv$tbl )
      df <- rv$tbl
      idx <- which( is.na( df$control.type ) | df$control.type == "" )
      if ( length( idx ) ) {
        df$control.type[ idx ] <- input$fill_ct_choice
        rv$tbl <- df
        showNotification( paste( "Filled", length( idx ), "rows." ), type = "message" )
      } else {
        showNotification( "No empty control.type cells.", type = "warning" )
      }
      removeModal()
    } )

    # ---- Fill universal.negative ----
    observeEvent( input$fill_universal_negative, {
      req( rv$tbl )
      df <- rv$tbl
      idx <- which( !is.na( df$is_unstained ) & df$is_unstained )
      if ( !length( idx ) ) {
        showNotification( "No rows marked as unstained. Select rows and tick 'Is unstained control' in the editor.",
                          type = "warning" )
        return()
      }
      cell_negs <- df$filename[ idx[ df$control.type[ idx ] == "cells" ] ]
      bead_negs <- df$filename[ idx[ df$control.type[ idx ] == "beads" ] ]
      showModal( modalDialog(
        title = "Fill universal.negative",
        if ( length( cell_negs ) )
          radioButtons( session$ns( "fill_un_cells" ), "Negative for CELLS:", choices = c( "(leave blank)" = "", cell_negs ) ),
        if ( length( bead_negs ) )
          radioButtons( session$ns( "fill_un_beads" ), "Negative for BEADS:", choices = c( "(leave blank)" = "", bead_negs ) ),
        footer = tagList( modalButton( "Cancel" ),
                          actionButton( session$ns( "confirm_fill_un" ), "Fill", class = "btn-primary" ) ) ) )
    } )
    observeEvent( input$confirm_fill_un, {
      req( rv$tbl )
      df <- rv$tbl
      stained <- which( is.na( df$is_unstained ) | !df$is_unstained )
      cells_c <- if ( !is.null( input$fill_un_cells ) ) input$fill_un_cells else ""
      beads_c <- if ( !is.null( input$fill_un_beads ) ) input$fill_un_beads else ""
      if ( cells_c != "" ) df$universal.negative[ stained[ df$control.type[ stained ] == "cells" ] ] <- cells_c
      if ( beads_c != "" ) df$universal.negative[ stained[ df$control.type[ stained ] == "beads" ] ] <- beads_c
      rv$tbl <- df
      removeModal()
      showNotification( "universal.negative filled.", type = "message" )
    } )

    # ---- Auto-fill gate names (legacy mode) ----
    # As in define.flow.control(): $sample starts as $fluorophore, and
    # assign.gates() skips rows whose gate.name is set, so all gate names are
    # cleared first for a full reassignment. Only gate.name and gate.define
    # are written back to the original rows. Extra rows assign.gates() adds
    # (replicated negatives) get structural columns only, a unique
    # "Negative N" fluorophore (so clean.controls() treats them as negatives)
    # and the unstained flag.
    observeEvent( input$fill_gate_names, {
      req( rv$tbl )
      df <- rv$tbl
      n_orig <- nrow( df )

      df_ag <- df[ , setdiff( colnames( df ), "is_unstained" ), drop = FALSE ]
      df_ag$universal.negative[ !is.na( df_ag$universal.negative ) & df_ag$universal.negative == "" ] <- NA
      df_ag$gate.name <- NA
      df_ag$sample <- df_ag$fluorophore

      result <- tryCatch(
        suppressWarnings( assign.gates( df_ag, gating.system = "density", gate = TRUE, verbose = FALSE ) ),
        error = function( e ) {
          showNotification( paste( "assign.gates:", conditionMessage( e ) ), type = "error" )
          NULL
        } )
      if ( is.null( result ) ) return()

      n_use <- min( n_orig, nrow( result ) )
      if ( "gate.name" %in% colnames( result ) ) {
        vals <- result$gate.name[ seq_len( n_use ) ]
        vals[ is.na( vals ) ] <- ""
        df$gate.name[ seq_len( n_use ) ] <- vals
      }
      if ( "gate.define" %in% colnames( result ) )
        df$gate.define[ seq_len( n_use ) ] <- result$gate.define[ seq_len( n_use ) ]

      if ( nrow( result ) > n_orig ) {
        extra <- result[ ( n_orig + 1 ):nrow( result ), , drop = FALSE ]
        df_keys <- paste( df$filename, df$gate.name, sep = "\t" )
        extra_keys <- paste( extra$filename, ifelse( is.na( extra$gate.name ), "", extra$gate.name ), sep = "\t" )
        truly_new <- !extra_keys %in% df_keys
        if ( any( truly_new ) ) {
          en <- extra[ truly_new, , drop = FALSE ]
          new_rows <- .app.empty.row( df )[ rep( 1L, nrow( en ) ), ]
          safe_cols <- c( "filename", "control.type", "channel", "large.gate", "is.viability", "gate.name", "gate.define" )
          for ( cn in intersect( safe_cols, colnames( en ) ) ) new_rows[[ cn ]] <- en[[ cn ]]
          new_rows$gate.name[ is.na( new_rows$gate.name ) ] <- ""
          existing_neg_n <- sum( grepl( "^Negative \\d+$", df$fluorophore ) )
          new_rows$fluorophore <- paste0( "Negative ", seq_len( nrow( new_rows ) ) + existing_neg_n )
          new_rows$is_unstained <- TRUE
          df <- rbind( df, new_rows )
        }
      }

      rv$tbl <- df
      n_named <- sum( !is.na( df$gate.name ) & df$gate.name != "" )
      showNotification( paste0( "Gate names assigned to ", n_named, " rows." ), type = "message" )
    } )

    # ---- Clear table ----
    observeEvent( input$clear_table, {
      showModal( modalDialog( title = "Clear table", "Remove all rows?",
                              footer = tagList( modalButton( "Cancel" ),
                                                actionButton( session$ns( "confirm_clear" ), "Clear",
                                                              class = "btn-danger" ) ) ) )
    } )
    observeEvent( input$confirm_clear, {
      rv$tbl <- NULL
      rv$alts <- list()
      removeModal()
      showNotification( "Table cleared.", type = "warning" )
    } )

    # ---- Validation display ----
    check_text <- reactiveVal( "No checks performed yet." )
    output$check_output <- renderText( check_text() )
    outputOptions( output, "check_output", suspendWhenHidden = FALSE )

    # ---- Save ----
    observeEvent( input$save_controls, {
      req( rv$tbl, fcs_dir() )
      df <- .app.control.export( rv$tbl )
      tmpfile <- tempfile( fileext = ".csv" )
      on.exit( unlink( tmpfile ), add = TRUE )
      utils::write.csv( df, tmpfile, row.names = FALSE, na = "" )

      raw <- tryCatch(
        suppressMessages( suppressWarnings(
          check.control.file( control.dir = fcs_dir(), control.def.file = tmpfile, asp = asp(),
                              strict = FALSE, legacy = identical( input$mode, "legacy" ), verbose = FALSE ) ) ),
        error = function( e ) data.frame( severity = "fatal", rule = "execution_error",
                                          message = conditionMessage( e ), stringsAsFactors = FALSE ) )
      res <- .app.check.result( raw )
      errors <- res[ res$severity %in% c( "error", "fatal" ), , drop = FALSE ]
      warnings <- res[ res$severity %in% "warning", , drop = FALSE ]

      txt <- if ( !nrow( res ) ) "No validation issues found." else {
        parts <- character( 0 )
        if ( nrow( errors ) )
          parts <- c( parts, paste0( "ERRORS:\n", paste( paste0( "  - ", unique( errors$message ) ), collapse = "\n" ) ) )
        if ( nrow( warnings ) )
          parts <- c( parts, paste0( "WARNINGS:\n", paste( paste0( "  - ", unique( warnings$message ) ), collapse = "\n" ) ) )
        paste( parts, collapse = "\n\n" )
      }
      check_text( txt )
      .app.check.class( "check_panel",
                        if ( nrow( errors ) ) "has-errors" else if ( nrow( warnings ) ) "has-warnings" else "all-ok" )

      if ( nrow( errors ) ) {
        showNotification( "Validation errors: file not saved.", type = "error" )
        return()
      }

      save.dir <- if ( input$save_location == "fcs" ) fcs_dir() else .app.dir()
      outname <- trimws( input$output_filename )
      if ( outname == "" ) outname <- "fcs_control_file.csv"
      if ( !grepl( "\\.csv$", outname, ignore.case = TRUE ) ) outname <- paste0( outname, ".csv" )
      base <- tools::file_path_sans_ext( file.path( save.dir, outname ) )
      final_out <- file.path( save.dir, outname )
      counter <- 1L
      while ( file.exists( final_out ) ) {
        final_out <- paste0( base, "_", counter, ".csv" )
        counter <- counter + 1L
      }
      utils::write.csv( df, final_out, row.names = FALSE, na = "" )
      saved_file( normalizePath( final_out ) )
      extra <- .app.write.unstained( unstained(), save.dir )
      showNotification( paste0( "Saved: ", final_out, if ( !is.null( extra ) ) paste0( " and ", extra ) ),
                        type = "message", duration = 8 )
      if ( nrow( warnings ) ) notes( "Saving the control file", unique( warnings$message ) )
    } )

    reactive( list( control.dir = fcs_dir(), control.file = saved_file() ) )
  } )
}
