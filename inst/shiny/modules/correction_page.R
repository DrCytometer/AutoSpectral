# correction_page.R
#
# Spectral correction page, laid out as Honeychrome's Spectral Correction
# page. It sets up the correction stage of the run of the Run page: whether
# the run corrects the spectra, the fully stained samples (default: every
# cell sample that is not an unstained sample), corrected together or one
# group per sample folder, each group's unstained sample (Auto: matched by
# scatter), the events, seed, fluorophores kept fixed and the advanced
# settings; whether the run unmixes with the corrected spectra, and which
# sample folders. Once the run has corrected: per group, the table of changed
# fluorophores with an Active tick each, the spectral change heatmap and base
# against corrected traces, and a sample unmixed with the base and with the
# corrected spectra, side by side.
#
# Start on the Run page asks this page for the setup (a group on Auto is
# matched by scatter then) and gives it to run.autospectral() as the sample
# table's correction.group, correction.args and correction.apply, so the run
# folder's run_autospectral.R repeats it. The Active ticks are saved in the
# run folder (corrections_active.csv); Start then unmixes the files whose
# corrections changed.

.SC.AUTO <- "__auto__"
.SC.COMPARE.EVENTS <- 30000L

# The settings offered under Advanced Settings, as Honeychrome offers them:
# input id, setting, label, default, minimum, maximum, step (numbers), or the
# choices (smooth.mode).
.APP.CORRECTION.SETTINGS <- list(
  list( id = "sc_kappa", key = "spread.kappa", label = "Spread kappa (SDs)", default = 3, min = 2, max = 4, step = 0.5 ),
  list( id = "sc_quantile", key = "unstained.threshold", label = "Unstained quantile", default = 0.95, min = 0.95,
        max = 0.99, step = 0.01 ),
  list( id = "sc_margin", key = "unstained.margin", label = "Unstained margin", default = 1.3, min = 1.3, max = 2,
        step = 0.1 ),
  list( id = "sc_floor", key = "plausibility.floor",
        label = "Plausible change: start value per detector, or at least (peak = 1)", default = 0.003, min = 0.003,
        max = 0.01, step = 0.001 ) )

# ---- Samples and groups ----

# The sample table with each file's folder as the run names it (the sample
# folder's name, then any subfolder) and whether it is one of the unstained
# samples the AF profiles come from.
.app.correction.samples <- function( tab, folders, unstained.files ) {
  if ( is.null( tab ) || !nrow( tab ) ) return( NULL )
  files <- tryCatch( .run.sample.files( folders ), error = function( e ) NULL )
  hit <- if ( is.null( files ) ) rep( NA_integer_, nrow( tab ) ) else match( basename( tab$file ), basename( files$path ) )
  folder <- ifelse( is.na( hit ), basename( dirname( tab$file ) ), files$folder[ hit ] )
  data.frame( file = tab$file, folder = folder, particle = tab$particle, af.profile = tab$af.profile,
              unstained = tolower( basename( tab$file ) ) %in% tolower( basename( unstained.files ) ),
              stringsAsFactors = FALSE )
}

# The samples offered for correction: cell samples that are not unstained,
# and unstained or bead samples when their tick is on.
.app.correction.offered <- function( rows, include.unstained, include.beads ) {
  if ( is.null( rows ) ) return( integer( 0 ) )
  ok <- ( rows$particle == "cells" & !rows$unstained ) |
    ( include.unstained & rows$unstained ) | ( include.beads & rows$particle == "beads" )
  which( ok )
}

# {group: files}: one group of every chosen sample, or one per folder.
.app.correction.groups <- function( rows, chosen, per.folder ) {
  if ( is.null( rows ) || !length( chosen ) ) return( list() )
  r <- rows[ rows$file %in% chosen, , drop = FALSE ]
  if ( !nrow( r ) ) return( list() )
  if ( !isTRUE( per.folder ) ) return( stats::setNames( list( r$file ), .SC.ALL.GROUP ) )
  split( r$file, factor( r$folder, levels = unique( r$folder ) ) )
}

# The unstained cell samples a group can take: the unstained samples behind
# the AF profiles, and the additional unstained samples.
.app.correction.unstained.choices <- function( sources, unstained ) {
  paths <- unique( c( sources$path[ !is.na( sources$path ) ], unstained$file ) )
  paths <- paths[ file.exists( paths ) ]
  stats::setNames( paths, basename( paths ) )
}

# Each group's unstained sample by scatter, as Honeychrome's Match
# Unstained: every sample of the group is matched to its single best
# reference (suggest.af.profiles()), and the reference matched by the most
# events wins. Returns list( unstained = named by group (NA unmatched),
# notes ).
.app.match.unstained <- function( groups, references, asp, progress = NULL ) {
  out <- stats::setNames( rep( NA_character_, length( groups ) ), names( groups ) )
  targets <- unique( unlist( groups, use.names = FALSE ) )
  if ( !length( references ) || !length( targets ) ) return( list( unstained = out, notes = "Nothing to match." ) )
  refs <- stats::setNames( unname( references ), unname( references ) )
  found <- suggest.af.profiles( targets, refs, asp, max.references = 1L, progress = progress )
  s <- found$suggestions
  notes <- character( 0 )
  for ( g in names( groups ) ) {
    hit <- s[ s$file %in% groups[[ g ]], , drop = FALSE ]
    if ( !nrow( hit ) ) {
      notes <- c( notes, paste0( g, ": no scatter match (choose its unstained sample)." ) )
      next
    }
    votes <- tapply( hit$n.events, hit$af.profile, sum )
    out[ g ] <- names( votes )[ which.max( votes ) ]
  }
  if ( length( found$skipped ) )
    notes <- c( notes, paste0( "Not scored: ", basename( names( found$skipped ) ), " (", found$skipped, ")." ) )
  list( unstained = out, notes = notes )
}

# ---- Results ----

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

# The rows of a group's result table, with the Active tick each corrected row
# has in the run folder.
.app.correction.result.rows <- function( g, ticks ) {
  x <- g$table
  if ( is.null( x ) || !nrow( x ) ) return( NULL )
  active <- ticks$active[ match( x$fluorophore, ticks$fluorophore ) ]
  data.frame( Active = ifelse( x$accepted, ifelse( is.na( active ) | active, "yes", "no" ), "" ),
              Fluorophore = x$fluorophore, `Change (deg)` = sprintf( "%.2f", x$angle ),
              `Phase one (deg)` = sprintf( "%.2f", x$phase.one.angle ),
              `Phase two` = ifelse( x$accepted, "accepted", paste0( "rejected: ", x$result ) ),
              Events = format( x$n.events, big.mark = "," ), check.names = FALSE, stringsAsFactors = FALSE )
}

# Corrected minus base spectrum of each corrected fluorophore of a group
# (zero for a row not Active).
.app.correction.heatmap <- function( model, group ) {
  g <- model$corrections$groups[[ group ]]
  fl <- g$fluorophores$fluorophore
  if ( !length( fl ) ) return( NULL )
  change <- g$spectra[ fl, , drop = FALSE ] - model$spectra[ fl, , drop = FALSE ]
  change[ !g$fluorophores$active, ] <- 0
  det <- colnames( change )
  df <- data.frame( fluorophore = factor( rep( fl, times = length( det ) ), levels = rev( fl ) ),
                    detector = factor( rep( det, each = length( fl ) ), levels = det ),
                    value = as.vector( change ) )
  lim <- max( abs( df$value ), 1e-12 )
  ggplot2::ggplot( df, ggplot2::aes( detector, fluorophore, fill = value ) ) +
    ggplot2::geom_tile() +
    ggplot2::scale_fill_distiller( "Corrected - base\n(normalised)", palette = "RdBu", limits = c( -lim, lim ) ) +
    ggplot2::labs( x = NULL, y = NULL ) +
    ggplot2::theme_minimal( base_size = 11 ) +
    ggplot2::theme( axis.text.x = ggplot2::element_text( angle = 90, hjust = 1, vjust = 0.5, size = 6 ),
                    panel.grid = ggplot2::element_blank() )
}

# A fluorophore's base (green) and corrected (purple) spectra.
.app.correction.traces <- function( model, group, fluorophore, asp ) {
  det <- model$detectors
  base <- model$spectra[ fluorophore, det ]
  corrected <- model$corrections$groups[[ group ]]$spectra[ fluorophore, det ]
  df <- data.frame( n = rep( seq_along( det ), 2 ), value = c( base, corrected ),
                    trace = rep( c( "Control-derived spectrum", "Corrected spectrum" ), each = length( det ) ) )
  labels <- .laser.axis.labels( x = seq_along( det ), labels = det, asp = asp, angle = 90, hjust = 1, vjust = 0.5,
                                verbose = FALSE )
  ggplot2::ggplot( df, ggplot2::aes( n, value, colour = trace ) ) +
    ggplot2::geom_line( linewidth = 1 ) +
    ggplot2::scale_colour_manual( NULL, values = c( "Control-derived spectrum" = "#50c850",
                                                    "Corrected spectrum" = "#a032dc" ) ) +
    ggplot2::scale_x_continuous( breaks = seq_along( det ), labels = det, expand = c( 0.01, 0.01 ) ) +
    ggplot2::labs( title = fluorophore, subtitle = sprintf( "Group %s: %.2f degrees from the base spectrum", group,
                                                            .sc.row.angle( base, corrected ) ),
                   x = NULL, y = "Normalised intensity" ) +
    ggplot2::theme_minimal( base_size = 12 ) +
    ggplot2::theme( axis.text.x = ggplot2::element_text( angle = 90, hjust = 1, vjust = 0.5 ),
                    legend.position = "top", panel.grid.minor = ggplot2::element_blank() ) +
    ggplot2::coord_cartesian( clip = if ( labels$mapped ) "off" else "on" ) +
    labels$components
}

# The fluorophore a corrected row leans into most: its corrected spectrum
# unmixed on the base spectra, the largest abundance besides its own.
.app.most.affected <- function( model, group, fluorophore ) {
  corrected <- model$corrections$groups[[ group ]]$spectra[ fluorophore, , drop = FALSE ]
  lean <- as.vector( .sc.unmix.ols( corrected, model$spectra ) )
  names( lean ) <- rownames( model$spectra )
  lean[ fluorophore ] <- 0
  names( lean )[ which.max( abs( lean ) ) ]
}

# A sample's events unmixed by the run's noise pipeline with the base and
# with a group's corrected spectra.
.app.correction.compare <- function( model, group, file, asp, n, settings, af.profile = NULL, gate = "none" ) {
  total <- as.numeric( readFCSheader( file, keyword = "$TOT" )[[ 1 ]] )
  dat <- readFCS( file, rows = .subsample.idx( total, n, asp$bird.seed ) )
  dat <- .app.gate.events( dat, gate, model$spread$gating, asp, colnames( model$spectra ), asp$expr.data.max )
  raw <- .model.raw( dat, model )
  fast <- .noise.rcpp.available( verbose = FALSE )
  run <- function( m ) {
    sample <- .noise.sample( m, file, asp, af.profile = af.profile, verbose = FALSE )
    .unmix.noise.chunk( raw, m, asp, sample, settings$prior.lambda, settings$af.shape.bend, settings$use.variants,
                        fast, asp$worker.process.n )
  }
  base <- suppressWarnings( run( model ) )
  corrected <- suppressWarnings( run( .corrected.model( model, group ) ) )
  list( base = base, corrected = corrected )
}

# ---- What the run is given ----

# The correction arguments of the page's inputs: `groups` (data frame file,
# group: the samples corrected) and `args` (correction.args).
.app.correction.run.args <- function( input, groups, unstained ) {
  settings <- list()
  for ( x in .APP.CORRECTION.SETTINGS ) {
    v <- input[[ x$id ]]
    if ( is.null( v ) || is.na( v ) ) next
    v <- min( max( v, x$min ), x$max )
    if ( !isTRUE( all.equal( v, x$default ) ) ) settings[[ x$key ]] <- v
  }
  if ( isTRUE( input$sc_shared ) ) settings$shared.direction <- TRUE
  if ( identical( input$sc_mode, "consensus" ) ) settings$smooth.mode <- "consensus"
  ev <- input$sc_events
  seed <- input$sc_seed
  args <- list( max.events = if ( is.null( ev ) || is.na( ev ) ) .SC.MAX.EVENTS else as.integer( min( max( ev, 5000 ), 5e6 ) ),
                seed = if ( is.null( seed ) || is.na( seed ) ) .SC.SEED else as.integer( seed ),
                smooth.updates = !isFALSE( input$sc_smooth ),
                fixed.fluorophores = if ( length( input$sc_fixed ) ) as.character( input$sc_fixed ) else NULL,
                unstained = if ( length( unstained ) ) unstained else NULL,
                settings = if ( length( settings ) ) settings else NULL )
  args <- args[ !vapply( args, is.null, logical( 1 ) ) ]
  table <- if ( length( groups ) ) data.frame( file = unlist( groups, use.names = FALSE ),
                                              group = rep( names( groups ), lengths( groups ) ),
                                              stringsAsFactors = FALSE ) else NULL
  list( groups = table, args = args )
}

# One line on the correction for the Run page.
.app.correction.summary <- function( setup ) {
  if ( is.null( setup ) || !isTRUE( setup$active ) )
    return( "off (set it up on the Spectral correction page)" )
  if ( is.null( setup$groups ) || !nrow( setup$groups ) ) return( "on, but no fully stained sample is ticked" )
  n <- length( unique( setup$groups$group ) )
  use <- if ( !length( setup$apply ) ) "not used for unmixing" else
    paste0( "used for the samples of ", length( setup$apply ), " folder(s)" )
  paste0( n, " group(s), ", nrow( setup$groups ), " sample(s); ", use )
}

# ---- Page ----

correction.page.ui <- function( id ) {
  ns <- NS( id )
  card <- function( title, dot, ... ) div( class = "as-card", div( class = "as-card-header", span( class = dot ), title ), ... )
  advanced <- lapply( .APP.CORRECTION.SETTINGS, function( x )
    numericInput( ns( x$id ), x$label, value = x$default, min = x$min, max = x$max, step = x$step ) )

  div( class = "as-outer",
       div( class = "as-sidebar",
            div( class = "as-section-label", "Spectral correction" ),
            checkboxInput( ns( "enable" ), "Correct the spectra in this run", value = FALSE ),
            div( class = "as-check-output", textOutput( ns( "stage_status" ), container = pre ) ),
            div( class = "as-section-label", "Run folder" ),
            div( class = "dir-display", textOutput( ns( "run_dir_display" ) ) ),
            p( class = "row-editor-hint", "The run of the Run page: open or set it up there." ),

            div( class = "as-section-label", "Fully stained samples" ),
            checkboxInput( ns( "include_unstained" ), "Include unstained samples", value = FALSE ),
            checkboxInput( ns( "include_beads" ), "Include bead samples", value = FALSE ),
            actionButton( ns( "default_samples" ), "Default samples", class = "btn-tool btn-sidebar-tool",
                          title = "Every cell sample that is not an unstained sample; clears the Include ticks." ),
            checkboxInput( ns( "per_folder" ), "Correct each sample folder on its own", value = FALSE ),
            p( class = "row-editor-hint",
               "Each sample folder is then its own group, and each sample is unmixed with its own folder's corrected spectra." ),

            div( class = "as-section-label", "Settings" ),
            numericInput( ns( "sc_events" ), "Events per group", value = .SC.MAX.EVENTS, min = 5000, max = 5e6, step = 50000 ),
            numericInput( ns( "sc_seed" ), "Seed", value = .SC.SEED, min = 0, max = 1e6, step = 1 ),
            selectizeInput( ns( "sc_fixed" ), "Fluorophores kept fixed (never corrected)", choices = character( 0 ),
                            multiple = TRUE, options = list( placeholder = "(none)" ) ),
            tags$details( class = "as-advanced", id = ns( "advanced" ),
                          tags$summary( "Show Advanced Settings" ),
                          advanced,
                          checkboxInput( ns( "sc_shared" ), "Shrink coefficients unrelated dyes share (co-expression)",
                                         value = FALSE ),
                          checkboxInput( ns( "sc_smooth" ), "Smooth updates (rounds averaged; slower)", value = TRUE ),
                          selectInput( ns( "sc_mode" ), "Smooth updates: keep",
                                       choices = c( "Every round's result, averaged" = "damped",
                                                    "Only corrections the rounds agree on" = "consensus" ) ),
                          actionButton( ns( "restore_defaults" ), "Restore Defaults", class = "btn-tool" ) ),

            div( class = "as-section-label", "Unstained samples" ),
            actionButton( ns( "match" ), "Match Unstained", class = "btn-tool btn-sidebar-tool",
                          title = "Match each group to an unstained cell sample by scatter." ),

            div( class = "as-section-label", "Unmixing" ),
            checkboxInput( ns( "use" ), "Use spectral corrections for the run's unmixing", value = TRUE ),
            checkboxGroupInput( ns( "apply" ), "Apply the corrections to the samples of:", choices = character( 0 ) ),
            hr( class = "as-hr" ),
            div( class = "as-section-label", "Instructions" ),
            tags$ul( class = "as-instructions",
                     tags$li( paste( "Tick 'Correct the spectra in this run', then choose the fully stained samples (rows ticked",
                                     "in the table) and whether they are corrected together or one sample folder at a time." ) ),
                     tags$li( paste( "Each group's unstained sample sets the positivity thresholds. Auto matches it by scatter",
                                     "when Start is pressed on the Run page (or Match Unstained here)." ) ),
                     tags$li( paste( "Start on the Run page runs the correction after preparing the run, and by default stops",
                                     "there so the results can be checked here. Start again unmixes with the corrected spectra." ) ),
                     tags$li( paste( "Untick a row's Active to unmix the group's samples with that fluorophore's base spectrum;",
                                     "Start on the Run page then unmixes the group's files again." ) ),
                     tags$li( paste( "Every fully stained sample in the folders ticked under 'Apply the corrections' is unmixed",
                                     "with its group's corrected spectra (its own folder's group when each folder is corrected",
                                     "on its own)." ) ) )
       ),

       div( class = "as-main",
            card( "Setup", "dot", div( class = "as-check-output", uiOutput( ns( "setup_text" ) ) ) ),
            card( "Fully stained samples", "dot dot-green",
                  div( class = "tbl-toolbar",
                       actionButton( ns( "select_shown" ), "Tick all shown", class = "btn-tool" ),
                       actionButton( ns( "select_none" ), "Untick all", class = "btn-tool" ),
                       div( style = "display: inline-block; vertical-align: middle; margin-left: 12px;",
                            selectInput( ns( "tick_folder_choice" ), NULL, choices = character( 0 ), width = "220px" ) ),
                       actionButton( ns( "tick_folder" ), "Tick folder", class = "btn-tool",
                                     title = "Tick every listed sample of the chosen folder, keeping the other ticks." ) ),
                  div( class = "as-dt-wrapper as-resizable", DT::DTOutput( ns( "sample_table" ) ) ),
                  div( class = "as-subhead", "Unstained sample of each group (positivity thresholds)" ),
                  uiOutput( ns( "group_table" ) ) ),
            card( "Results", "dot dot-amber",
                  selectInput( ns( "result_group" ), "Group", choices = character( 0 ), width = "320px" ),
                  uiOutput( ns( "result_summary" ) ),
                  div( class = "as-dt-wrapper as-resizable as-resizable-short", DT::DTOutput( ns( "result_table" ) ) ),
                  checkboxGroupInput( ns( "active" ), "Active (used when unmixing the group's samples)",
                                      choices = character( 0 ), inline = TRUE ),
                  checkboxInput( ns( "show_heatmap" ), "Show spectral change heatmap", value = FALSE ),
                  conditionalPanel( "input.show_heatmap", ns = ns, plotOutput( ns( "heatmap" ), height = "auto" ) ),
                  selectInput( ns( "trace_fluor" ), "Fluorophore", choices = character( 0 ), width = "260px" ),
                  plotOutput( ns( "traces" ), height = "360px" ) ),
            card( "Comparison (a sample, uncorrected and corrected)", "dot dot-violet",
                  div( class = "as-biaxial-controls",
                       selectInput( ns( "cmp_file" ), "Sample", choices = character( 0 ), width = "300px" ),
                       selectInput( ns( "cmp_x" ), "x", choices = character( 0 ), width = "170px" ),
                       selectInput( ns( "cmp_y" ), "y", choices = character( 0 ), width = "170px" ),
                       selectInput( ns( "cmp_gate" ), "Gate", choices = .APP.GATE.CHOICES, width = "130px" ),
                       numericInput( ns( "cmp_events" ), "Events", value = .SC.COMPARE.EVENTS, min = 1000, max = 2e6,
                                     step = 10000, width = "120px" ),
                       actionButton( ns( "cmp_run" ), "Update Plots", class = "btn-tool" ) ),
                  div( class = "as-compare",
                       div( id = ns( "cmp_left" ), class = "as-biaxial", tags$canvas( width = 480, height = 460 ) ),
                       div( id = ns( "cmp_right" ), class = "as-biaxial", tags$canvas( width = 480, height = 460 ) ) ),
                  div( class = "row-editor-hint", textOutput( ns( "cmp_status" ) ) ) ),
            notes.panel.ui( ns )
       )
  )
}

# `samples`: the Samples page's reactive; `unstained`: the shared list of
# additional unstained samples; `run.dir`: the current run folder; `run`:
# the Run page's list (its state is used); `setup`: reactiveVal the page fills
# with the correction as it stands, list( active, groups, args, apply,
# resolve ): resolve() matches the groups left on Auto by scatter and
# returns that list for the run, or a character note when the run cannot be
# given a correction. `cytometer`: the banner's selection. `restore`: the
# page as the last session left it; `app.state`: the app's reactiveValues
# the page keeps its own part in.
correction.page.server <- function( id, cytometer, samples, unstained, run.dir, run, setup, restore = NULL,
                                    app.state = NULL ) {
  moduleServer( id, function( input, output, session ) {

    notes <- .app.notes.server( input, output, session )
    asp <- reactive( {
      req( cytometer() )
      suppressMessages( get.autospectral.param( .CYTOMETER.CHOICES[[ cytometer() ]] ) )
    } )
    state <- run$state
    # `chosen`: files ticked (NULL: the default samples); `unstained`: group
    # to choice (a path or .SC.AUTO); `matched`: group to the file Match
    # Unstained found.
    rv <- reactiveValues( chosen = NULL, unstained = list(), matched = list(), apply = NULL, compare = NULL )
    # The input id of a group's unstained choice.
    .unst.id <- function( group ) paste0( "unst_", gsub( "[^A-Za-z0-9]", "_", group ) )

    output$run_dir_display <- renderText( if ( is.null( run.dir() ) ) "No run yet (Start on the Run page makes one)" else run.dir() )

    # ---- The run's model ----
    model <- reactive( {
      st <- state()
      req( st, !is.na( st$model ), file.exists( st$model ) )
      file.mtime( st$model )
      m <- tryCatch( readRDS( st$model ), error = function( e ) NULL )
      req( inherits( m, "autospectral.model" ) )
      m
    } )
    # The model with the Active ticks of the run folder, as the run will use it.
    model.ticked <- reactive( {
      m <- model()
      req( run.dir() )
      ticks()
      .apply.correction.active( m, file.path( run.dir(), .RUN.ACTIVE.FILE ), verbose = FALSE )
    } )
    run.settings <- reactive( {
      req( run.dir() )
      state()
      f <- file.path( run.dir(), .RUN.SETTINGS.FILE )
      if ( file.exists( f ) ) tryCatch( readRDS( f ), error = function( e ) NULL ) else NULL
    } )

    # ---- Samples ----
    rows <- reactive( {
      s <- samples()
      .app.correction.samples( s$table, s$folders, c( s$sources$path, unstained()$file ) )
    } )
    offered <- reactive( .app.correction.offered( rows(), isTRUE( input$include_unstained ), isTRUE( input$include_beads ) ) )
    chosen <- reactive( {
      r <- rows()
      if ( is.null( r ) ) return( character( 0 ) )
      off <- r$file[ offered() ]
      if ( is.null( rv$chosen ) ) off[ r$particle[ offered() ] == "cells" & !r$unstained[ offered() ] ] else
        intersect( rv$chosen, off )
    } )
    groups <- reactive( .app.correction.groups( rows(), chosen(), input$per_folder ) )
    choices <- reactive( .app.correction.unstained.choices( samples()$sources, unstained() ) )

    output$sample_table <- DT::renderDT( {
      r <- rows()
      req( r )
      off <- offered()
      x <- r[ off, , drop = FALSE ]
      display <- data.frame( file = basename( x$file ), folder = x$folder, particle = x$particle,
                             af.profile = ifelse( is.na( x$af.profile ), "(no AF)", x$af.profile ),
                             unstained = ifelse( x$unstained, "yes", "" ), stringsAsFactors = FALSE )
      DT::datatable( display, rownames = FALSE, escape = TRUE,
                     selection = list( mode = "multiple", target = "row",
                                       selected = which( x$file %in% isolate( chosen() ) ) ),
                     options = list( dom = "fti", paging = FALSE, ordering = FALSE ), class = "stripe hover compact" )
    }, server = TRUE )
    proxy <- DT::dataTableProxy( "sample_table" )
    observeEvent( list( chosen(), offered() ), {
      x <- rows()[ offered(), , drop = FALSE ]
      DT::selectRows( proxy, which( x$file %in% chosen() ) )
    }, ignoreInit = TRUE )
    observeEvent( input$sample_table_rows_selected, {
      x <- rows()[ offered(), , drop = FALSE ]
      sel <- x$file[ input$sample_table_rows_selected ]
      if ( !setequal( sel, chosen() ) ) rv$chosen <- sel
    }, ignoreNULL = FALSE, ignoreInit = TRUE )
    observeEvent( input$select_shown, rv$chosen <- rows()$file[ offered() ][ input$sample_table_rows_all ] )
    observeEvent( input$select_none, rv$chosen <- character( 0 ) )
    observe( {
      r <- rows()
      folders <- if ( is.null( r ) ) character( 0 ) else unique( r$folder[ offered() ] )
      current <- isolate( input$tick_folder_choice )
      updateSelectInput( session, "tick_folder_choice", choices = folders,
                         selected = if ( !is.null( current ) && current %in% folders ) current else folders[ 1 ] )
    } )
    observeEvent( input$tick_folder, {
      r <- rows()
      req( r, input$tick_folder_choice )
      x <- r[ offered(), , drop = FALSE ]
      rv$chosen <- union( chosen(), x$file[ x$folder == input$tick_folder_choice ] )
    } )
    observeEvent( input$default_samples, {
      updateCheckboxInput( session, "include_unstained", value = FALSE )
      updateCheckboxInput( session, "include_beads", value = FALSE )
      rv$chosen <- NULL
    } )

    # ---- Groups and their unstained samples ----
    output$group_table <- renderUI( {
      g <- groups()
      if ( !length( g ) ) return( p( class = "row-editor-hint", "No fully stained sample ticked." ) )
      ch <- choices()
      tags$table( class = "as-group-table",
                  tags$tr( tags$th( "Group" ), tags$th( "Samples" ), tags$th( "Unstained" ) ),
                  lapply( seq_along( g ), function( i ) {
                    nm <- names( g )[ i ]
                    m <- rv$matched[[ nm ]]
                    auto <- if ( is.null( m ) ) "Auto (scatter match)" else paste0( "Auto (scatter): ", basename( m ) )
                    stored <- isolate( rv$unstained[[ nm ]] )
                    sel <- if ( !is.null( stored ) && stored %in% c( .SC.AUTO, ch ) ) stored else .SC.AUTO
                    tags$tr( tags$td( nm ), tags$td( length( g[[ i ]] ) ),
                             tags$td( selectInput( session$ns( .unst.id( nm ) ), NULL, width = "100%",
                                                   choices = c( stats::setNames( .SC.AUTO, auto ), ch ), selected = sel ) ) )
                  } ) )
    } )
    observe( {
      g <- groups()
      for ( nm in names( g ) ) {
        v <- input[[ .unst.id( nm ) ]]
        if ( !is.null( v ) ) isolate( rv$unstained[[ nm ]] <- v )
      }
    } )

    # {group: unstained path}, or NULL when a group on Auto has no match yet.
    resolved <- function() {
      g <- groups()
      out <- character( 0 )
      for ( nm in names( g ) ) {
        v <- rv$unstained[[ nm ]]
        if ( is.null( v ) || identical( v, .SC.AUTO ) ) v <- rv$matched[[ nm ]]
        if ( is.null( v ) ) return( NULL )
        out[ nm ] <- v
      }
      out
    }

    .match <- function() {
      g <- groups()
      if ( !length( g ) ) {
        notes( "Match Unstained", "Tick at least one fully stained sample." )
        return( FALSE )
      }
      refs <- choices()
      if ( !length( refs ) ) {
        notes( "Match Unstained", "No unstained cell sample to match by: choose each group's unstained sample." )
        return( FALSE )
      }
      res <- withProgress( message = "Matching unstained samples by scatter", value = 0, {
        n.steps <- length( refs ) + length( unlist( g ) )
        tryCatch( .app.match.unstained( g, refs, asp(), progress = function( text ) incProgress( 1 / n.steps, detail = text ) ),
                  error = function( e ) e )
      } )
      if ( inherits( res, "error" ) ) {
        notes( "Match Unstained", conditionMessage( res ) )
        return( FALSE )
      }
      for ( nm in names( res$unstained ) ) if ( !is.na( res$unstained[ nm ] ) ) rv$matched[[ nm ]] <- res$unstained[[ nm ]]
      found <- res$unstained[ !is.na( res$unstained ) ]
      msg <- if ( length( found ) ) paste0( "Unstained by scatter: ", paste0( names( found ), ": ", basename( found ), collapse = "; " ), "." )
      notes( "Match Unstained", c( msg, res$notes ) )
      all( !is.na( res$unstained ) )
    }
    observeEvent( input$match, .match() )

    # ---- Settings ----
    # The fluorophores that can be kept fixed: the run's spectra once it has
    # them, else the stained controls of the control file.
    observe( {
      m <- tryCatch( model(), error = function( e ) NULL )
      fl <- if ( !is.null( m ) ) rownames( m$spectra ) else {
        f <- samples()$control.file
        tab <- if ( !is.null( f ) && file.exists( f ) ) tryCatch( .app.read.control.file( f ), error = function( e ) NULL )
        if ( is.null( tab ) ) character( 0 ) else unique( tab$fluorophore[ !tab$is_unstained & nzchar( tab$fluorophore ) ] )
      }
      updateSelectizeInput( session, "sc_fixed", choices = fl, selected = isolate( input$sc_fixed ), server = FALSE )
    } )
    observeEvent( input$restore_defaults, {
      for ( x in .APP.CORRECTION.SETTINGS ) updateNumericInput( session, x$id, value = x$default )
      updateCheckboxInput( session, "sc_shared", value = FALSE )
      updateCheckboxInput( session, "sc_smooth", value = TRUE )
      updateSelectInput( session, "sc_mode", selected = "damped" )
    } )

    # ---- Apply to ----
    folders <- reactive( {
      r <- rows()
      if ( is.null( r ) ) return( character( 0 ) )
      unique( r$folder[ r$particle == "cells" & !r$unstained ] )
    } )
    observe( {
      f <- folders()
      sel <- if ( is.null( rv$apply ) ) f else intersect( rv$apply, f )
      updateCheckboxGroupInput( session, "apply", choices = f, selected = sel )
    } )
    observeEvent( input$apply, {
      rv$apply <- if ( setequal( input$apply, folders() ) ) NULL else input$apply
    }, ignoreNULL = FALSE, ignoreInit = TRUE )

    # ---- What the run is given ----
    .apply.folders <- function() if ( !isTRUE( input$use ) ) character( 0 ) else if ( is.null( rv$apply ) ) folders() else rv$apply
    # Called by Start on the Run page.
    .resolve <- function() {
      if ( !isTRUE( input$enable ) ) return( list( active = FALSE ) )
      if ( !length( groups() ) )
        return( "Spectral correction is on, but no fully stained sample is ticked on the Spectral correction page." )
      if ( is.null( resolved() ) ) .match()
      u <- resolved()
      if ( is.null( u ) )
        return( "Spectral correction: choose the unstained sample of every group on the Spectral correction page." )
      x <- .app.correction.run.args( input, groups(), u )
      list( active = TRUE, groups = x$groups, args = x$args, apply = .apply.folders() )
    }
    observe( {
      x <- .app.correction.run.args( input, groups(), resolved() )
      setup( list( active = isTRUE( input$enable ), groups = x$groups, args = x$args, apply = .apply.folders(),
                   resolve = .resolve ) )
    } )

    output$stage_status <- renderText( {
      if ( !isTRUE( input$enable ) ) return( "Off: the run does not correct the spectra." )
      st <- state()
      row <- if ( is.null( st ) || is.null( st$stages ) ) NULL else st$stages[ st$stages$stage == "correction", , drop = FALSE ]
      if ( isTRUE( st$alive ) ) {
        now <- st$stages$stage[ st$stages$status == "running" ]
        return( paste0( "Running: ", if ( length( now ) ) now[ 1 ] else "starting", "." ) )
      }
      if ( is.null( row ) || !nrow( row ) ) return( "On. Not run yet: press Start on the Run page." )
      switch( row$status[ 1 ],
              done = , reused = "Done. Check the results; Start on the Run page then unmixes with the corrected spectra.",
              skipped = paste0( "Skipped: ", row$messages[ 1 ], "." ),
              failed = paste0( "Failed: ", row$messages[ 1 ] ),
              paste0( "Correction stage: ", row$status[ 1 ], "." ) )
    } )

    # ---- Setup summary ----
    output$setup_text <- renderUI( {
      m <- tryCatch( model(), error = function( e ) NULL )
      r <- rows()
      ch <- chosen()
      if ( is.null( m ) ) return( p( "No prepared run yet: Start on the Run page prepares the run (spectra, AF",
                                     "profiles, spillover spread, noise model), then corrects." ) )
      no.af <- if ( is.null( r ) ) character( 0 ) else
        basename( r$file[ r$file %in% ch & r$particle == "cells" & is.na( r$af.profile ) ] )
      lines <- list(
        tags$b( "AF profiles: " ), sprintf( "%d stored; ", length( m$af.profiles ) ),
        if ( length( no.af ) )
          tags$span( style = "color:#c0392b", paste0(
            "no AF profile assigned to ", paste( no.af, collapse = ", " ), ". Spectral correction needs one for every ",
            "cell sample, and the run stops without it: assign it on the Samples page, or untick the sample here." ) ) else
              "every chosen cell sample has its AF profile.", tags$br(),
        tags$b( "Spillover spread: " ), if ( is.null( m$spread ) ) "none yet." else
          paste0( "measured on the controls", if ( is.null( m$spread$gating ) ) "" else paste0( " (event gating: ", m$spread$gating$type, ")" ),
                  "; it widens the positivity boundaries." ), tags$br(),
        tags$b( "Noise model: " ), if ( is.null( m$noise.model ) ) "none yet." else "fitted; each event's noise in a channel comes from the controls' fitted spread.", tags$br(),
        tags$b( "Run's unmixing: " ), "the noise pipeline (M2pg); corrected spectra feed it.",
        if ( length( input$sc_fixed ) ) tagList( tags$br(), tags$b( "Kept fixed: " ), paste( input$sc_fixed, collapse = ", " ) ) )
      do.call( tagList, lines )
    } )

    # ---- Results ----
    ticks <- reactiveVal( NULL )
    observe( {
      m <- model()
      req( run.dir() )
      ticks( .app.correction.ticks( m, run.dir() ) )
    } )
    observe( {
      m <- model()
      g <- names( m$corrections$groups )
      cur <- isolate( input$result_group )
      updateSelectInput( session, "result_group", choices = g, selected = if ( length( cur ) && cur %in% g ) cur else g[ 1 ] )
    } )
    group.entry <- reactive( {
      m <- model()
      req( input$result_group )
      m$corrections$groups[[ input$result_group ]]
    } )
    output$result_summary <- renderUI( {
      m <- tryCatch( model(), error = function( e ) NULL )
      if ( is.null( m ) || is.null( m$corrections ) || !length( m$corrections$groups ) )
        return( p( class = "row-editor-hint",
                   "No spectral corrections yet: tick 'Correct the spectra in this run' and press Start on the Run page." ) )
      g <- group.entry()
      req( g )
      p( class = "row-editor-hint", sprintf(
        paste( "%d spectra corrected from %s events of %d sample(s), unstained %s (%s events); %s%d iteration(s), %s,",
               "%d coefficients trusted. %s" ),
        nrow( g$fluorophores ), format( sum( g$events ), big.mark = "," ), length( g$samples ), basename( g$unstained ),
        format( g$n.unstained, big.mark = "," ),
        if ( g$smooth.rounds > 1 ) sprintf( "smooth updates over %d rounds, the last round's phase one: ", g$smooth.rounds ) else
          "phase one: ", g$iterations, g$stop.reason, g$n.coefficients,
        if ( nrow( g$fluorophores ) ) paste( "The corrected spectra are unmixed with AF envelopes rebuilt for them and",
                                            if ( is.null( g$spread ) ) "the base spillover spread." else
                                              "the spillover spread measured again on the controls." ) else "" ) )
    } )
    output$result_table <- DT::renderDT( {
      g <- group.entry()
      tk <- ticks()
      x <- .app.correction.result.rows( g, if ( is.null( tk ) ) NULL else tk[ tk$group == input$result_group, , drop = FALSE ] )
      req( x )
      DT::datatable( x, rownames = FALSE, selection = list( mode = "single", target = "row" ),
                     options = list( dom = "t", paging = FALSE, ordering = FALSE ), class = "stripe hover compact" )
    } )
    observe( {
      tk <- ticks()
      req( tk, input$result_group )
      mine <- tk[ tk$group == input$result_group, , drop = FALSE ]
      updateCheckboxGroupInput( session, "active", choices = mine$fluorophore, selected = mine$fluorophore[ mine$active ],
                                inline = TRUE )
      cur <- isolate( input$trace_fluor )
      updateSelectInput( session, "trace_fluor", choices = mine$fluorophore,
                         selected = if ( length( cur ) && cur %in% mine$fluorophore ) cur else mine$fluorophore[ 1 ] )
    } )
    observeEvent( input$active, {
      tk <- ticks()
      if ( is.null( tk ) || !nzchar( input$result_group ) || is.null( run.dir() ) ) return()
      mine <- tk$group == input$result_group
      new <- tk$fluorophore[ mine ] %in% input$active
      if ( identical( new, tk$active[ mine ] ) ) return()
      tk$active[ mine ] <- new
      ok <- tryCatch( {
        utils::write.csv( tk, file.path( run.dir(), .RUN.ACTIVE.FILE ), row.names = FALSE )
        TRUE
      }, error = function( e ) FALSE )
      ticks( tk )
      showNotification( if ( ok ) "Saved. Start on the Run page unmixes the group's samples with these rows." else
        "The ticks could not be saved in the run folder.", type = if ( ok ) "message" else "error", duration = 6 )
    }, ignoreNULL = FALSE, ignoreInit = TRUE )
    observeEvent( input$result_table_rows_selected, {
      g <- group.entry()
      f <- g$table$fluorophore[ input$result_table_rows_selected ]
      if ( f %in% g$fluorophores$fluorophore ) updateSelectInput( session, "trace_fluor", selected = f )
    } )
    output$heatmap <- renderPlot( {
      req( input$show_heatmap )
      p <- .app.correction.heatmap( model.ticked(), req( input$result_group ) )
      validate( need( !is.null( p ), "No spectrum changed." ) )
      p
    }, height = function() {
      g <- tryCatch( group.entry(), error = function( e ) NULL )
      120 + 22 * max( 1, if ( is.null( g ) ) 1 else nrow( g$fluorophores ) )
    } )
    output$traces <- renderPlot( {
      g <- group.entry()
      req( input$trace_fluor %in% g$fluorophores$fluorophore )
      .app.correction.traces( model(), input$result_group, input$trace_fluor, asp() )
    } )

    # ---- Comparison ----
    observe( {
      g <- group.entry()
      r <- rows()
      files <- unique( c( g$samples, if ( !is.null( r ) ) r$file[ r$particle == "cells" & !r$unstained ] ) )
      files <- files[ file.exists( files ) ]
      cur <- isolate( input$cmp_file )
      updateSelectInput( session, "cmp_file", choices = stats::setNames( files, basename( files ) ),
                         selected = if ( length( cur ) && cur %in% files ) cur else files[ 1 ] )
    } )
    cmp.choices <- reactiveVal( character( 0 ) )
    observe( {
      m <- model()
      f <- req( input$trace_fluor )
      ch <- c( rownames( m$spectra ), "AF" )
      y <- tryCatch( .app.most.affected( m, input$result_group, f ), error = function( e ) ch[ 2 ] )
      ch <- .app.channel.choices( ch, run.settings()$args$control.def.file )
      cmp.choices( ch )
      updateSelectInput( session, "cmp_x", choices = ch, selected = f )
      updateSelectInput( session, "cmp_y", choices = ch, selected = y )
    } )
    observeEvent( input$cmp_axis, {
      a <- input$cmp_axis
      req( a$value %in% cmp.choices() )
      updateSelectInput( session, if ( identical( a$axis, "x" ) ) "cmp_x" else "cmp_y", selected = a$value )
    } )
    observeEvent( input$cmp_run, {
      m <- model.ticked()
      req( input$result_group, nzchar( input$cmp_file ) )
      s <- run.settings()$args
      settings <- list( prior.lambda = if ( is.null( s$prior.lambda ) ) 1 else s$prior.lambda,
                        af.shape.bend = !isFALSE( s$af.shape.bend ), use.variants = isTRUE( s$use.variants ) )
      n <- input$cmp_events
      n <- if ( is.null( n ) || is.na( n ) ) .SC.COMPARE.EVENTS else as.integer( min( max( n, 1000 ), 2e6 ) )
      r <- rows()
      profile <- if ( is.null( r ) ) NULL else r$af.profile[ match( input$cmp_file, r$file ) ]
      res <- withProgress( message = "Unmixing the sample both ways", value = 0.3,
                           tryCatch( .app.correction.compare( m, input$result_group, input$cmp_file, asp(), n, settings,
                                                              if ( length( profile ) == 1L ) profile else NULL,
                                                              input$cmp_gate ),
                                     error = function( e ) e ) )
      if ( inherits( res, "error" ) ) {
        notes( "Comparison", conditionMessage( res ) )
        return()
      }
      rv$compare <- res
    } )
    output$cmp_status <- renderText( {
      res <- rv$compare
      if ( is.null( res ) ) "Press Update Plots to unmix the sample with the base and with the group's corrected spectra." else
        paste0( format( nrow( res$base ), big.mark = "," ), " events of ", basename( isolate( input$cmp_file ) ),
                " (gate: ", tolower( names( .APP.GATE.CHOICES )[ match( isolate( input$cmp_gate ), .APP.GATE.CHOICES ) ] ),
                "; a new gate applies at Update Plots). Drag an axis to change its scale; both plots follow. ",
                "Click an axis label to change its channel." )
    } )
    observe( {
      res <- rv$compare
      x <- input$cmp_x
      y <- input$cmp_y
      req( res, x %in% colnames( res$base ), y %in% colnames( res$base ) )
      top <- asp()$expr.data.max
      for ( side in c( "base", "corrected" ) ) {
        dat <- res[[ side ]]
        session$sendCustomMessage( "as-biaxial", .app.biaxial.message(
          session$ns( if ( side == "base" ) "cmp_left" else "cmp_right" ), "",
          if ( side == "base" ) "Uncorrected" else "Corrected", dat, x, y, top, cmp.choices(),
          session$ns( "cmp_axis" ) ) )
      }
    } )

    # ---- Opening a run: its correction setup ----
    observeEvent( run.dir(), {
      s <- run.settings()
      a <- s$args
      rv$matched <- list()
      rv$compare <- NULL
      if ( is.null( a ) ) return()
      tab <- tryCatch( utils::read.csv( a$samples, stringsAsFactors = FALSE ), error = function( e ) NULL )
      grouped <- if ( is.null( tab ) || !"correction.group" %in% names( tab ) ) NULL else
        tab[ !is.na( tab$correction.group ) & nzchar( tab$correction.group ), , drop = FALSE ]
      active <- !identical( a$correction, "none" ) && !is.null( grouped ) && nrow( grouped ) > 0
      updateCheckboxInput( session, "enable", value = active )
      if ( active ) {
        rv$chosen <- grouped$file
        updateCheckboxInput( session, "per_folder", value = !all( grouped$correction.group == .SC.ALL.GROUP ) )
      }
      ca <- a$correction.args
      rv$unstained <- if ( is.null( ca$unstained ) ) list() else as.list( ca$unstained )
      updateNumericInput( session, "sc_events", value = if ( is.null( ca$max.events ) ) .SC.MAX.EVENTS else ca$max.events )
      updateNumericInput( session, "sc_seed", value = if ( is.null( ca$seed ) ) .SC.SEED else ca$seed )
      updateSelectizeInput( session, "sc_fixed", selected = if ( is.null( ca$fixed.fluorophores ) ) character( 0 ) else
        ca$fixed.fluorophores )
      updateCheckboxInput( session, "sc_smooth", value = !isFALSE( ca$smooth.updates ) )
      updateSelectInput( session, "sc_mode", selected = if ( is.null( ca$settings$smooth.mode ) ) "damped" else
        ca$settings$smooth.mode )
      for ( x in .APP.CORRECTION.SETTINGS ) {
        v <- ca$settings[[ x$key ]]
        updateNumericInput( session, x$id, value = if ( is.null( v ) ) x$default else v )
      }
      updateCheckboxInput( session, "sc_shared", value = isTRUE( ca$settings$shared.direction ) )
      ap <- a$correction.apply
      updateCheckboxInput( session, "use", value = is.null( ap ) || length( ap ) > 0 )
      rv$apply <- if ( length( ap ) ) ap else NULL
    }, ignoreNULL = TRUE )

    # ---- The last session ----
    if ( !is.null( restore ) ) {
      rv$chosen <- restore$chosen
      rv$unstained <- .app.or( restore$unstained, list() )
      updateCheckboxInput( session, "enable", value = isTRUE( restore$active ) )
      rv$apply <- restore$apply
      for ( nm in c( "include_unstained", "include_beads", "per_folder", "use", "sc_shared", "sc_smooth" ) )
        if ( !is.null( restore[[ nm ]] ) ) updateCheckboxInput( session, nm, value = restore[[ nm ]] )
      for ( nm in c( "sc_events", "sc_seed", vapply( .APP.CORRECTION.SETTINGS, `[[`, "", "id" ) ) )
        if ( !is.null( restore[[ nm ]] ) ) updateNumericInput( session, nm, value = restore[[ nm ]] )
      if ( !is.null( restore$sc_mode ) ) updateSelectInput( session, "sc_mode", selected = restore$sc_mode )
    }
    if ( !is.null( app.state ) )
      observe( {
        keep <- list( chosen = rv$chosen, unstained = rv$unstained, active = isTRUE( input$enable ), apply = rv$apply,
                      sc_mode = input$sc_mode )
        for ( nm in c( "include_unstained", "include_beads", "per_folder", "use", "sc_shared", "sc_smooth",
                       "sc_events", "sc_seed", vapply( .APP.CORRECTION.SETTINGS, `[[`, "", "id" ) ) )
          keep[[ nm ]] <- input[[ nm ]]
        app.state$correction <- keep
      } )
  } )
}
