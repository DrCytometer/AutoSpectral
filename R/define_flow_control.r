# define_flow_control.r

##' @title Define Flow Control
#'
#' @description
#' A complex function designed to convert the single-stained control FCS files
#' and the metadata `control.def.file` into a data structure for AutoSpectral.
#' It reads the metadata file, locates the corresponding FCS files, determines
#' the gates needed based on variables such as beads or cells, `large.gate`, and
#' `viability.gate`, and then creates gates for each combination. It imports
#' and gates the data in the FCS files and assigns various factors to track
#' the data. Parallel processing `parallel=TRUE` will likely speed up the run
#' considerably on Mac and Linux systems supporting forking, but will likely
#' not help much on Windows unless >10 cores are available.
#'
#' @param control.dir File path to the single-stained control FCS files.
#' @param control.def.file CSV file defining the single-color control file names,
#' fluorophores they represent, marker names, peak channels, and gating requirements.
#' @param asp The AutoSpectral parameter list defined using
#' `get.autospectral.param`.
#' @param gate Logical, default is `TRUE`, in which case, automated gating will
#' be performed. If `FALSE`, the FCS files will be imported without automatically
#' generated gates applied. That is, all data in the files will be used. This is
#' intended to allow the user to pre-gate the files in commercial software.
#' @param gating.system Character string selecting the automated gating system to
#' employ in defining the initial scatter gates for identifying cells in the FCS
#' files. Options are `landmarks` and `density`. The `density` option uses the
#' original gating system from AutoSpill, picking cell populations based on dense
#' regions on FSC/SSC. The default `landmarks` system picks out the cell regions
#' using the brightest events in the peak channel for the single-stained control(s).
#' This approach is generally more robust. A good way to use this is to utilize
#' `landmarks` in combination with specifying which single-stained control files
#' should be used for defining the gates. For example, abundant, bright cell
#' markers such as CD4 will reliably identify the lymphocyte region, as CD14 will
#' identify the monocyte region, etc. For more instructions, see the help pages
#' on GitHub.
#' @param gate.list Optional named list of gates. To use this, pre-define the
#' gates using `define.gate.landmarks()` and/or `define.gate.density()`, ensure
#' that the names of the gates correspond to the names in the `control.def.file`,
#' and ensure that the `gate.name` column has been filled in for the
#' `control.def.file`. Default `NULL` will revert to creating new gates.
#' @param parallel Logical, default is `FALSE`, in which case parallel processing
#' will not be used. Parallel processing is almost never faster now.
#' @param verbose Logical, default is `TRUE`. Set to `FALSE` to suppress messages.
#' @param threads Numeric, number of threads to use for parallel processing.
#' Default is `NULL` which will revert to `asp$worker.process.n` if
#' `parallel=TRUE`.
#' @param color.palette Optional character string defining the viridis color
#' palette to be used for the fluorophore traces. Use `rainbow`
#' to be similar to FlowJo or SpectroFlo. Other options are the viridis color
#' options: `magma`, `inferno`, `plasma`, `viridis`, `cividis`, `rocket`, `mako`
#' and `turbo`.
#' @param allow.duplicate.controls Logical, default `FALSE`. Set `TRUE` to
#' permit multiple single-stained controls for the same fluorophore
#' (diagnostic/QC use only). Each is tracked internally under a unique
#' `sample` identifier. The resulting spectral reference library still needs
#' to be reduced to one row per fluorophore before unmixing --
#' see `check.spectra.duplicates()`.
#'
#' @return A list (`flow.control`) with the following components:
#' - `filename`: Names of the single-color control files.
#' - `fluorophore`: Corresponding fluorophores used in the experiment. May
#' contain duplicates if multiple controls were run for the same fluorophore;
#' see `sample` for the unique per-control identifier.
#' - `antigen`: Corresponding markers used in the experiment.
#' - `control.type`: Type of control used (beads or cells).
#' - `universal.negative`: Corresponding universal negative for each control.
#' - `viability`: Logical factor; whether a control represents a viability marker.
#' - `large.gate`: Logical factor; large gate setting.
#' - `autof.channel.idx`: Index of the autofluorescence marker channel.
#' - `event.number.width`: Width of the event number.
#' - `expr.data.max`: Maximum expression data value.
#' - `expr.data.max.ceil`: Ceiling of the maximum expression data value.
#' - `expr.data.min`: Minimum expression data value.
#' - `channel`: Preliminary peak channels for the fluorophores.
#' - `channel.n`: Number of channels.
#' - `spectral.channel`: Spectral channel information.
#' - `spectral.channel.n`: Number of spectral channels.
#' - `sample`: Unique per-control identifier. Equal to `fluorophore` unless
#' multiple controls share a fluorophore, in which case it is disambiguated
#' (e.g. `"PE (cells)"`, `"PE (cells) (CD4)"`).
#' - `scatter.and.channel`: FSC, SSC, and peak channel information.
#' - `scatter.and.channel.label`: Labels for scatter and channel.
#' - `scatter.and.channel.spectral`: FSC, SSC, and spectral channels.
#' - `scatter.parameter`: Scatter parameters used for gating.
#' - `event`: Event factor.
#' - `event.n`: Number of events.
#' - `event.sample`: Sample information for events. Links events to samples.
#' - `event.type`: Type of events.
#' - `expr.data`: Expression data used for extracting spectra.
#'
#' @seealso
#' * [tune.gate()]
#' * [define.gate.landmarks()]
#' * [define.gate.density()]
#' * [do.gate()]
#' * [gate.define.plot()]
#'
#' @export
#'
#' @references Roca, Carlos P et al. "AutoSpill is a principled framework that
#' simplifies the analysis of multichromatic flow cytometry data" \emph{Nature
#' Communications} 12 (2890) 2021.

define.flow.control <- function(
    control.dir,
    control.def.file,
    asp,
    gate = TRUE,
    gating.system = c("density", "landmarks"),
    gate.list = NULL,
    parallel = FALSE,
    verbose = TRUE,
    threads = NULL,
    color.palette = NULL,
    allow.duplicate.controls = FALSE
) {

  if ( verbose ) message( "\033[34mChecking control file for errors \033[0m" )
  check.control.file(
    control.dir, control.def.file, asp, strict = TRUE,
    allow.duplicate.controls = allow.duplicate.controls
  )

  # read control info
  if ( verbose ) message( "\033[34mReading control information \033[0m" )
  control.table <- utils::read.csv(
    control.def.file,
    stringsAsFactors = FALSE,
    strip.white = TRUE
  )

  # trim white space, convert blanks to NAs
  control.table[] <- lapply( control.table, function( x ) {
    if ( is.character( x ) ) {
      x <- trimws( x )
      x[ x == "" ] <- NA
      x
    } else x
  } )

  # check the user-supplied gates for consistency and structure
  if ( !is.null( gate.list ) ) check.gates( gate.list, control.table, asp )

  # read channels from an FCS file
  first.fcs <- file.path( control.dir, control.table$filename[ 1 ] )
  spectral.channel <- .derive.spectral.channels( first.fcs, asp )
  spectral.channel.n <- length( spectral.channel )

  ## record and store voltages/gain (median across controls) and the
  ## instrument identity for checks during unmixing
  header <- readFCSheader( file.path( control.dir, control.table$filename[ 1 ] ) )[[ 1 ]]

  spectral.voltages <- tryCatch(
    .median.control.voltages( control.dir, control.table$filename, spectral.channel, asp ),
    error = function( e ) {
      warning( "Failed to extract spectral voltages/gains: ", e$message,
               call. = FALSE )
      stats::setNames( rep( NA_character_, length( spectral.channel ) ), spectral.channel )
    }
  )

  # set samples and gate combos. Multiple controls are permitted for the same
  # fluorophore (validate.control.file() only warns on this); `sample` is the
  # unique per-control identifier used everywhere downstream instead of the
  # (possibly duplicated) `fluorophore` column.
  control.table$sample <- .build.control.sample.names(
    control.table$fluorophore, control.table$control.type, control.table$marker
  )
  gating.system <- match.arg( gating.system )
  control.table <- assign.gates( control.table, gating.system, gate, verbose )

  if ( anyDuplicated( control.table$sample ) != 0 )
    stop( "Internal error: control.table$sample is not unique after assign.gates()",
          call. = FALSE )

  # set factors and fill in missing data
  flow.fluorophore <- control.table$fluorophore
  flow.fluorophore[ is.na( flow.fluorophore ) ] <- "Negative"
  flow.antigen <- control.table$marker

  flow.control.type <- control.table$control.type

  flow.antigen[ flow.fluorophore == "AF" ] <- "AF"
  flow.antigen[ is.na( flow.antigen ) ] <- "other"

  flow.viability <- control.table$is.viability
  flow.viability[ is.na( flow.viability ) ] <- FALSE
  names( flow.viability ) <- control.table$sample

  flow.universal.negative <- control.table$universal.negative
  flow.universal.negative[ is.na( flow.universal.negative ) ] <- FALSE
  names( flow.universal.negative ) <- control.table$sample

  flow.large.gate <- control.table$large.gate
  flow.large.gate[ is.na( flow.large.gate ) ] <- FALSE
  names( flow.large.gate ) <- control.table$sample

  # set default AF channel if none has been provided
  flow.channel <- control.table$channel
  if ( any( flow.fluorophore == "AF" ) ) {
    idx <- which( flow.fluorophore == "AF" )
    if ( length( flow.channel[ idx ] ) == 0 || all( is.na( flow.channel[ idx ] ) ) ) {
      flow.channel[ idx ] <- asp$af.channel
    }
  }
  flow.channel[ is.na( flow.channel ) ] <- "other"

  flow.autof.marker.idx <- which( flow.antigen == "AF" )
  if ( length( flow.autof.marker.idx ) != 1 ) flow.autof.marker.idx <- NULL

  # read scatter parameters
  if ( verbose ) message( "\033[34mDetermining channels to be used \033[0m" )

  flow.scatter.parameter <- read.scatter.parameter( asp )

  # set scatter parameters and channels
  all.channels <- colnames(
    readFCS( file.path( control.dir, control.table$filename[ 1 ] ), start.row = 1, end.row = 1 )
  )
  flow.scatter.and.channel <- c(
    asp$default.time.parameter,
    flow.scatter.parameter,
    flow.channel )
  flow.scatter.and.channel.spectral <- c(
    asp$default.time.parameter,
    flow.scatter.parameter,
    spectral.channel )

  flow.scatter.and.channel.matched.bool <-
    flow.scatter.and.channel.spectral %in% all.channels

  if ( !all( flow.scatter.and.channel.matched.bool ) ) {
    channel.matched <-
      flow.scatter.and.channel.spectral[ flow.scatter.and.channel.matched.bool ]
    flow.scatter.and.channel.unmatched <- paste0(
      sort( setdiff( flow.scatter.and.channel.spectral, channel.matched ) ),
      collapse = ", " )
    flow.set.unmatched <- paste0(
      sort( setdiff( all.channels, channel.matched ) ),
      collapse = ", " )
    error.msg <- sprintf(
      "wrong channel name, not found in fcs data\n\texpected: %s\n\tfound: %s",
      flow.scatter.and.channel.unmatched, flow.set.unmatched )
    stop( error.msg, call. = FALSE )
  }

  names( flow.channel ) <- control.table$sample

  if ( anyDuplicated( flow.scatter.and.channel.spectral ) != 0 )
    stop( "Names for channels overlap", call. = FALSE )

  # set labels for time, scatter parameters and channels
  flow.scatter.and.channel.label <- c(
    "Time", flow.scatter.parameter,
    ifelse( ! is.na( flow.antigen ),
            paste0( flow.antigen, " - ", flow.fluorophore ), flow.channel )
    )
  names( flow.scatter.and.channel.label ) <- flow.scatter.and.channel

  # get range of fcs data
  flow.set.resolution <- asp$expr.data.max
  flow.expr.data.min <- asp$expr.data.min
  flow.expr.data.max <- asp$expr.data.max
  flow.expr.data.max.ceil <- ceiling( flow.expr.data.max / asp$data.step ) *
    asp$data.step

  # create figure and table directories
  #if ( verbose ) message( "\033[34mCreating output folders \033[0m" )
  # create.directory( asp )

  # Ensure flow.file.name and other vectors match the expanded control.table
  flow.file.name <- control.table$filename
  names( flow.file.name ) <- control.table$sample

  final.gate.list <- list()

  # asp from get.autospectral.param( figures = FALSE ) carries no gate folder.
  # Gate definition plots are always drawn, so they fall back to the standard
  # name; asp$figure.gate.dir stays NULL, which keeps the per-sample gate
  # plots in get.gated.flow.expression.data() off.
  gate.dir <- if ( is.null( asp$figure.gate.dir ) ) "figure_gate" else asp$figure.gate.dir

  if ( gate ) {
    if ( verbose ) message( "\033[34mDefining gates \033[0m" )

    if ( !dir.exists( gate.dir ) ) dir.create( gate.dir )

    unique.names <- unique( control.table$gate.name )

    for ( g.name in unique.names ) {
      is.orphan <- grepl( "density_orphan", g.name )
      # prioritize pre-defined gate from user
      if ( !is.null( gate.list ) && g.name %in% names( gate.list ) ) {
        final.gate.list[[ g.name ]] <- gate.list[[ g.name ]]
      } else {
        # define gate using the chosen system (landmarks/density)
        if ( is.orphan || gating.system == "density" ) {
          final.gate.list[[ g.name ]] <- define.gate.density(
            control.file = NULL,
            control.dir = control.dir,
            asp = asp,
            gate.name = g.name,
            output.dir = gate.dir,
            verbose = FALSE,
            control.table = control.table,
            color.palette = if ( is.null(color.palette) ) "plasma" else color.palette
          )
        } else {
          final.gate.list[[ g.name ]] <- define.gate.landmarks(
            control.file = NULL,
            control.dir = control.dir,
            asp = asp,
            gate.name = g.name,
            output.dir = gate.dir,
            verbose = FALSE,
            control.table = control.table,
            check = FALSE,
            color.palette = if ( is.null(color.palette) ) "plasma" else color.palette
          )
        }
      }
    }
  }

  # map sample names to gate names
  flow.gate <- control.table$gate.name
  names( flow.gate ) <- control.table$sample

  # read in FCS files
  if ( verbose ) message( "\033[34mReading FCS files \033[0m" )

  args.list <- list(
    file.name = flow.file.name,
    control.dir = control.dir,
    scatter.and.spectral.channel = flow.scatter.and.channel.spectral,
    spectral.channel = spectral.channel,
    set.resolution = flow.set.resolution,
    flow.gate = flow.gate,
    gate.list = final.gate.list,
    scatter.param = flow.scatter.parameter,
    scatter.and.channel.label = flow.scatter.and.channel.label,
    asp = asp,
    apply.gate = gate,
    color.palette = if ( is.null(color.palette) ) "mako" else color.palette
  )

  # set up parallel processing
  if ( parallel ) {
    if ( is.null( threads ) ) threads <- asp$worker.process.n

    if ( verbose & gate ) message( "\033[34mPlotting gates... \033[0m" )

    exports <- c( "control.table", "args.list", "gate.sample.plot",
                  "get.gated.flow.expression.data", "readFCS" )
    result <- create.parallel.lapply(
      asp,
      exports,
      parallel = parallel,
      threads = threads,
      export.env = environment()
    )
    lapply.function <- result$lapply
  } else {
    lapply.function <- lapply
    result <- list( cleanup = NULL )
  }

  # main call to read in flow data
  flow.expr.data <- tryCatch( {
    lapply.function( control.table$sample, function( f ) {
      do.call( get.gated.flow.expression.data, c( list( f ), args.list ) )
    } )
  }, finally = {
    # clean up cluster when done if applicable
    if ( !is.null( result$cleanup ) ) result$cleanup()
  } )

  names( flow.expr.data ) <- control.table$sample

  # organize data
  if ( verbose ) message( "\033[34mOrganizing control info \033[0m" )

  flow.sample.n <- length( control.table$sample )
  flow.sample.event.number.max <- 0

  # track negatives that have already been re-gated so we don't rebuild
  # the same fallback gate twice if two stained samples share one negative
  fallback.negative.done <- character( 0 )
  neg.sample.pattern <- "(^AF$)|(\\bAF\\b)|(\\bnegative\\b)|(\\bunstained\\b)"

  for ( fs.idx in 1 : flow.sample.n ) {
    flow.sample.event.number <- nrow( flow.expr.data[[ fs.idx ]]  )

    low.events <- is.null( flow.sample.event.number ) ||
      flow.sample.event.number < asp$min.cell.warning.n

    samp.name <- control.table$sample[ fs.idx ]
    samp.is.neg <- grepl( neg.sample.pattern, control.table$fluorophore[ fs.idx ],
                          ignore.case = TRUE )

    # Fallback: give an under-populated stained sample its own landmark gate,
    # built purely from its own brightest events, rather than relying on the
    # shared group gate. Unstained/AF controls are skipped here since there's
    # no peak channel to draw landmarks from.
    if ( gate && low.events && !samp.is.neg ) {

      if ( verbose ) {
        message( paste0(
          "\033[33mSample '", samp.name, "' has fewer than ",
          asp$min.cell.warning.n, " events after gating (",
          ifelse( is.null( flow.sample.event.number ), 0, flow.sample.event.number ),
          "). Defining a sample-specific fallback gate...\033[0m"
        ) )
      }

      fallback.gate.name <- paste0( samp.name, "_fallback" )

      # single-row control table so the gate is drawn only from this sample
      fallback.control.table <- control.table[ fs.idx, ]
      fallback.control.table$gate.name   <- fallback.gate.name
      fallback.control.table$gate.define <- TRUE

      fallback.gate <- tryCatch(
        define.gate.landmarks(
          control.file = NULL,
          control.dir = control.dir,
          asp = asp,
          gate.name = fallback.gate.name,
          n.cells = min( 2000, asp$min.cell.warning.n * 4 ),
          output.dir = gate.dir,
          verbose = FALSE,
          control.table = fallback.control.table,
          check = FALSE,
          color.palette = if ( is.null( color.palette ) ) "plasma" else color.palette
        ),
        error = function( e ) {
          warning( paste0(
            "Fallback gate definition failed for '", samp.name, "': ", e$message
          ), call. = FALSE )
          NULL
        }
      )

      if ( !is.null( fallback.gate ) ) {
        final.gate.list[[ fallback.gate.name ]] <- fallback.gate
        args.list$gate.list <- final.gate.list

        # re-gate the stained sample with its own custom gate
        flow.gate[ samp.name ] <- fallback.gate.name
        args.list$flow.gate <- flow.gate

        flow.expr.data[[ fs.idx ]] <- do.call(
          get.gated.flow.expression.data, c( list( samp.name ), args.list )
        )

        # apply the same fallback gate to the matching unstained/universal
        # negative sample so the pair stays consistent. universal.negative
        # stores the negative control's filename, so resolve that to its row
        # first, then use the row's sample name for gate/expression indexing
        neg.filename <- control.table$universal.negative[ fs.idx ]
        if ( !is.na( neg.filename ) ) {
          neg.idx <- which( control.table$filename == neg.filename )
          neg.name <- control.table$sample[ neg.idx ]

          if ( length( neg.idx ) == 1 && !( neg.name %in% fallback.negative.done ) ) {
            flow.gate[ neg.name ] <- fallback.gate.name
            args.list$flow.gate <- flow.gate

            flow.expr.data[[ neg.idx ]] <- do.call(
              get.gated.flow.expression.data, c( list( neg.name ), args.list )
            )
            fallback.negative.done <- c( fallback.negative.done, neg.name )
          }
        }

        flow.sample.event.number <- nrow( flow.expr.data[[ fs.idx ]] )
      }
    }

    # Guard: gating (still) returned zero events, even after any sample-
    # specific fallback gate attempted above. Rather than dropping the
    # sample entirely, fall back to ALL events for this sample, ungated
    # (only the resolution-limit filter in get.gated.flow.expression.data()
    # is applied). This keeps the sample in the pipeline with a loud
    # warning instead of a silent drop or a downstream crash.
    if ( is.null( flow.sample.event.number ) || flow.sample.event.number == 0 ) {

      warning( paste0(
        "Sample '", samp.name, "' (", flow.file.name[ fs.idx ], ") returned 0 ",
        "events after gating (including after any sample-specific fallback ",
        "gate). Falling back to ALL events for this sample, UNGATED. This ",
        "usually means the automatic gate doesn't fit this population (e.g. ",
        "a bead or debris-adjacent population). Inspect the scatter plots ",
        "in figure_gate, and consider defining a gate for this sample ",
        "manually before calling define.flow.control(), using ",
        "define.gate.landmarks() (peak-channel landmark gating) or ",
        "define.gate.density() (density-based gating), then pass the ",
        "resulting gate in via `gate.list`/`flow.gate` rather than relying ",
        "on the automatic fallback."
      ), call. = FALSE )

      args.list.ungated <- args.list
      args.list.ungated$apply.gate <- FALSE

      flow.expr.data[[ fs.idx ]] <- do.call(
        get.gated.flow.expression.data, c( list( samp.name ), args.list.ungated )
      )

      flow.sample.event.number <- nrow( flow.expr.data[[ fs.idx ]] )

      if ( is.null( flow.sample.event.number ) || flow.sample.event.number == 0 ) {
        warning( paste0(
          "Sample '", samp.name, "' (", flow.file.name[ fs.idx ], ") has 0 ",
          "events even ungated -- the FCS file appears to be empty (or every ",
          "event failed the resolution-limit filter). This sample will be ",
          "skipped. If the file is not actually empty, check the raw FCS in ",
          "a viewer before re-running; a pre-defined gate from ",
          "define.gate.landmarks() or define.gate.density() will not help ",
          "if there is no usable data in the file."
        ), call. = FALSE )
        next
      }
    }

    # warn if still few events even after the fallback attempt
    if ( flow.sample.event.number < asp$min.cell.warning.n ) {
      warning( paste0(
        "\033[31m",
        "Warning! Fewer than ", asp$min.cell.warning.n, " gated events in ",
        flow.file.name[ fs.idx ],
        "\033[0m", "\n"
      ) )
    }

    rownames( flow.expr.data[[ fs.idx ]] ) <- paste(
      control.table$sample[ fs.idx ], seq_len( flow.sample.event.number ), sep = "_" )

    if ( flow.sample.event.number > flow.sample.event.number.max )
      flow.sample.event.number.max <- flow.sample.event.number
  }

  flow.event.number.width <- floor( log10( flow.sample.event.number.max ) ) + 1
  flow.event.regexp <- sprintf( "\\.[0-9]{%d}$", flow.event.number.width )

  # set rownames
  for ( fs.idx in 1 : flow.sample.n ) {
    flow.sample.event.number <- nrow( flow.expr.data[[ fs.idx ]]  )

    # a sample skipped above (0 events, even ungated) leaves a NULL or
    # 0-row entry here; `1 : 0` counts backwards (1, 0) instead of giving
    # an empty sequence, which mismatches a 0-row matrix and throws
    # "length of 'dimnames' [1] not equal to array extent". seq_len()
    # avoids that, and skipping NULL/0-row entries avoids it entirely.
    if ( is.null( flow.sample.event.number ) || flow.sample.event.number == 0 ) next

    flow.the.sample <- control.table$sample[ fs.idx ]
    flow.the.event <- sprintf(
      "%s.%0*d", flow.the.sample,
      flow.event.number.width, seq_len( flow.sample.event.number )
    )
    rownames( flow.expr.data[[ fs.idx ]] ) <- flow.the.event
  }

  flow.expr.data <- do.call( rbind, flow.expr.data )

  # set events
  flow.event <- rownames( flow.expr.data )
  flow.event.n <- length( flow.event )
  flow.event.sample <- sub( flow.event.regexp, "", flow.event )
  flow.event.sample <- factor( flow.event.sample, levels = control.table$sample )
  event.type.factor <- control.table$sample
  names( event.type.factor ) <- flow.control.type
  flow.event.type <- factor(
    flow.event.sample,
    levels = event.type.factor,
    labels = names( event.type.factor ) )
  names( flow.control.type ) <- control.table$sample

  # quickly re-determine peak AF channel empirically
  if ( any( flow.fluorophore == "AF" ) ) {
    idx <- which( flow.fluorophore == "AF" )
    af.data <- flow.expr.data[ which( flow.event.sample == "AF" ), ]
    af.max <- which.max( colMeans( af.data[ , spectral.channel ] ) )
    flow.channel[ idx ] <- spectral.channel[ af.max ]
  }

  # make control info
  flow.control <- list(
    filename = flow.file.name,
    fluorophore = flow.fluorophore,
    antigen = flow.antigen,
    control.type = flow.control.type,
    universal.negative = flow.universal.negative,
    viability = flow.viability,
    large.gate = flow.large.gate,
    autof.channel.idx = flow.autof.marker.idx,
    event.number.width = flow.event.number.width,
    expr.data.max = flow.expr.data.max,
    expr.data.max.ceil = flow.expr.data.max.ceil,
    expr.data.min = flow.expr.data.min,
    channel = flow.channel,
    channel.n = length( flow.channel ),
    spectral.channel = spectral.channel,
    spectral.channel.n = spectral.channel.n,
    voltages = spectral.voltages,
    cytometer.model = unname( header[ "$CYT" ] ),
    cytometer.serial = unname( header[ "$CYTSN" ] ),
    sample = control.table$sample,
    scatter.and.channel = flow.scatter.and.channel,
    scatter.and.channel.label = flow.scatter.and.channel.label,
    scatter.and.channel.spectral = flow.scatter.and.channel.spectral,
    scatter.parameter = flow.scatter.parameter,
    event = flow.event,
    event.n = flow.event.n,
    event.sample = flow.event.sample,
    event.type = flow.event.type,
    expr.data = flow.expr.data
  )

  if ( verbose && gate ) {
    message(
      paste0(
        "\033[32m",
        "Control setup complete!",
        "\n",
        "Review gates in figure_gate.",
        "\033[0m"
      )
    )
  } else if ( verbose ) {
    message(
      paste0(
        "\033[32m",
        "Control setup complete!",
        "\033[0m"
      )
    )
  }

  return( flow.control )
}
