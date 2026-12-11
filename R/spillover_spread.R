# spillover_spread.R

#' @title Get Spillover Spread
#'
#' @description
#' Measures the spillover spread of every single-stained control and the
#' unmixed positivity thresholds of the unstained cells, without looking for
#' spectral variants. These are the first step the noise-model unmixing needs
#' (`estimate.noise.model()` reads the thresholds; the spread sets how wide a
#' negative is beside a bright dye), and they are the same numbers
#' `get.spectral.variants()` reports, measured the same way, so the spread no
#' longer depends on whether variants are wanted.
#'
#' In plain terms: a bright dye adds noise to the fluorophores whose spectra
#' overlap it, so their negatives get wider beside it. For each control the
#' function measures, for every other fluorophore, how much variance the
#' dye adds per unit of its own brightness. The thresholds are the 99.5th
#' (and 0.5th) percentiles of each fluorophore in the unstained cells
#' unmixed with per-cell AF.
#'
#' The maths (Residual Model, Cai et al. 2026): each control's positive
#' events are background-corrected by scatter-matched neighbours in their
#' universal negative, fitted by a low-rank design (AF principal components
#' and the dye's own row), and the residual is projected through the
#' panel's unmixing matrix. For each target k the variance of that
#' projection is fitted as \eqn{a_k + b_k x} in the dye's abundance x from
#' squared normalised MADs over 20 quantile bins (`"binned.mad"`); \eqn{b_k}
#' is the spillover spread. Rows from fewer than `spread.min.events` events
#' are filled from the hotspot matrix when enough trusted rows exist to
#' calibrate it.
#'
#' @param control.dir Character, folder of the single-stained control FCS
#'   files.
#' @param control.def.file Character, the control definition CSV.
#' @param asp The AutoSpectral parameter list.
#' @param spectra Numeric matrix, reference spectra (fluorophores x
#'   detectors). An `AF` row is ignored.
#' @param figures Logical, save the spread heatmap. Default `TRUE`.
#' @param output.dir Folder for `spillover_spread.rds`. Default
#'   `asp$variant.dir`.
#' @param save Logical, save the result. Default `TRUE`.
#' @param parallel,threads Threading of the AF extraction and unmixing of the
#'   unstained cells. Defaults `TRUE`, `NULL`.
#' @param verbose Logical. Default `TRUE`.
#' @param n.cells Integer, the brightest `2 * n.cells` positive events of a
#'   control are used. Default `10000`.
#' @param k.neighbors Integer, scatter-matched negatives per event. Default
#'   `3`.
#' @param af.collinear.threshold Numeric, cosine to an AF principal direction
#'   above which a cell control is fitted without the AF rows. Default
#'   `0.95`.
#' @param spread.min.events,spread.hotspot.fallback,spread.hotspot.min.pairs
#'   Trusted rows and the hotspot fallback, as in `get.spectral.variants()`.
#' @param spread.estimator,spread.n.bins,spread.min.bin.events,huber.k,huber.max.iter
#'   The Residual Model line, as in `get.fluor.variants()`.
#' @param use.unmixed Logical, default `TRUE`. With `FALSE` no unmixed
#'   thresholds or spread are measured (panels of collinear fluorophores).
#' @param unstained.sample Optional path to the unstained cell FCS file,
#'   used when the control file has no `AF` row.
#' @param gating,singlet.quantiles,remove.doublets Which events of each
#'   control, universal negative and unstained file are read, as in
#'   `learn.variant.terms()`: `"automated"` (default), the cleaning
#'   `get.spectra.automated()` applies to the controls; a `flow.control` from
#'   `define.flow.control()`; or `"none"`, every event. The AF spectra of the
#'   unstained cells are extracted from the whole file, as `get.af.spectra()`
#'   does.
#'
#' @return A list: `thresholds` and `neg.thresholds` (named per fluorophore,
#'   as in `get.spectral.variants()`), `raw.thresholds` (99.5th percentile of
#'   the unstained cells per detector), `spillover.spread` and
#'   `spillover.spread.intercept` (source x target; see
#'   `get.spectral.variants()`), `unstained` (the unstained file) and
#'   `gating` (a description of the event gating). It
#'   carries a `built.from` attribute (fingerprints of the spectra, the
#'   control file and the settings) so that `set.model.part()` can check it
#'   belongs with the other parts of an `autospectral.model`.
#'
#' @references
#' Cai X et al. (2026). Residual Model for unmixed spread prediction in
#' spectral flow cytometry. \emph{bioRxiv} 2026.01.27.701929.
#'
#' @export

get.spillover.spread <- function(
    control.dir,
    control.def.file,
    asp,
    spectra,
    figures                  = TRUE,
    output.dir               = NULL,
    save                     = TRUE,
    parallel                 = TRUE,
    threads                  = NULL,
    verbose                  = TRUE,
    n.cells                  = 10000L,
    k.neighbors              = 3L,
    af.collinear.threshold   = 0.95,
    spread.min.events        = 50L,
    spread.hotspot.fallback  = TRUE,
    spread.hotspot.min.pairs = 20,
    spread.estimator         = c( "binned.mad", "huber.squared" ),
    spread.n.bins            = 20L,
    spread.min.bin.events    = 20L,
    huber.k                  = 1.345,
    huber.max.iter           = 100L,
    use.unmixed              = TRUE,
    unstained.sample         = NULL,
    gating                   = "automated",
    singlet.quantiles        = .GATING.SINGLET.QUANTILES,
    remove.doublets          = TRUE
) {

  spread.estimator <- match.arg( spread.estimator )
  gating <- .event.gating( gating, singlet.quantiles, remove.doublets )

  if ( !is.matrix( spectra ) && !is.data.frame( spectra ) )
    stop( "`spectra` must be a numeric matrix (fluorophores in rows, detectors in columns).",
          call. = FALSE )
  spectra <- as.matrix( spectra )
  storage.mode( spectra ) <- "double"
  if ( is.null( rownames( spectra ) ) )
    stop( "`spectra` must have rownames giving fluorophore names.", call. = FALSE )

  if ( is.null( output.dir ) ) output.dir <- asp$variant.dir
  if ( save && !dir.exists( output.dir ) ) dir.create( output.dir, recursive = TRUE )

  fluorophores <- rownames( spectra )[ rownames( spectra ) != "AF" ]
  spectra      <- spectra[ fluorophores, , drop = FALSE ]

  ctl <- .spread.control.table(
    control.dir, control.def.file, asp, spectra, fluorophores,
    unstained.sample, verbose, caller = "get.spillover.spread()" )
  spectra          <- ctl$spectra
  spectral.channel <- ctl$spectral.channel
  scatter.channel  <- ctl$scatter.channel

  setup <- .spread.setup(
    ctl$unstained.file, asp, spectra, fluorophores, spectral.channel,
    scatter.channel, control.dir, ctl$control.type, ctl$universal.negative,
    use.unmixed, parallel, threads, verbose, gating = gating )

  if ( verbose )
    message( paste0( "\033[34m", "Measuring spillover spread", "\033[0m" ) )

  lines <- lapply( ctl$table.fluors, function( f ) {
    tryCatch(
      expr = {
        if ( is.na( ctl$flow.channel[ f ] ) )
          stop( paste( "No flow channel mapped for", f ) )
        fit <- .control.positive.fit(
          f, ctl$flow.file.name, control.dir, asp, spectra, verbose,
          spectral.channel, scatter.channel, ctl$universal.negative,
          ctl$control.type, setup$raw.thresholds, ctl$flow.channel,
          setup$af.pcs.list, setup$neg.cache, NULL, n.cells, k.neighbors,
          af.collinear.threshold, gating = gating )
        if ( is.null( fit ) ) NULL else
          .control.spread.line(
            fit$b.h, fit$resid.lr, spectra, use.unmixed, spread.estimator,
            spread.n.bins, spread.min.bin.events, huber.k, huber.max.iter )
      },
      error = function( e ) {
        warning( paste( "Spillover spread failed for:", f, "| Error:", conditionMessage( e ) ),
                 call. = FALSE )
        NULL
      }
    )
  } )
  names( lines ) <- ctl$table.fluors

  pick <- function( field ) lapply( lines, function( l ) if ( is.null( l ) ) NULL else l[[ field ]] )

  spread <- .assemble.spillover.spread(
    pick( "slope" ), pick( "intercept" ), pick( "n" ), pick( "source" ),
    fluorophores, spectra, spread.min.events, spread.hotspot.fallback,
    spread.hotspot.min.pairs, asp, figures, verbose )

  result <- list(
    thresholds                 = setup$unmixed.thresholds,
    neg.thresholds             = setup$neg.thresholds,
    raw.thresholds             = setup$raw.thresholds,
    spillover.spread           = spread$spillover.spread,
    spillover.spread.intercept = spread$spillover.spread.intercept,
    unstained                  = ctl$unstained.file,
    gating                     = .gating.description( gating )
  )
  attr( result, "built.from" ) <- .built.from(
    spectra, control.def.file, step = "get.spillover.spread()",
    settings = list( n.cells = n.cells, k.neighbors = k.neighbors,
                     af.collinear.threshold = af.collinear.threshold,
                     spread.min.events = spread.min.events,
                     spread.hotspot.fallback = spread.hotspot.fallback,
                     spread.hotspot.min.pairs = spread.hotspot.min.pairs,
                     spread.estimator = spread.estimator, spread.n.bins = spread.n.bins,
                     spread.min.bin.events = spread.min.bin.events, huber.k = huber.k,
                     huber.max.iter = huber.max.iter, use.unmixed = use.unmixed,
                     unstained = basename( ctl$unstained.file ),
                     gating = .gating.description( gating ) ) )

  if ( save ) saveRDS( result, file = file.path( output.dir, "spillover_spread.rds" ) )

  result
}


#' Control file of the spread and variant steps.
#'
#' Checks and reads the control file, the scatter and spectral channels and
#' the unstained cell file, and reorders `spectra` to the data's detectors.
#' Shared by `get.spectral.variants()` and `get.spillover.spread()`;
#' `caller` names the function in error messages.
#'
#' @return A list: `spectra`, `spectral.channel`, `scatter.channel`,
#'   `table.fluors` (controls also in `spectra`), named vectors
#'   `universal.negative`, `flow.channel`, `flow.file.name`, `control.type`,
#'   and `unstained.file`.
#'
#' @noRd
.spread.control.table <- function( control.dir, control.def.file, asp, spectra,
                                   fluorophores, unstained.sample, verbose,
                                   caller, require.unstained = TRUE ) {

  if ( !file.exists( control.def.file ) )
    stop( paste( "Unable to locate control.def.file:", control.def.file ),
          call. = FALSE )

  if ( verbose ) message( "\033[32mChecking control file and fluorophore labels for errors \033[0m" )
  check.control.file(
    control.dir, control.def.file, asp, strict = TRUE,
    allow.duplicate.controls = FALSE
  )

  control.table <- utils::read.csv(
    control.def.file, stringsAsFactors = FALSE, strip.white = TRUE
  )
  control.table[] <- lapply( control.table, function( x ) {
    if ( is.character( x ) ) { x <- trimws( x ); x[ x == "" ] <- NA; x } else x
  } )

  # scatter channels (needed for KNN matching in get.fluor.variants)
  scatter.channel          <- read.scatter.parameter( asp )
  spectral.channel         <- colnames( spectra )

  if ( grepl( "Discover", asp$cytometer ) )
    spectral.channel <- spectral.channel[ grep( asp$spectral.channel, spectral.channel ) ]

  table.fluors <- control.table$fluorophore
  table.fluors <- table.fluors[ !is.na( table.fluors ) ]

  if ( anyDuplicated( table.fluors ) != 0 )
    stop(
      paste0(
        caller, " does not support multiple controls per ",
        "fluorophore. Duplicated in `control.def.file`: ",
        paste( unique( table.fluors[ duplicated( table.fluors ) ] ), collapse = ", " ), "."
      ),
      call. = FALSE
    )

  universal.negative <- control.table$universal.negative
  universal.negative[ is.na( universal.negative ) ] <- "FALSE"
  names( universal.negative ) <- table.fluors
  flow.channel       <- control.table$channel
  names( flow.channel ) <- table.fluors
  flow.file.name     <- control.table$filename
  names( flow.file.name ) <- table.fluors
  control.type <- control.table$control.type
  names( control.type ) <- table.fluors

  has.af.row <- "AF" %in% table.fluors

  if ( require.unstained && !has.af.row && is.null( unstained.sample ) )
    stop(
      "An unstained cell control is required for ", caller, ": ",
      "either include an `AF` row in the control file, or supply the ",
      "`unstained.sample` argument.",
      call. = FALSE
    )

  if ( has.af.row && !is.null( unstained.sample ) && verbose )
    message(
      "\033[33mBoth an `AF` row in the control file and `unstained.sample` ",
      "were supplied; using the in-situ `AF` control from the control ",
      "file.\033[0m"
    )

  unstained.file <- if ( has.af.row )
    file.path( control.dir, flow.file.name[ "AF" ] )
  else
    unstained.sample

  # ensure spectra columns match channel order
  spectra.cols <- colnames( spectra )
  if ( !identical( spectral.channel, spectra.cols ) ) {
    if ( all( spectra.cols %in% spectral.channel ) &&
         length( spectra.cols ) == length( spectral.channel ) ) {
      spectra <- spectra[ , spectral.channel ]
      message( "\033[32m", "Columns of spectra reordered to match data", "\033[0m" )
    } else {
      stop( "Column names in spectra and data do not match.", call. = FALSE )
    }
  }

  # reconcile fluorophores
  fluor.to.match <- table.fluors[ !grepl( "^AF$|negative", table.fluors, ignore.case = TRUE ) ]
  if ( !all( fluor.to.match %in% fluorophores ) ) {
    matching.fluors <- fluor.to.match %in% fluorophores
    if ( !any( matching.fluors ) )
      stop( "No matching fluorophores between `spectra` and the control file.",
            call. = FALSE )
    if ( !all( matching.fluors ) )
      warning(
        sprintf(
          "Some fluorophores in the control file are absent from `spectra`: %s.",
          paste( fluor.to.match[ !matching.fluors ], collapse = ", " )
        ),
        call. = FALSE
      )
    table.fluors <- fluor.to.match[ matching.fluors ]
  } else {
    table.fluors <- fluor.to.match
  }

  list( spectra = spectra, spectral.channel = spectral.channel,
        scatter.channel = scatter.channel, table.fluors = table.fluors,
        universal.negative = universal.negative, flow.channel = flow.channel,
        flow.file.name = flow.file.name, control.type = control.type,
        unstained.file = unstained.file )
}


#' Thresholds and negatives of the spread and variant steps.
#'
#' Raw positivity thresholds of the unstained cells (99.5th percentile per
#' detector), their AF spectra, the cell controls' universal negatives read
#' once with their AF principal directions, and the unmixed thresholds (99.5th
#' and 0.5th percentiles of the unstained cells unmixed with per-cell AF).
#' Shared by `get.spectral.variants()` and `get.spillover.spread()`. The
#' unstained cells and universal negatives are read in `gating` (from
#' `.event.gating()`; `NULL` reads every event).
#'
#' @return A list: `raw.thresholds`, `af.spectra`, `neg.cache`,
#'   `af.pcs.list`, `threads` (resolved), `unmixed.thresholds`,
#'   `neg.thresholds`.
#'
#' @noRd
.spread.setup <- function( unstained.file, asp, spectra, fluorophores,
                           spectral.channel, scatter.channel, control.dir,
                           control.type, universal.negative, use.unmixed,
                           parallel, threads, verbose, gating = NULL ) {

  if ( verbose )
    message( paste0( "\033[32m", "Measuring background in unstained samples", "\033[0m" ) )

  unstained <- .read.gated.events( unstained.file, spectral.channel, gating, asp )

  if ( nrow( unstained ) > asp$gate.downsample.n.cells ) {
    set.seed( asp$bird.seed )
    unstained.idx <- sample( nrow( unstained ), asp$gate.downsample.n.cells )
    unstained     <- unstained[ unstained.idx, , drop = FALSE ]
  }

  raw.thresholds <- apply( unstained, 2, function( col )
    stats::quantile( col, 0.995 ) )

  # get AF spectra in place
  af.spectra <- get.af.spectra(
    unstained.file,
    asp,
    spectra,
    som.dim = 10,
    figures = FALSE,
    save = FALSE,
    use.unmixed = use.unmixed,
    refine = FALSE,
    parallel = parallel,
    threads = threads
  )

  # derive per-file AF PCs for all unique unstained cell files used as negatives
  cell.fluors <- names( control.type )[ control.type == "cells" ]
  univ.neg.files <- unique( universal.negative[
    names( universal.negative ) %in% cell.fluors &
      universal.negative != "FALSE" &
      !is.na( universal.negative ) &
      grepl( "\\.fcs$", universal.negative, ignore.case = TRUE )
  ] )

  # read each unique universal-negative file once
  neg.cache <- lapply( univ.neg.files, function( fn ) {
    dat <- .read.gated.events(
      file.path( control.dir, fn ), union( spectral.channel, scatter.channel ), gating, asp )
    list(
      spectral = dat[ , spectral.channel, drop = FALSE ],
      scatter  = dat[ , scatter.channel,  drop = FALSE ]
    )
  } )
  names( neg.cache ) <- univ.neg.files

  af.pcs.list <- lapply( neg.cache, function( nc ) {
    dat <- nc$spectral
    if ( nrow( dat ) > asp$gate.downsample.n.cells ) {
      set.seed( asp$bird.seed )
      dat <- dat[ sample( nrow( dat ), asp$gate.downsample.n.cells ), , drop = FALSE ]
    }
    sv <- svd( dat, nu = 0, nv = 4 )
    t( sv$v )
  } )
  names( af.pcs.list ) <- univ.neg.files

  # Parallel setup
  threads <- if ( isTRUE( parallel ) ) {
    if ( is.null( threads ) ) 0L else as.integer( threads )
  } else {
    1L
  }

  # find the likely positivity thresholds for determining what needs
  # refinement. Skipped when `use.unmixed = FALSE`.
  if ( use.unmixed ) {

    unstained.unmixed <- if (
      requireNamespace( "AutoSpectralRcpp", quietly = TRUE ) &&
      "unmix.autospectral.rcpp" %in% ls( getNamespace( "AutoSpectralRcpp" ) )
    ) {
      AutoSpectralRcpp::unmix.autospectral.rcpp(
        raw.data = unstained,
        spectra = spectra,
        af.spectra = af.spectra,
        verbose = FALSE,
        parallel = TRUE,
        threads = threads
      )
    } else {
      unmix.autospectral(
        raw.data = unstained,
        spectra = spectra,
        af.spectra = af.spectra,
        asp = asp,
        verbose = FALSE,
        parallel = TRUE,
        threads = threads
      )
    }

    unmixed.thresholds <- apply(
      unstained.unmixed[ , fluorophores, drop = FALSE ], 2, function( col )
        stats::quantile( col, 0.995 )
    )

    neg.thresholds <- apply(
      unstained.unmixed[ , fluorophores, drop = FALSE ], 2, function( col )
        stats::quantile( col, 0.005 )
    )

  } else {

    unstained.unmixed  <- NULL
    unmixed.thresholds <- stats::setNames(
      rep( NA_real_, length( fluorophores ) ), fluorophores )
    neg.thresholds <- stats::setNames(
      rep( NA_real_, length( fluorophores ) ), fluorophores )

  }

  list( raw.thresholds = raw.thresholds, af.spectra = af.spectra,
        neg.cache = neg.cache, af.pcs.list = af.pcs.list, threads = threads,
        unmixed.thresholds = unmixed.thresholds, neg.thresholds = neg.thresholds )
}


#' Spillover spread matrix from each control's Residual Model line.
#'
#' Stacks the per-control slopes and intercepts (source x target), blanks the
#' diagonal, fills rows from fewer than `spread.min.events` events from the
#' hotspot matrix when enough trusted rows calibrate it, clips negative
#' entries to 0 and writes the CSVs (and the heatmap with `figures`). Shared
#' by `get.spectral.variants()` and `get.spillover.spread()`.
#'
#' @param slope.list,intercept.list,n.list,source.list Named lists, one entry
#'   per control (`NULL` where none was measured).
#'
#' @return A list: `spillover.spread` and `spillover.spread.intercept`
#'   (`NULL` when no control gave a line).
#'
#' @noRd
.assemble.spillover.spread <- function( slope.list, intercept.list, n.list,
                                        source.list, fluorophores, spectra,
                                        spread.min.events,
                                        spread.hotspot.fallback,
                                        spread.hotspot.min.pairs, asp, figures,
                                        verbose ) {

  spillover.spread           <- NULL
  spillover.spread.intercept <- NULL
  have.spread <- !vapply( slope.list, is.null, logical( 1 ) )

  if ( any( have.spread ) ) {

    spread.fluors <- names( slope.list )[ have.spread ]

    spillover.spread <- do.call( rbind, lapply( spread.fluors, function( a )
      slope.list[[ a ]][ fluorophores ] ) )
    dimnames( spillover.spread ) <- list( spread.fluors, fluorophores )

    spillover.spread.intercept <- do.call( rbind, lapply( spread.fluors, function( a )
      intercept.list[[ a ]][ fluorophores ] ) )
    dimnames( spillover.spread.intercept ) <- list( spread.fluors, fluorophores )

    for ( a in spread.fluors ) {
      if ( a %in% colnames( spillover.spread ) ) {
        spillover.spread[ a, a ]           <- NA_real_
        spillover.spread.intercept[ a, a ] <- NA_real_
      }
    }

    spread.n      <- stats::setNames( rep( NA_integer_, length( spread.fluors ) ), spread.fluors )
    spread.source <- stats::setNames( rep( NA_character_, length( spread.fluors ) ), spread.fluors )
    for ( a in spread.fluors ) {
      spread.n[ a ]      <- if ( is.null( n.list[[ a ]] ) ) NA_integer_ else as.integer( n.list[[ a ]] )
      spread.source[ a ] <- if ( is.null( source.list[[ a ]] ) ) NA_character_ else source.list[[ a ]]
    }

    attr( spillover.spread, "n.events" ) <- spread.n
    attr( spillover.spread, "source" )   <- spread.source

    trusted <- spread.fluors[ !is.na( spread.n ) & spread.n >= spread.min.events ]
    weak    <- setdiff( spread.fluors, trusted )

    if ( verbose )
      message( "\033[32m", sprintf(
        "Spillover spread (Residual Model) computed for %d of %d fluorophore(s); %d below spread.min.events = %d",
        length( trusted ), length( fluorophores ), length( weak ), spread.min.events ), "\033[0m" )

    # -------------------------------------------------------------------
    # Hotspot-matrix fallback for weak controls
    # -------------------------------------------------------------------
    # Calibrate a single
    # constant from the panel's own trusted rows against
    # calculate.hotspot.matrix(spectra), then use it to fill rows below
    # spread.min.events. No intercept fallback is attempted -- the hotspot
    # matrix has no calibrated baseline term, so
    # spillover.spread.intercept is left NA for any row filled this way.

    if ( spread.hotspot.fallback && length( trusted ) > 0 && length( weak ) > 0 ) {

      hotspot <- calculate.hotspot.matrix( spectra )
      hotspot <- hotspot[ rownames( spillover.spread ), colnames( spillover.spread ), drop = FALSE ]

      cal.ratio <- spillover.spread[ trusted, , drop = FALSE ] / hotspot[ trusted, , drop = FALSE ]
      cal.ratio <- cal.ratio[ is.finite( cal.ratio ) & hotspot[ trusted, , drop = FALSE ] > 1e-6 ]

      if ( length( cal.ratio ) >= spread.hotspot.min.pairs ) {

        k <- stats::median( cal.ratio )

        for ( a in weak ) {
          filled <- k * hotspot[ a, ]
          filled[ !is.finite( filled ) ] <- NA_real_
          spillover.spread[ a, ] <- filled
          if ( a %in% colnames( spillover.spread ) ) spillover.spread[ a, a ] <- NA_real_
          spread.source[ a ] <- "hotspot"
        }

        attr( spillover.spread, "source" ) <- spread.source

        if ( verbose )
          message( "\033[32m", sprintf(
            "Filled %d weak control(s) from the hotspot matrix (calibration k = %.3g from %d trusted pair(s)): %s",
            length( weak ), k, length( cal.ratio ), paste( weak, collapse = ", " ) ), "\033[0m" )

      } else if ( verbose ) {
        message( "\033[32m", "Too few trusted pairs to calibrate a hotspot-matrix fallback; ",
                 "weak control(s) left blank: ", paste( weak, collapse = ", " ), "\033[0m" )
      }
    }

    # A source's own on-channel signal cannot suppress variance elsewhere on
    # average; the true slope and intercept are both >= 0. Small negative
    # entries are Huber-fit noise around zero, not real values -- clip them
    # rather than carry them into downstream thresholds and weighting.
    spillover.spread[ !is.na( spillover.spread ) & spillover.spread < 0 ] <- 0
    spillover.spread.intercept[
      !is.na( spillover.spread.intercept ) & spillover.spread.intercept < 0 ] <- 0
    # use the unit-normalized spillover spread for visualization
    ssm <- .spread.display.matrix( spillover.spread )
    # save the data as CSV; asp from get.autospectral.param( figures = FALSE )
    # carries no folder, so fall back to the standard name
    if ( is.null( asp$figure.similarity.heatmap.dir ) )
      asp$figure.similarity.heatmap.dir <- "figure_similarity_heatmap"
    if ( !dir.exists( asp$figure.similarity.heatmap.dir ) )
      dir.create( asp$figure.similarity.heatmap.dir )

    utils::write.csv(
      ssm,
      file = file.path(
        asp$figure.similarity.heatmap.dir,
        paste0( "Normalized_", asp$spillover.spread.file.name, ".csv" )
      )
    )
    utils::write.csv(
      spillover.spread,
      file = file.path(
        asp$figure.similarity.heatmap.dir,
        paste0( asp$spillover.spread.file.name, ".csv" )
      )
    )

    if ( figures ) {

      tryCatch(
        expr = {
          spectral.heatmap(
            spectra       = ssm,
            title         = asp$spillover.spread.file.name,
            plot.dir      = asp$figure.similarity.heatmap.dir,
            legend.label  = "Normalized Spillover Spread",
            color.palette = "magma"
          )
        },
        error = function( e ) {
          warning( "Spillover spread heatmap failed: ", conditionMessage( e ),
                   call. = FALSE )
        }
      )
    }
  }

  list( spillover.spread = spillover.spread,
        spillover.spread.intercept = spillover.spread.intercept )
}


# The spillover spread matrix as drawn: each row scaled to unit length over
# its off-diagonal entries (an NA diagonal would otherwise make every row's
# length NA), the diagonal and other missing entries left NA.
.spread.display.matrix <- function( spillover.spread ) {
  m <- as.matrix( spillover.spread )
  filled <- m
  filled[ is.na( filled ) ] <- 0
  out <- l2.normalize.spectra( filled )
  out[ is.na( m ) ] <- NA_real_
  out
}
