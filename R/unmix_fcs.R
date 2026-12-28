# unmix_fcs.r

#' @title Unmix FCS Data
#'
#' @description
#' This function performs spectral unmixing on FCS data using various methods.
#'
#' **The noise pipeline** (`method = "AutoSpectral"`, `pipeline = "noise"`)
#' unmixes with the parts held in an `autospectral.model` (see
#' `autospectral.model()`): each cell's own AF spectrum with the
#' positivity-weighted choice and the noise-aware AF abundance, then
#' noise-weighted unmixing with the positivity prior (`unmix.m2pg()`), with
#' the AF shape bend and, on request, the spectral variant terms. In plain
#' terms: every detector counts according to how noisy it is expected to be
#' for that cell, and AF is judged without letting real staining be taken
#' for AF.
#'
#' How each file is unmixed is decided as Honeychrome decides it:
#' \itemize{
#'   \item cells or beads: `particle`, else the model's sample table
#'     (`set.model.samples()`), else the file name (a name containing "bead"
#'     and not "cells" is a bead sample);
#'   \item AF profile: `af.profile` (`NA` for no AF), else the sample table,
#'     else none for bead samples, else the model's only profile. With
#'     several profiles and none named, the file is `"auto"` and the call
#'     stops, naming it: the profile is not chosen automatically;
#'   \item AF prior: the model's current prior for the file
#'     (`set.model.af.priors()`), fitted from a random subsample of the file
#'     when missing or stale (it is not kept; `unmix.folder()` keeps them),
#'     else the prior of the AF profile's unstained sample;
#'   \item samples without AF (bead samples, or `af.profile = NA`): M2pg
#'     without AF, with the negative variances of the noise fit's unstained
#'     cells or bead negatives;
#'   \item data clamped at zero (detected by `estimate.noise.model()`): the
#'     noise fit's weights for clamped data (`noise.weights = "auto"`).
#' }
#'
#' The unmixed file records the method in `UNMIXINGMETHOD` (Honeychrome's
#' labels), the pipeline in `AUTOSPECTRALPIPELINE` and, for the noise
#' pipeline, what decided the values in `UNMIXINGSETTINGS` (particle, AF
#' profile and prior, weights, settled spread, AF shape bend, variant terms,
#' spectra fingerprint).
#'
#' Without `model`, a call left on the default pipeline (`"noise"`) falls
#' back to `"joint"` with a warning; asking for `pipeline = "noise"`
#' explicitly without a model stops.
#'
#' @importFrom lifecycle deprecate_warn
#' @importFrom parallelly availableCores
#'
#' @param fcs.file A character string specifying the path to the FCS file.
#' @param spectra A matrix containing the spectral data. Fluorophores in rows,
#'   detectors in columns. Optional with `pipeline = "noise"`, which takes the
#'   model's spectra; when given, it must be the model's.
#' @param asp The AutoSpectral parameter list. Prepare using
#'   `get.autospectral.param`.
#' @param flow.control A list containing flow cytometry control parameters,
#'   used to check voltages against the controls and to name the markers in
#'   the written file. Optional; default `NULL` skips the voltage check and,
#'   with `pipeline = "noise"`, names the markers from the model's `markers`
#'   (the control file's `marker` column, set by `run.autospectral()` and
#'   `prepare.unmixing()`).
#' @param method A character string specifying the unmixing method to use. The
#'   default as of version 1.0.0 is now `AutoSpectral` to avoid confusion. To use
#'   AutoSpectral unmixing, you must provide at least `af.spectra` to perform
#'   autofluorescence extraction (on a per-cell basis). To also optimize
#'   fluorophore spectra, provide `spectra.variants`. To perform other types of
#'   unmixing, select from the options: `OLS`, `WLS`, `Poisson` or `FastPoisson`.
#'   `FastPoisson` requires installation of `AutoSpectralRcpp`.
#' @param weighted Logical, whether to use ordinary or weighted least squares
#'   unmixing as the base algorithm in AutoSpectral legacy pipeline unmixing.
#'   Default is `FALSE` and will use OLS.
#' @param weights Optional numeric vector of weights (one per fluorescent
#'   detector). Default is `NULL`, in which case weighting will be done by
#'   channel means (Poisson variance). Only used for `WLS`.
#' @param af.spectra Spectral signatures of autofluorescences, normalized
#'   between 0 and 1, with fluorophores in rows and detectors in columns. Prepare
#'   using `get.af.spectra`. Required for `AutoSpectral` unmixing. Default is
#'   `NULL` and will thus provoke failure if no spectra are provided and
#'   `AutoSpectral` is selected.
#' @param spectra.variants Named list (names are fluorophores) carrying matrices
#'   of spectral signature variations for each fluorophore. Prepare using
#'   `get.spectral.variants`. Default is `NULL`. Used for
#'   AutoSpectral unmixing. Required for per-cell fluorophore optimization.
#' @param output.dir A character string specifying the directory to save the
#'   unmixed FCS file. Default is `NULL`, which will use `./AutoSpectral_unmixed`.
#' @param file.suffix A character string to append to the output file name.
#'   Default is `NULL`.
#' @param include.raw A logical value indicating whether to include raw
#'   expression data in the written FCS file. Default is `FALSE` to provide smaller
#'   output files.
#' @param include.imaging A logical value indicating whether to include imaging
#'   parameters in the written FCS file. Default is `TRUE`.
#' @param use.dist0 Legacy pipeline argument. Logical, controls whether the
#'   selection of the optimal AF signature for each cell is determined by the
#'   minimization of potential AF spillover into the fluorophore channels
#'   (`use.dist0` = `TRUE`) or by which unmixing minimizes the per-cell residual
#'   (`use.dist0` = `FALSE`). Default is `TRUE`. Used for legacy AutoSpectral
#'   unmixing.
#' @param divergence.threshold Numeric. Used for `FastPoisson` only.
#'   Threshold to trigger reversion towards WLS unmixing when Poisson result
#'   diverges for a given point. To be deprecated.
#' @param divergence.handling String. How to handle divergent cells from Poisson
#'   IRLS. Options are `NonNeg` (non-negativity will be enforced), `WLS` (revert
#'   to WLS initial unmix) or `Balance` (WLS and NonNeg will be averaged).
#'   Default is `Balance`. To be deprecated.
#' @param balance.weight Numeric. Weighting to average non-convergent cells.
#'   Used for `Balance` option under `divergence.handling`. Default is `0.5`.
#'   To be deprecated.
#' @param speed Selector for the precision-speed trade-off in AutoSpectral per-cell
#'   fluorophore optimization. Options are `fast`, `medium` and `slow`, with the
#'   default being `fast`. As of version 1.0.0, the backend for how this works
#'   has changed. Spectral variants and AF signatures are now pre-screened per cell
#'   to identify likely candidates, so brute force testing of all variants is no
#'   longer required. So, `speed` controls the number of variants to be tested per
#'   cell, with `fast` testing a single variant, `medium` testing 3 variants, and
#'   `slow` testing 10 variants. While this is now implemented in pure R in
#'   `AutoSpectral`, installation of `AutoSpectralRcpp` is strongly encouraged for
#'   faster processing.
#' @param parallel Logical, default is `TRUE`, which enables parallel processing
#'   for per-cell unmixing methods.
#' @param threads Numeric, defaults to a single thread for sequential processing
#'   (`parallel=FALSE`) or all available cores if `parallel=TRUE`.
#' @param verbose Logical, controls messaging. Default is `TRUE`. Set to `FALSE`
#'   to have it shut up.
#' @param n.variants Numeric, used for legacy AutoSpectral pipeline unmixing.
#'   Number of variants to test per cell. Allows explicit control over the
#'   number used, as opposed to `speed`, which selects from pre-defined choices.
#'   Providing a numeric value to `n.variants` will override `speed`, allowing
#'   up to `n.variants` (or the max available) variants to be tested. The default
#'   is `NULL`, in which case `n.variants` will be ignored.
#' @param chunk.size Numeric, number of events to use per chunk of unmixing. Used
#'   to manage memory when processing large FCS files: each chunk is unmixed and
#'   written to the output file before the next is read, so memory use follows
#'   the chunk, not the file. Default `NULL`: 250,000 events for
#'   `pipeline = "noise"` (about 1.3 GB for 47 fluorophores on 64 detectors),
#'   otherwise `2e6`. The result does not depend on the chunk size, except for
#'   a noise-pipeline cell file without an AF prior, whose AF-choice weights
#'   come from each chunk.
#' @param pipeline Character, one of `"noise"` (default), `"joint"` or
#'   `"legacy"`. `"noise"` is the noise-model unmixing described above and
#'   needs `model`; without one, a call left on the default falls back to
#'   `"joint"` with a warning. `"joint"` uses the covariance-weighted joint
#'   per-cell pipeline of AutoSpectral 1.6.0 to 1.9.x; `"legacy"` reproduces
#'   the behaviour of AutoSpectral prior to version 1.6.0; both are passed to
#'   `unmix.autospectral.rcpp()`.
#' @param n.passes Integer, default `1L`. Number of joint optimisation passes
#'   per cell. Only used when `pipeline = "joint"`. Set higher for some
#'   improvement in unmixing with high spillover datasets.
#' @param n.af.passes Integer, default `1L`. Number of autofluorescence
#'   extraction passes per cell. Only used when `pipeline = "joint"`. Passed
#'   to `unmix.autospectral.rcpp()`.
#' @param cell.weight Logical, default `FALSE`. Applies per-cell detector
#'   weighting to the joint unmixing solve. Only used when
#'   `pipeline = "joint"`. Passed to `unmix.autospectral.rcpp()`.
#' @param noise.floor Numeric, default `125`. Lower clamp on the denominator
#'   of the per-cell detector weights when `cell.weight = TRUE` and
#'   `pipeline = "joint"` (passed to `unmix.autospectral.rcpp()`), and on the
#'   IRLS weight denominator when `method = "FastPoisson"` (passed to
#'   `AutoSpectralRcpp::unmix.poisson.fast()`).
#' @param alpha Numeric, default `0.5`. Weighting for balancing residual and
#'   covariance spillover minimization. Only used when `pipeline = "joint"`.
#'   Passed to `unmix.autospectral.rcpp()`.
#' @param collinear.threshold Numeric, default `0.5`. Cosine similarity value
#'   to trigger conflict assessment for collinear fluorophore variants. Only
#'   used when `pipeline = "joint"`. Passed to `unmix.autospectral.rcpp()`.
#' @param joint.pair.resolution Logical, default `TRUE`. Whether to perform
#'   conflict-resolution for collinear fluorophore pairs. Only used when
#'   `pipeline = "joint"`. Passed to `unmix.autospectral.rcpp()`.
#' @param refine.af.quantile Numeric, default `0.5`. Fraction of cells taken
#'   forward for additional AF passes (see `n.af.passes`). Only used when
#'   `pipeline = "joint"`. Passed to `unmix.autospectral.rcpp()`.
#' @param estimate.time Logical, default `TRUE`. Before unmixing the first
#'   chunk, times a small probe drawn from that chunk's already-loaded data
#'   and messages a rough total-time estimate. Only runs for methods slow
#'   enough to warrant it (`Poisson`, `FastPoisson`, or `AutoSpectral` with
#'   `spectra.variants` supplied), and only when the file is bigger than
#'   `estimate.sample.events`; a no-op otherwise. Requires `verbose = TRUE`
#'   to have any effect, since the estimate is only printed. See
#'   `?estimate.unmix.time` for the same check usable standalone, ahead of
#'   a run.
#' @param estimate.sample.events Numeric, default `5000`. Number of events
#'   used for the `estimate.time` probe. Only relevant when `estimate.time
#'   = TRUE` and the method qualifies; see `estimate.time`.
#' @param model An `autospectral.model` (see `autospectral.model()`) holding
#'   at least the noise model and the spillover spread, and the AF profiles
#'   for AF. Required by `pipeline = "noise"`; not used otherwise.
#' @param af.profile Character, `pipeline = "noise"` only: the AF profile the
#'   file is unmixed with, several combined into one library (separated by
#'   `";"`), or `NA` for no AF. Default `NULL`: from the model (see above).
#' @param particle `"cells"` or `"beads"`, `pipeline = "noise"` only.
#'   Default `NULL`: from the model's sample table or the file name.
#' @param prior.lambda Numeric, `pipeline = "noise"` only: strength of the
#'   positivity prior. Default `1`; `0` gives plain noise-weighted least
#'   squares.
#' @param af.shape.bend Logical, `pipeline = "noise"` only: use the model's AF
#'   shape bend on high-AF events. Default `TRUE`; no effect without a bend
#'   in the model.
#' @param use.variants Logical, `pipeline = "noise"` only: use the model's
#'   spectral variant terms (`set.model.variant.terms()`). Default `FALSE`.
#'   With `TRUE`, they are used for each file the model has current terms
#'   for and whose AF is fixed before the fluorophores are fitted; files
#'   without them (no terms learnt, data clamped at zero) are unmixed
#'   without them, silently.
#'   The discrete variants of `spectra.variants` are for `"joint"` and
#'   `"legacy"`.
#' @param noise.weights `pipeline = "noise"` only: `"auto"` (default) uses the
#'   weights for clamped data when the noise fit found the data clamped at
#'   zero and the noise model otherwise; `"noise.model"` or `"clamped"`
#'   choose.
#' @param use.corrections Logical, `pipeline = "noise"` only: when the model
#'   holds spectral corrections (`set.model.corrections()`) for the file's
#'   correction group, unmix it with the group's active corrected rows in
#'   place of the base rows. Default `TRUE`.
#' @param ... Ignored. Used to catch deprecated arguments.
#'
#' @return Invisibly, the path of the unmixed FCS file written.
#'
#' @export

unmix.fcs <- function(
    fcs.file,
    spectra = NULL,
    asp,
    flow.control = NULL,
    method = c("AutoSpectral", "OLS", "WLS", "Poisson", "FastPoisson"),
    weighted = FALSE,
    weights = NULL,
    af.spectra = NULL,
    spectra.variants = NULL,
    output.dir = NULL,
    file.suffix = NULL,
    include.raw = FALSE,
    include.imaging = TRUE,
    use.dist0 = TRUE,
    divergence.threshold = 1e4,
    divergence.handling = "Balance",
    balance.weight = 0.5,
    speed = c("fast", "medium", "slow"),
    parallel = TRUE,
    threads = if ( parallel ) 0 else 1,
    verbose = TRUE,
    n.variants = NULL,
    chunk.size = NULL,
    pipeline  = c( "noise", "joint", "legacy" ),
    n.passes  = 1L,
    n.af.passes            = 1L,
    cell.weight            = if (asp$cytometer == "ID7000") TRUE else FALSE,
    noise.floor            = 125,
    alpha                  = 0.5,
    collinear.threshold    = 0.5,
    joint.pair.resolution  = TRUE,
    refine.af.quantile     = 0.5,
    estimate.time           = TRUE,
    estimate.sample.events  = 5000,
    model                  = NULL,
    af.profile             = NULL,
    particle               = NULL,
    prior.lambda           = 1,
    af.shape.bend          = TRUE,
    use.variants           = FALSE,
    noise.weights          = c( "auto", "noise.model", "clamped" ),
    use.corrections        = TRUE,
    ...
) {

  if ( .begin.model.checks() ) on.exit( .end.model.checks(), add = TRUE )

  # warn regarding deprecated arguments
  dots <- list( ... )

  if ( !is.null( dots$calculate.error ) ) {
    lifecycle::deprecate_warn(
      "0.9.1",
      "unmix.fcs(calculate.error)",
      details = "The 'calculate.error' argument is no longer used."
    )
    dots$calculate.error <- NULL
  }

  # check for other odd stuff being passed
  if ( length( dots ) > 0 ) {
    stop(
      paste(
        "Unknown arguments detected:",
        paste( names( dots ), collapse = ", " )
      )
    )
  }

  # the noise pipeline can take its spectra from the model
  if ( is.null( spectra ) ) {
    if ( is.null( model ) ) stop( "`spectra` must be provided.", call. = FALSE )
    .check.model.class( model )
    spectra <- model$spectra
  }

  # spectral reference matrix must contain exactly one row per fluorophore
  # before any unmixing method runs
  check.spectra.duplicates( spectra )

  # handle deprecated "Automatic" method
  if ( identical( method, "Automatic" ) ) {
    lifecycle::deprecate_warn(
      "1.5.5",
      "unmix.fcs(method = 'Automatic')",
      details = paste(
        "Please specify the method explicitly.",
        "Use `method = 'AutoSpectral'` (with `af.spectra`),",
        "`method = 'WLS'` for ID7000/A8/S8, or `method = 'OLS'` otherwise."
      )
    )
    if ( !is.null( af.spectra ) ) {
      method <- "AutoSpectral"
      if ( asp$cytometer %in% c( "FACSDiscover S8", "FACSDiscover A8", "FACSDiscover", "ID7000" ) )
        weighted <- TRUE
    } else if ( asp$cytometer %in% c( "FACSDiscover S8", "FACSDiscover A8", "FACSDiscover", "ID7000" ) ) {
      method <- "WLS"
    } else {
      method <- "OLS"
    }
  }

  method <- match.arg( method )
  pipeline.arg <- match.arg( pipeline )
  noise.weights <- match.arg( noise.weights )

  # the noise pipeline needs a model: an explicit request without one stops,
  # a call left on the default falls back to the joint pipeline
  if ( method == "AutoSpectral" && pipeline.arg == "noise" && is.null( model ) ) {
    if ( !missing( pipeline ) )
      stop( "pipeline = \"noise\" needs `model`, an autospectral.model holding the noise model and the ",
            "spillover spread. See ?autospectral.model.", call. = FALSE )
    warning( "No `model` given, so the noise pipeline cannot run; using pipeline = \"joint\". ",
             "Give `model` (see ?autospectral.model), or pipeline = \"joint\" to keep this behaviour.",
             call. = FALSE )
    pipeline.arg <- "joint"
  }
  use.noise <- method == "AutoSpectral" && pipeline.arg == "noise"
  if ( !is.null( model ) && !use.noise )
    warning( "`model` is used only by method = \"AutoSpectral\" with pipeline = \"noise\"; it is ignored.",
             call. = FALSE )

  if ( verbose ) {
    message(
      "\033[32m", switch(
        method,
        "OLS"          = "Unmixing method: OLS (ordinary least squares).",
        "WLS"          = "Unmixing method: WLS (weighted least squares).",
        "Poisson"      = "Unmixing method: Poisson (IRLS).",
        "FastPoisson"  = "Unmixing method: FastPoisson (IRLS, AutoSpectralRcpp).",
        "AutoSpectral" = paste0( "Unmixing method: AutoSpectral, pipeline ", pipeline.arg, "." )
      ), "\033[0m"
    )
  }

  # checks on the model for the noise pipeline
  use.rcpp <- FALSE
  if ( use.noise ) {
    if ( !is.null( af.spectra ) )
      warning( "`af.spectra` is not used by pipeline = \"noise\": the AF profiles come from `model`.",
               call. = FALSE )
    if ( !is.null( spectra.variants ) )
      warning( "`spectra.variants` (discrete variants) is used by pipeline = \"joint\" and \"legacy\" only; ",
               "the noise pipeline uses the model's variant terms with `use.variants = TRUE`.", call. = FALSE )
    .noise.pipeline.check( model, spectra )
    # a file of a correction group is unmixed with the group's corrected rows
    correction.group <- if ( isTRUE( use.corrections ) ) .correction.group.of( model, fcs.file ) else NA_character_
    if ( !is.na( correction.group ) ) {
      model <- .corrected.model( model, correction.group )
      if ( verbose ) message( "\033[32m", "Spectral corrections of group ", correction.group, " applied.", "\033[0m" )
    }
    spectra <- model$spectra
    use.rcpp <- .noise.rcpp.available( verbose )
  }

  # include checks on inputs if AutoSpectral unmixing has been selected
  if ( method == "AutoSpectral" && !use.noise ) {
    # check for af.spectra, stop if not
    if ( is.null( af.spectra ) ) {
      stop(
        "For AutoSpectral unmixing, `af.spectra` must be provided.
        See `?get.af.spectra()`.",
        call. = FALSE
      )
    }
    # check that af.spectra is a matrix and has rows
    if ( !is.matrix( af.spectra ) || nrow( af.spectra ) < 2 ) {
      stop(
        "For AutoSpectral unmixing, multiple AF in `af.spectra` must be provided
        in a matrix. See `?get.af.spectra`.",
        call. = FALSE
      )
    }
    # check for variants, warn if not provided
    if ( is.null( spectra.variants ) ) {
      message(
        "\033[32m", paste(
          "For AutoSpectral unmixing, providing fluorophore variation with",
          "`spectra.variants` may give better results. See `?get.spectral.variants`."
        ), "\033[0m"
      )
    }
    # check for AutoSpectralRcpp
    if ( requireNamespace( "AutoSpectralRcpp", quietly = TRUE ) ) {
      # require 1.0.0 or higher if installed for compatibility
      if ( utils::packageVersion( "AutoSpectralRcpp" ) < package_version( "1.0.0" ) ) {
        stop(
          "Package `AutoSpectralRcpp` >= 1.0.0 is required for this method.
          Please update the package.",
          call. = FALSE
        )
      }
      # the joint pipeline requires a newer AutoSpectralRcpp than the base
      # 1.0.0 check above; older installs only export the legacy C++ pipeline
      # and will error (or silently mis-dispatch) if asked for `pipeline = "joint"`
      if ( pipeline.arg == "joint" &&
           utils::packageVersion( "AutoSpectralRcpp" ) < package_version( "1.1.0" ) ) {
        stop(
          "The joint AutoSpectral pipeline (`pipeline = \"joint\"`) requires ",
          "`AutoSpectralRcpp` >= 1.1.0, but version ",
          utils::packageVersion( "AutoSpectralRcpp" ), " is installed.\n",
          "Please update AutoSpectralRcpp:\n",
          "  pak::pak(\"DrCytometer/AutoSpectralRcpp\")\n",
          "Alternatively, call with `pipeline = \"legacy\"` to use the currently installed version.",
          call. = FALSE
        )
      }
    } else {
      # warn if not available (default to R processing)
      warning(
        "Package `AutoSpectralRcpp` not found. Please install it for faster processing.",
        call. = FALSE
      )
    }

    # set number of variants to test (by `speed` if `n.variants` is not provided)
    if ( is.null( n.variants ) ) {
      n.variants <- switch( match.arg( speed ), "fast" = 1L, "medium" = 3L, "slow" = 10L )
    }

    # remove any existing "AF" parameter in spectra
    if ( "AF" %in% rownames( spectra ) )
      spectra <- spectra[ rownames( spectra ) != "AF", , drop = FALSE ]
  }

  # condition number QC on mixing matrix
  condition.number <- calculate.condition.number( spectra )

  condition.limit <- max( nrow( spectra ), .CONDITION.NUMBER.WARNING.MIN )
  if ( condition.number > condition.limit ) {
    warning(
      sprintf(
        paste(
          "Mixing matrix (spectra) condition number (%.2f) exceeds %d (the number",
          "of fluorophores, or %d for smaller panels). This indicates a poorly",
          "conditioned spectral panel and may result in inaccurate unmixing. Check",
          "for high similarity/collinearity between fluorophore spectra."
        ),
        condition.number, condition.limit, .CONDITION.NUMBER.WARNING.MIN
      ),
      call. = FALSE
    )
  }

  # create output folder if it doesn't exist
  if ( is.null( output.dir ) ) output.dir <- asp$unmixed.fcs.dir
  if ( !dir.exists( output.dir ) ) dir.create( output.dir )

  # import FCS
  if ( verbose ) message( "\033[32m", "Reading FCS file: ", fcs.file, "\033[0m" )
  import.meta <- readFCS( fcs.file, return.keywords = TRUE, start.row = 1, end.row = 1 )
  fcs.keywords <- import.meta$keywords
  total.events <- as.numeric( fcs.keywords[[ "$TOT" ]] )
  original.param <- colnames( import.meta$data )

  # check that the sample was acquired on the same instrument as the controls
  for ( id in list( c( "cytometer.model", "$CYT", "model" ),
                    c( "cytometer.serial", "$CYTSN", "serial number" ) ) ) {
    ref.id  <- flow.control[[ id[ 1 ] ]]
    curr.id <- fcs.keywords[[ id[ 2 ] ]]
    if ( !is.null( ref.id ) && !is.na( ref.id ) && !is.null( curr.id ) &&
         !identical( trimws( as.character( ref.id ) ), trimws( as.character( curr.id ) ) ) ) {
      warning( sprintf(
        "Instrument %s differs from the single-stained controls! Controls: %s, Current: %s. Unmixing may be inaccurate.",
        id[ 3 ], ref.id, curr.id
      ),
      call. = FALSE )
    }
  }

  # check for voltage/gain settings consistency with single-stained controls;
  # differences within asp$voltage.tolerance are daily QC drift and accepted
  if ( !is.null( flow.control$voltages ) && !all( is.na( flow.control$voltages ) ) ) {
    # map current file keyword keys ($PnN) to channel names
    all.keys <- names( fcs.keywords )
    p.name.keys <- grep( "^\\$P\\d+N$", all.keys, value = TRUE )
    p.names <- vapply( p.name.keys, function( k ) fcs.keywords[[ k ]], character( 1 ) )

    # determine which keyword suffix applies
    pnv.id <- .spectral.voltage.suffix( asp, fcs.keywords )
    any.voltage.mismatch <- FALSE

    # check against each spectral voltage stored in flow.control
    for ( ch.name in names( flow.control$voltages ) ) {

      # find which $PnN key matches this channel name in the current file
      matching.key <- names( p.names )[ p.names == ch.name ]

      if ( length( matching.key ) > 0 ) {

        if ( is.na( pnv.id ) ) next  # no usable keyword for this file/cytometer

        # convert the name key (e.g., $P10N) to voltage/gain key (e.g., $P10V)
        v.key <- gsub( "N$", pnv.id, matching.key )
        current.v <- fcs.keywords[[ v.key ]]
        ref.v <- flow.control$voltages[[ ch.name ]]

        if ( is.null( current.v ) ) current.v <- NA_character_
        comparison <- .voltage.mismatch( ref.v, current.v, asp )

        if ( comparison$mismatch ) {
          any.voltage.mismatch <- TRUE
          warning( sprintf(
            "Voltage/gain mismatch for channel %s beyond the %g%% tolerance! Controls: %s, Current: %s (%s). Unmixing may be inaccurate.",
            ch.name, 100 * .voltage.tolerance( asp ), ref.v, current.v,
            if ( is.na( comparison$percent.change ) ) "not comparable"
            else sprintf( "%+.1f%%", comparison$percent.change )
          ),
          call. = FALSE )
        }
      } else {
        # if the channel name isn't found at all, that's a much bigger problem
        stop( paste( "Spectral channel", ch.name, "not found in target FCS file." ),
              call. = FALSE )
      }
    }

    if ( any.voltage.mismatch ) {
      warning(
        "If the unmixing of this file looks wrong, spectral correction ",
        "(`fix.my.unmix()`, applied with `set.model.corrections()`) can refine ",
        "the spectra from the samples themselves.",
        call. = FALSE
      )
    }
  }

  # determine original file name, preferring the name on disk over a stale
  # $FIL keyword if the file has been renamed since acquisition
  file.name <- resolve.file.name( fcs.file, fcs.keywords$`$FIL`, verbose = verbose )
  if ( !grepl( "\\.fcs$", file.name, ignore.case = TRUE ) )  file.name <- paste0( file.name, ".fcs" )

  # deal with manufacturer peculiarities in writing FCS files
  if ( asp$cytometer %in% c( "ID7000", "Mosaic" ) ) {
    file.name <- sub(
      "([ _])Raw(\\.fcs$|[ _]|$)",
      paste0("\\1", method, "\\2"),
      file.name,
      ignore.case = TRUE
    )
  } else if ( grepl( "Discover", asp$cytometer ) ) {
    #file.name <- fcs.keywords$FILENAME
    #file.name <- sub( ".*\\/", "", file.name )
    file.name <- sub( ".fcs", paste0( " ", method, ".fcs" ), file.name )
  } else {
    file.name <- sub( ".fcs", paste0( " ", method, ".fcs" ), file.name )
  }

  if ( !is.null( file.suffix ) )
    file.name <- sub( ".fcs", paste0( " ", file.suffix, ".fcs" ), file.name )

  # extract spectral data
  spectral.channel <- colnames( spectra )

  # select the parameters to carry through unchanged: time, scatter and
  # (optionally) imaging and raw detector data. Any parameter that is
  # neither one of these nor a detector used in unmixing -- most notably
  # the instrument's own unmixed fluorophore parameters, which some
  # cytometers (e.g. the BD FACSDiscover family, FACSymphony A5 SE) write
  # into the same "raw" FCS file -- is dropped rather than carried through.
  other.channels <- .select.retained.channels(
    original.param   = original.param,
    spectral.channel = spectral.channel,
    asp              = asp,
    include.raw      = include.raw,
    include.imaging  = include.imaging,
    verbose          = verbose
  )

  # set multithreading
  if ( is.null( threads ) ) threads <- asp$worker.process.n
  if ( parallel & threads == 0 ) threads <- parallelly::availableCores()

  # how this file is unmixed by the noise pipeline, and the SSC channel its
  # AF prior reads
  sample <- NULL
  read.channels <- c( spectral.channel, other.channels )
  noise.channels <- spectral.channel
  if ( use.noise ) {
    sample <- .noise.sample( model, fcs.file, asp, af.profile, particle, noise.weights, verbose )
    ssc <- sample$ssc.channel
    if ( !is.na( ssc ) && ssc %in% original.param ) {
      noise.channels <- c( spectral.channel, ssc )
      if ( !ssc %in% read.channels ) read.channels <- c( read.channels, ssc )
    }
    if ( verbose ) message( "\033[32m", .noise.sample.message( sample, af.shape.bend, use.variants, use.rcpp ), "\033[0m" )
  }

  # apply unmixing using selected method ---------------
  # how many chunks do we need?
  if ( is.null( chunk.size ) ) chunk.size <- if ( use.noise ) 2.5e5 else 2e6
  chunk.n <- ceiling( total.events / chunk.size )

  # the output file, written one chunk at a time once the first chunk gives
  # its columns; removed if the run stops before it is complete
  stream <- NULL
  stream.done <- FALSE
  on.exit( if ( !is.null( stream ) && !stream.done ) unlink( stream$path ), add = TRUE )

  # define weights if needed
  if ( !use.noise && ( weighted || method %in% c( "WLS", "Poisson", "FastPoisson" ) ) && is.null( weights ) ) {
    # Poisson-like weighting based on mean expression (variance = mean in a Poisson distribution)
    weight.sample <- readFCS(
      fcs.file,
      start.row = 1,
      end.row = min( 1e5, total.events ),
      columns = spectral.channel
    )
    # weights are inverse of signal (more signal, more noise, less reliable)
    weights <- 1 / pmax( abs( colMeans( weight.sample[ , spectral.channel ] ) ), noise.floor )
    rm( weight.sample )
  }

  # track user intention regarding WLS in AutoSpectral unmixing
  if ( isTRUE( weighted ) ) cell.weight <- TRUE

  # unmix in chunks for big files
  for ( i in 1:chunk.n ) {
    s.row <- ( (i - 1) * chunk.size ) + 1
    e.row <- min( i * chunk.size, total.events )

    if ( verbose & chunk.n > 1 )
      message( "\033[32m", sprintf( "Processing chunk %d/%d (Events %d to %d)", i, chunk.n, s.row, e.row ), "\033[0m" )

    # read in only events from this chunk, and only the columns this run
    # actually needs
    chunk.data <- readFCS(
      fcs.file,
      return.keywords = FALSE,
      start.row = s.row,
      end.row = e.row,
      columns = read.channels
    )
    chunk.spectral <- chunk.data[ , spectral.channel, drop = FALSE ]
    chunk.other <- chunk.data[ , other.channels, drop = FALSE ]

    # on the first chunk, give a quick time estimate for slow methods before
    # committing to the full run. Skipped for files too small to make
    # a separate probe worthwhile.
    if ( i == 1 && estimate.time && verbose &&
         total.events > estimate.sample.events &&
         ( if ( use.noise ) !use.rcpp else .unmix.method.is.slow( method, spectra.variants ) ) ) {

      probe <- if ( use.noise ) .probe.noise.rate(
        raw.data      = chunk.data[ , noise.channels, drop = FALSE ],
        model         = model,
        asp           = asp,
        sample        = sample,
        sample.n      = estimate.sample.events,
        prior.lambda  = prior.lambda,
        af.shape.bend = af.shape.bend,
        use.variants  = use.variants,
        use.rcpp      = use.rcpp,
        threads       = threads
      ) else .probe.unmix.rate(
        chunk.spectral         = chunk.spectral,
        spectra                = spectra,
        method                 = method,
        sample.n               = estimate.sample.events,
        af.spectra             = af.spectra,
        spectra.variants       = spectra.variants,
        use.dist0              = use.dist0,
        speed                  = speed,
        parallel               = parallel,
        threads                = threads,
        n.variants             = n.variants,
        pipeline.arg           = pipeline.arg,
        n.af.passes            = n.af.passes,
        n.passes               = n.passes,
        cell.weight            = cell.weight,
        noise.floor            = noise.floor,
        alpha                  = alpha,
        collinear.threshold    = collinear.threshold,
        joint.pair.resolution  = joint.pair.resolution,
        refine.af.quantile     = refine.af.quantile,
        asp                    = asp,
        weights                = weights,
        divergence.threshold   = divergence.threshold,
        divergence.handling    = divergence.handling,
        balance.weight         = balance.weight
      )

      message( "\033[32m", sprintf(
        "Estimated unmixing time: %s for %d events across %d chunk(s), based on a %d-event probe (%.0f events/sec). Treat as accurate to within roughly 4-5x.",
        .format.duration( total.events / probe$events.per.second ),
        total.events, chunk.n, probe$sample.n, probe$events.per.second
      ), "\033[0m" )
    }

    # unmix this chunk of data with the selected unmixing method
    unmixed.chunk <- if ( use.noise ) .unmix.noise.chunk(
      raw.data      = chunk.data[ , noise.channels, drop = FALSE ],
      model         = model,
      asp           = asp,
      sample        = sample,
      prior.lambda  = prior.lambda,
      af.shape.bend = af.shape.bend,
      use.variants  = use.variants,
      use.rcpp      = use.rcpp,
      threads       = threads
    ) else .dispatch.unmix.chunk(
      chunk.spectral         = chunk.spectral,
      spectra                = spectra,
      method                 = method,
      af.spectra             = af.spectra,
      spectra.variants       = spectra.variants,
      use.dist0              = use.dist0,
      speed                  = speed,
      parallel               = parallel,
      threads                = threads,
      n.variants             = n.variants,
      pipeline.arg           = pipeline.arg,
      n.af.passes            = n.af.passes,
      n.passes               = n.passes,
      cell.weight            = cell.weight,
      noise.floor            = noise.floor,
      alpha                  = alpha,
      collinear.threshold    = collinear.threshold,
      joint.pair.resolution  = joint.pair.resolution,
      refine.af.quantile     = refine.af.quantile,
      asp                    = asp,
      weights                = weights,
      divergence.threshold   = divergence.threshold,
      divergence.handling    = divergence.handling,
      balance.weight         = balance.weight,
      verbose                = verbose
    )

    block <- cbind( chunk.other, unmixed.chunk )

    # fix any NA values (e.g., plate location with S8)
    if ( anyNA( block ) ) block[ is.na( block ) ] <- 0

    if ( is.null( stream ) ) {
      # append "-A" to fluorophore and AF channel names
      col.names <- c( other.channels, colnames( unmixed.chunk ) )
      col.names <- ifelse( col.names %in% c( rownames( spectra ), "AF" ), paste0( col.names, "-A" ), col.names )

      # keywords: define.keywords() needs the columns, not the data; without
      # a flow.control, the noise pipeline names the markers from the model
      marker.control <- flow.control
      if ( is.null( marker.control ) && use.noise && length( model$markers ) )
        marker.control <- list( sample = names( model$markers ), antigen = unname( model$markers ) )
      new.keywords <- define.keywords(
        fcs.keywords = fcs.keywords,
        final.matrix = matrix( 0, 0, length( col.names ), dimnames = list( NULL, col.names ) ),
        spectra = spectra,
        af.spectra = if ( use.noise ) sample$af.spectra else af.spectra,
        flow.control = marker.control,
        asp = asp,
        method = if ( use.noise ) .noise.method.label( sample$weights, prior.lambda ) else method,
        file.name = file.name,
        weights = if ( use.noise ) NULL else weights,
        spectral.channel = spectral.channel,
        include.imaging = include.imaging,
        pipeline = if ( method == "AutoSpectral" ) pipeline.arg else NULL,
        settings = if ( use.noise ) .noise.settings.text( model, sample, af.shape.bend, use.variants ) else NULL,
        af.index = if ( use.noise ) sample$af.index else NULL,
        n.af.index = if ( use.noise && sample$use.af ) sample$n.af.index else NULL
      )

      if ( verbose ) message( "\033[32m", paste( "Writing:", file.name ), "\033[0m" )
      stream <- .fcs.stream.open( new.keywords, total.events, length( col.names ), file.name, output.dir )
    }
    stream <- .fcs.stream.add( stream, block )

    # cleanup memory immediately
    rm( chunk.data, chunk.spectral, chunk.other, unmixed.chunk, block )
    if (i %% 5 == 0) gc()
  }

  if ( is.null( stream ) ) stop( "No events were unmixed from ", fcs.file, ".", call. = FALSE )
  out.path <- .fcs.stream.close( stream )
  stream.done <- TRUE
  invisible( out.path )
}


# ---------------------------------------------------------------------------
# Internal: single-chunk unmixing dispatch, shared by unmix.fcs() and
# estimate.unmix.time()
# ---------------------------------------------------------------------------

.dispatch.unmix.chunk <- function(
    chunk.spectral,
    spectra,
    method,
    af.spectra             = NULL,
    spectra.variants       = NULL,
    use.dist0              = TRUE,
    speed                  = c( "fast", "medium", "slow" ),
    parallel               = TRUE,
    threads                = 1,
    n.variants             = NULL,
    pipeline.arg           = c( "joint", "legacy" ),
    n.af.passes            = 1L,
    n.passes               = 1L,
    cell.weight            = FALSE,
    noise.floor            = 125,
    alpha                  = 0.5,
    collinear.threshold    = 0.5,
    joint.pair.resolution  = TRUE,
    refine.af.quantile     = 0.5,
    asp,
    weights                = NULL,
    divergence.threshold   = 1e4,
    divergence.handling    = "Balance",
    balance.weight         = 0.5,
    verbose                = TRUE
) {
  switch(
    method,
    "OLS" = unmix.ols( chunk.spectral, spectra ),
    "WLS" = unmix.wls( chunk.spectral, spectra, weights ),
    "AutoSpectral" = {

      if ( requireNamespace( "AutoSpectralRcpp", quietly = TRUE ) ) {
        # AutoSpectralRcpp available: hand the pipeline switch off to
        # unmix.autospectral.rcpp(), which routes to the correct C++ function
        # and falls back to the appropriate pure-R function internally.
        tryCatch(
          AutoSpectralRcpp::unmix.autospectral.rcpp(
            raw.data         = chunk.spectral,
            spectra          = spectra,
            af.spectra       = af.spectra,
            spectra.variants = spectra.variants,
            use.dist0        = use.dist0,
            verbose          = verbose,
            speed            = speed,
            parallel         = parallel,
            threads          = threads,
            n.variants       = n.variants,
            pipeline         = pipeline.arg,
            n.af.passes      = n.af.passes,
            n.passes         = n.passes,
            cell.weight      = cell.weight,
            noise.floor      = noise.floor,
            alpha            = alpha,
            collinear.threshold   = collinear.threshold,
            joint.pair.resolution = joint.pair.resolution,
            refine.af.quantile    = refine.af.quantile
          ),
          error = function( e ) {
            warning(
              "AutoSpectralRcpp unmixing failed, falling back to pure-R ",
              pipeline.arg, " pipeline: ", e$message,
              call. = FALSE
            )
            if ( pipeline.arg == "joint" ) {
              unmix.autospectral.joint(
                raw.data         = chunk.spectral,
                spectra          = spectra,
                af.spectra       = af.spectra,
                asp              = asp,
                spectra.variants = spectra.variants,
                n.passes         = n.passes,
                parallel         = parallel,
                threads          = threads,
                cell.weight      = cell.weight,
                noise.floor      = noise.floor,
                alpha            = alpha,
                collinear.thresh = collinear.threshold,
                n.af.passes      = n.af.passes,
                refine.af.quantile = refine.af.quantile,
                verbose          = verbose
              )
            } else {
              unmix.autospectral(
                raw.data         = chunk.spectral,
                spectra          = spectra,
                af.spectra       = af.spectra,
                asp              = asp,
                spectra.variants = spectra.variants,
                use.dist0        = use.dist0,
                verbose          = verbose,
                speed            = speed,
                parallel         = parallel,
                threads          = threads,
                n.variants       = n.variants
              )
            }
          }
        )

      } else {
        # No AutoSpectralRcpp: dispatch to the correct pure-R function
        if ( pipeline.arg == "joint" ) {
          if ( verbose )
            message( "\033[32m", "AutoSpectralRcpp not available; using pure-R joint pipeline.", "\033[0m" )
          unmix.autospectral.joint(
            raw.data         = chunk.spectral,
            spectra          = spectra,
            af.spectra       = af.spectra,
            asp              = asp,
            spectra.variants = spectra.variants,
            n.passes         = n.passes,
            parallel         = parallel,
            threads          = threads,
            cell.weight      = cell.weight,
            noise.floor      = noise.floor,
            alpha            = alpha,
            collinear.thresh = collinear.threshold,
            n.af.passes      = n.af.passes,
            refine.af.quantile = refine.af.quantile,
            verbose          = verbose
          )
        } else {
          if ( verbose )
            message( "\033[32m", "AutoSpectralRcpp not available; using pure-R legacy pipeline.", "\033[0m" )
          unmix.autospectral(
            raw.data         = chunk.spectral,
            spectra          = spectra,
            af.spectra       = af.spectra,
            asp              = asp,
            spectra.variants = spectra.variants,
            use.dist0        = use.dist0,
            verbose          = verbose,
            speed            = speed,
            parallel         = parallel,
            threads          = threads,
            n.variants       = n.variants
          )
        }
      }
    },
    "Poisson" = unmix.poisson( chunk.spectral, spectra, asp, weights ),
    "FastPoisson" = {
      if ( requireNamespace( "AutoSpectralRcpp", quietly = TRUE ) &&
           "unmix.poisson.fast" %in% ls( getNamespace( "AutoSpectralRcpp" ) ) ) {
        tryCatch(
          AutoSpectralRcpp::unmix.poisson.fast(
            raw.data = chunk.spectral,
            spectra = spectra,
            weights = weights,
            maxit = asp$rlm.iter.max,
            tol = 1e-6,
            n_threads = threads,
            divergence.threshold = divergence.threshold,
            divergence.handling = divergence.handling,
            balance.weight = balance.weight,
            noise.floor = noise.floor
          ),
          error = function( e ) {
            warning(
              "FastPoisson failed, falling back to standard Poisson: ",
              e$message,
              call. = FALSE
            )
            unmix.poisson(
              raw.data = chunk.spectral,
              spectra = spectra,
              asp = asp,
              initial.weights = weights,
              parallel = parallel,
              threads = threads
            )
          }
        )
      } else {
        warning( "AutoSpectralRcpp not available, falling back to standard Poisson.",
                 call. = FALSE )
        unmix.poisson(
          raw.data = chunk.spectral,
          spectra = spectra,
          asp = asp,
          initial.weights = weights,
          parallel = parallel,
          threads = threads
        )
      }
    },
    stop( "Unknown method" )
  )
}




