# unmix_noise.R

# The "noise" pipeline of unmix.fcs() and unmix.folder(): for each file, the
# AF profile, particle class, AF prior and noise weights it is unmixed with,
# and the unmixing of its events by unmix.m2pg().
#
# Resolution per file, as Honeychrome resolves its samples:
#   * particle class: the `particle` argument, else the model's sample table,
#     else the file name ("bead" and not "cells" gives beads);
#   * AF profile: the `af.profile` argument (NA for no AF), else the sample
#     table, else none for bead files, else the model's only profile; with
#     several profiles and no choice the file is "auto", and the run stops
#     naming it. A file can take several profiles (separated by ";"), which
#     are combined into one AF library (.model.af.library());
#   * AF prior: the model's current prior for the file, fitted when missing
#     or stale, else the prior of the profile's unstained sample (see
#     set.model.af.priors());
#   * noise weights: the noise model of the particle class, or, when the
#     noise fit found the data clamped at zero, its weights for clamped data
#     (no AF shape bend, settled spread or variant terms with those).
#
# Spectral corrections: a file of a correction group the model holds
# corrections for is unmixed with the group's active corrected rows
# (.corrected.model(), spectral_correction.R).
#
# Simplifications of this version: an "auto" AF profile is not chosen
# automatically; without an AF prior the AF-choice weights come from each
# chunk of the file.

.NOISE.PARTS <- c( "noise.model", "spread" )


# Checks a model for the noise pipeline: its class, that its parts were
# built with its spectra (and with `spectra` when given), and that it holds a
# noise model and a spillover spread.
.noise.pipeline.check <- function( model, spectra = NULL ) {
  .check.model.class( model )
  check.autospectral.model( model, spectra = spectra, parts = .NOISE.PARTS, stop.on.problem = TRUE )
  invisible( TRUE )
}

# Whether AutoSpectralRcpp has the noise pipeline's kernels. Warns once when
# it does not, since the R code is much slower.
.noise.rcpp.available <- function( verbose = TRUE ) {
  needed <- c( "unmix.per.cell.af.fast", "unmix.m2pg.fast" )
  ok <- requireNamespace( "AutoSpectralRcpp", quietly = TRUE ) &&
    all( needed %in% getNamespaceExports( "AutoSpectralRcpp" ) )
  if ( !ok )
    warning( "AutoSpectralRcpp 2.0.0 or later is not installed, so the noise pipeline runs in R, ",
             "several times slower. Install it for faster processing.", call. = FALSE )
  ok
}

# The file's row of the model's sample table (matched on the file name), or
# NULL.
.sample.row <- function( model, fcs.file ) {
  s <- model$samples
  if ( is.null( s ) ) return( NULL )
  hit <- match( basename( fcs.file ), basename( s$file ) )
  if ( is.na( hit ) ) NULL else s[ hit, , drop = FALSE ]
}

# The AF profile of a file without an explicit choice.
.default.af.profile <- function( model, row, particle ) {
  if ( !is.null( row ) ) return( row$af.profile )
  if ( particle == "beads" ) return( NA_character_ )
  profiles <- names( model$af.profiles )
  if ( length( profiles ) == 0L ) return( NA_character_ )
  if ( length( profiles ) == 1L ) return( profiles )
  "auto"
}

.auto.profile.message <- function( files, model, single = TRUE ) {
  paste0(
    if ( length( files ) == 1L ) "This cell file has AF profile \"auto\"" else
      "These cell files have AF profile \"auto\"",
    ", which is not chosen automatically: ", paste( basename( files ), collapse = ", " ), ". ",
    if ( single ) "Name its AF profile with `af.profile` (NA for no AF), or in the model's sample table " else
      paste0( "Name each file's AF profile with `af.assignment` (a named vector, file name to AF profile, ",
              "or one profile for every cell file; NA for no AF), or in the model's sample table " ),
    "(define.sample.table(), set.model.samples()). The model holds: ",
    paste( names( model$af.profiles ), collapse = ", " ), "." )
}

#' @title Resolve How a File Is Unmixed by the Noise Pipeline
#'
#' @return A list: `file`, `particle`, `af.profile` (a name, several
#'   separated by `";"`, or NA), `use.af`, `prior` (an
#'   `autospectral.af.prior` or NULL), `weights` (`"noise.model"` or
#'   `"clamped"`), `af.spectra` (the library's AF spectra, profiles stacked,
#'   or NULL), `af.index` (the experiment-wide AF Index of each library row,
#'   `.af.index.lookup()`, or NULL), `n.af.index` (the number of AF spectra
#'   in the model) and `ssc.channel` (the prior's SSC channel or NA).
#'
#' @noRd
.noise.sample <- function( model, fcs.file, asp, af.profile = NULL, particle = NULL,
                           noise.weights = c( "auto", "noise.model", "clamped" ), verbose = TRUE ) {

  noise.weights <- match.arg( noise.weights )
  row <- .sample.row( model, fcs.file )

  if ( is.null( particle ) ) particle <- if ( !is.null( row ) ) row$particle else .sample.particle( model, fcs.file )
  particle <- match.arg( particle, c( "cells", "beads" ) )

  if ( is.null( af.profile ) ) af.profile <- .default.af.profile( model, row, particle )
  af.profile <- as.character( af.profile )
  if ( length( af.profile ) > 1L ) af.profile <- paste( .af.profile.names( af.profile ), collapse = ";" )
  if ( length( af.profile ) != 1L )
    stop( "`af.profile` must name one AF profile or several (separated by \";\"), or be NA for no AF.",
          call. = FALSE )
  if ( identical( af.profile, "auto" ) )
    stop( .auto.profile.message( fcs.file, model, single = TRUE ), call. = FALSE )
  use.af <- !is.na( af.profile )
  if ( use.af ) {
    unknown <- setdiff( .af.profile.names( af.profile ), names( model$af.profiles ) )
    if ( length( unknown ) )
      stop( "The model holds no AF profile called ", paste( unknown, collapse = ", " ), ". It holds: ",
            paste( names( model$af.profiles ), collapse = ", " ), ".", call. = FALSE )
    af.profile <- paste( .af.profile.names( af.profile ), collapse = ";" )
  }

  weights <- if ( noise.weights == "auto" ) {
    if ( isTRUE( model$noise.model$clamped ) ) "clamped" else "noise.model"
  } else noise.weights
  if ( weights == "clamped" && is.null( model$noise.model$clamped.weights$noise.model ) )
    stop( "The model's noise fit holds no weights for clamped data. Fit it again with ",
          "estimate.noise.model() and add it with set.model.part().", call. = FALSE )

  prior <- NULL
  if ( use.af ) {
    prior <- .model.af.prior( model, fcs.file, af.profile, asp, verbose = verbose )
    if ( is.null( prior ) && verbose )
      message( "\033[32m", basename( fcs.file ), ": no AF prior, so each event's AF is chosen and solved by M2pg.", "\033[0m" )
  }

  fixed.af <- use.af && !is.null( prior )
  noise.weighted <- weights == "noise.model"
  lib <- if ( use.af ) .model.af.library( model, af.profile, asp ) else NULL
  has.bend <- fixed.af && noise.weighted && !is.null( suppressWarnings( .model.af.bend( model, lib ) ) )

  list(
    file        = fcs.file,
    particle    = particle,
    af.profile  = af.profile,
    use.af      = use.af,
    prior       = prior,
    weights     = weights,
    af.spectra  = if ( !use.af ) NULL else if ( length( lib$profile.names ) == 1L ) model$af.profiles[[ af.profile ]] else lib$af,
    af.index    = if ( use.af ) .af.index.lookup( model, lib$profile.names ) else NULL,
    n.af.index  = .af.index.total( model ),
    ssc.channel = if ( is.null( prior ) ) NA_character_ else prior$ssc.channel,
    has.settled = use.af && noise.weighted && !is.null( suppressWarnings( .model.settled.spread( model ) ) ),
    has.bend    = has.bend,
    has.terms   = noise.weighted && ( !use.af || fixed.af ) &&
      !is.null( suppressWarnings( .model.variant.terms( model ) ) )
  )
}

# Unmixes a block of events of the file by unmix.m2pg(), the AF Index given
# experiment-wide (sample$af.index; 0 stays 0, no AF).
.unmix.noise.chunk <- function( raw.data, model, asp, sample, prior.lambda, af.shape.bend,
                                use.variants, use.rcpp, threads ) {
  out <- unmix.m2pg(
    raw.data      = raw.data,
    model         = model,
    asp           = asp,
    af.profile    = if ( sample$use.af ) sample$af.profile else NULL,
    af.prior      = sample$prior,
    particle      = sample$particle,
    use.af        = sample$use.af,
    prior.lambda  = prior.lambda,
    use.rcpp      = use.rcpp,
    threads       = threads,
    af.shape.bend = af.shape.bend,
    use.variants  = isTRUE( use.variants ) && isTRUE( sample$has.terms ),
    noise.weights = sample$weights
  )
  if ( !is.null( sample$af.index ) && "AF Index" %in% colnames( out ) ) {
    idx <- out[ , "AF Index" ]
    hit <- idx >= 1 & idx <= length( sample$af.index )
    idx[ hit ] <- sample$af.index[ idx[ hit ] ]
    out[ , "AF Index" ] <- idx
  }
  out
}

# Events per second of the noise pipeline on a probe of `sample.n` events
# spread across the block.
.probe.noise.rate <- function( raw.data, model, asp, sample, sample.n, prior.lambda, af.shape.bend,
                               use.variants, use.rcpp, threads ) {
  n.avail <- nrow( raw.data )
  sample.n <- min( sample.n, n.avail )
  idx <- if ( sample.n >= n.avail ) seq_len( n.avail ) else round( seq( 1, n.avail, length.out = sample.n ) )
  start <- Sys.time()
  invisible( suppressWarnings( .unmix.noise.chunk( raw.data[ idx, , drop = FALSE ], model, asp, sample,
                                                   prior.lambda, af.shape.bend, use.variants, use.rcpp,
                                                   threads ) ) )
  elapsed <- max( as.numeric( Sys.time() - start, units = "secs" ), 1e-9 )
  list( sample.n = sample.n, elapsed.seconds = elapsed, events.per.second = sample.n / elapsed )
}

# The UNMIXINGMETHOD keyword of the noise pipeline (Honeychrome's labels).
.noise.method.label <- function( weights, prior.lambda ) {
  if ( weights == "clamped" )
    return( sprintf( "AutoSpectral weights for clamped data with the positivity prior (lambda %g)", prior.lambda ) )
  sprintf( "AutoSpectral noise model (M2pg, lambda %g)", prior.lambda )
}

# The UNMIXINGSETTINGS keyword: what decided the file's unmixed values.
.noise.settings.text <- function( model, sample, af.shape.bend, use.variants ) {
  paste(
    "pipeline=noise",
    paste0( "particle=", sample$particle ),
    paste0( "af.profile=", if ( sample$use.af ) sample$af.profile else "none" ),
    paste0( "af.prior=", if ( is.null( sample$prior ) ) "none" else sample$prior$source ),
    paste0( "weights=", sample$weights ),
    paste0( "settled.spread=", sample$has.settled ),
    paste0( "af.shape.bend=", isTRUE( af.shape.bend ) && sample$has.bend ),
    paste0( "variant.terms=", isTRUE( use.variants ) && sample$has.terms ),
    paste0( "corrections=", if ( is.null( attr( model, "correction.group" ) ) ) "none" else
      attr( model, "correction.group" ) ),
    paste0( "spectra=", model$fingerprint$spectra ),
    sep = ";" )
}

# One line on how a file is unmixed by the noise pipeline.
.noise.sample.message <- function( sample, af.shape.bend, use.variants, use.rcpp ) {
  paste0(
    "Pipeline noise: ", sample$particle,
    if ( sample$use.af ) paste0( ", AF profile ", sample$af.profile,
                                 if ( is.null( sample$prior ) ) " (no AF prior)" else
                                   paste0( " (AF prior of ", sample$prior$source, ")" ) ) else ", no AF",
    if ( sample$weights == "clamped" ) ", weights for clamped data" else ", noise model weights",
    if ( sample$has.settled ) ", settled spread" else "",
    if ( isTRUE( af.shape.bend ) && sample$has.bend ) ", AF shape bend" else "",
    if ( isTRUE( use.variants ) && sample$has.terms ) ", variant terms" else "",
    if ( use.rcpp ) " (AutoSpectralRcpp)." else " (R code)." )
}

# The model's sample table for the files of a folder: rows already in the
# model are kept, other files get define.sample.table()'s defaults, and
# `af.assignment` sets AF profiles. Stops when a cell file is left "auto".
.noise.folder.samples <- function( model, files, af.assignment = NULL ) {

  s <- model$samples
  table <- .merge.sample.rows( define.sample.table( files, model ), s )

  if ( !is.null( af.assignment ) ) {
    af.assignment <- vapply( af.assignment, as.character, character( 1 ) )
    if ( is.null( names( af.assignment ) ) || all( names( af.assignment ) == "" ) ) {
      if ( length( af.assignment ) != 1L )
        stop( "An unnamed `af.assignment` must be one AF profile, used for every cell file.", call. = FALSE )
      table$af.profile[ table$particle == "cells" ] <- unname( af.assignment )
    } else {
      hit <- match( basename( names( af.assignment ) ), basename( table$file ) )
      if ( anyNA( hit ) )
        stop( "`af.assignment` names files that are not in `fcs.dir`: ",
              paste( names( af.assignment )[ is.na( hit ) ], collapse = ", " ), ".", call. = FALSE )
      table$af.profile[ hit ] <- unname( af.assignment )
    }
  }

  auto <- table$particle == "cells" & table$af.profile %in% "auto"
  if ( any( auto ) )
    stop( .auto.profile.message( table$file[ auto ], model, single = FALSE ), call. = FALSE )

  others <- if ( is.null( s ) ) NULL else s[ !basename( s$file ) %in% basename( files ), , drop = FALSE ]
  set.model.samples( model, rbind( table, others ) )
}
