# fig4_data.R
#
# Data assembly for Figure 4 ("Is it the fluorophores?"):
#   - fluorophore class (the `class` column of AutoSpectral's
#     fluorophore_database.csv, names resolved through the database synonyms)
#   - spectral "messiness" of each fluorophore's cell spectrum (two scores)
#   - excitation-emission separation (emission peak - excitation laser)
#   - within-control spectral variability of cells and of every bead type
#   - noise-corrected spectral variation (learn.variant.terms() var.angle) of
#     cells and of every bead type, and whether the bead-cell difference lies
#     along the learnt directions of variation
#
# Everything is read from the bead_cell_comparison_results.rds files written by
# AutoSpectral's run.bead.cell.comparison() (same files as Figure 2).

# ---- fluorophore names and classes ------------------------------------------

#' Map every fluorophore name / synonym in fluorophore_database.csv to its
#' canonical name (the `fluorophore` column).
#' @param fluor.db data.frame read from fluorophore_database.csv.
#' @return Named character vector: names = any known spelling, value = canonical.
fluor.synonym.map <- function( fluor.db ) {
  syn.cols <- intersect( c( "fluorophore", paste0( "synonym", 1:9 ) ), names( fluor.db ) )
  out <- character( 0 )
  for ( col in syn.cols ) {
    s <- trimws( as.character( fluor.db[[ col ]] ) )
    ok <- !is.na( s ) & s != "" & !( s %in% names( out ) )
    out <- c( out, stats::setNames( fluor.db$fluorophore[ ok ], s[ ok ] ) )
  }
  out
}

#' Canonical fluorophore name for each input name (unknown names unchanged)
canonical.fluor <- function( x, syn.map ) {
  y <- unname( syn.map[ x ] )
  ifelse( is.na( y ), x, y )
}

#' Fluorophore class for a set of fluorophores
#'
#' Read from the `class` column of AutoSpectral's fluorophore_database.csv
#' (names matched through the database synonyms) and translated to the class
#' codes used in the figures.
#'
#' @param fluorophores Fluorophore names as used in the results files.
#' @param fluor.db data.frame from fluorophore_database.csv.
#' @param db.class.map Named vector translating database classes to the class
#'   codes used in the figure.
#' @param overrides Named vector fluorophore -> class code, applied last
#'   (default NULL: none).
#' @return data.frame(Fluorophore, Class, Class.source)
get.fluor.classes <- function(
    fluorophores,
    fluor.db,
    db.class.map = c( "Small molecule" = "Small", "SIRIGEN" = "Brilliant",
                      "SIRIGEN tandem" = "Brilliant_tandem", "Protein" = "Protein",
                      "Protein tandem" = "Protein_tandem", "Real" = "Real" ),
    overrides = NULL
) {
  syn <- fluor.synonym.map( fluor.db )
  canon <- canonical.fluor( fluorophores, syn )

  cls <- unname( db.class.map[ fluor.db$class[ match( canon, fluor.db$fluorophore ) ] ] )
  src <- rep( "fluorophore_database.csv", length( cls ) )

  if ( !is.null( overrides ) ) {
    ov.canon <- canonical.fluor( names( overrides ), syn )
    hit <- match( canon, ov.canon )
    cls[ !is.na( hit ) ] <- overrides[ hit[ !is.na( hit ) ] ]
    src[ !is.na( hit ) ] <- "override"
  }

  if ( any( is.na( cls ) ) )
    warning( "No class for: ", paste( fluorophores[ is.na( cls ) ], collapse = ", " ),
             call. = FALSE )

  data.frame( Fluorophore = fluorophores, Class = cls, Class.source = src,
              stringsAsFactors = FALSE )
}

# ---- spectral messiness -----------------------------------------------------

# spectral.messiness() (Linf and PR scores; Hill numbers of order infinity
# and 2 divided by the number of detectors) is an exported AutoSpectral
# function (R/spectral_messiness.R).

# ---- excitation-emission separation -----------------------------------------

#' Emission peak, excitation laser and their separation for each fluorophore
#'
#' The database holds the nominal emission peak (`nominal.wavelength`) and the
#' primary excitation laser, not the excitation maximum, so the "Stokes shift"
#' is the separation between the laser line and the emission peak. For a
#' tandem this is the donor-excitation to acceptor-emission separation seen by
#' the cytometer.
#'
#' @param fluorophores Names as used in the results.
#' @param fluor.db data.frame from fluorophore_database.csv.
#' @param laser.nm Named vector: laser label (database `excitation.laser`) -> nm.
#' @return data.frame(Fluorophore, Laser, Laser.nm, Emission.nm, Stokes.nm)
get.fluor.stokes <- function(
    fluorophores,
    fluor.db,
    laser.nm = c( UV = 355, Violet = 405, Blue = 488, YellowGreen = 561, YG = 561, Red = 640 )
) {
  syn <- fluor.synonym.map( fluor.db )
  canon <- canonical.fluor( fluorophores, syn )
  i <- match( canon, fluor.db$fluorophore )
  laser <- trimws( as.character( fluor.db$excitation.laser[ i ] ) )
  em <- suppressWarnings( as.numeric( fluor.db$nominal.wavelength[ i ] ) )
  lnm <- unname( laser.nm[ laser ] )
  out <- data.frame( Fluorophore = fluorophores, Laser = laser, Laser.nm = lnm,
                     Emission.nm = em, Stokes.nm = em - lnm, stringsAsFactors = FALSE )
  miss <- is.na( out$Stokes.nm )
  if ( any( miss ) )
    warning( "No emission peak or laser wavelength for: ",
             paste( fluorophores[ miss ], collapse = ", " ), call. = FALSE )
  out
}

# ---- per-cytometer properties and variability -------------------------------

#' Read one cytometer's results file (cached in an environment)
.fig4.cache <- new.env( parent = emptyenv() )
read.bead.cell.results <- function( results.dir, cyto.dir ) {
  f <- file.path( results.dir, cyto.dir, "bead_cell_comparison_results.rds" )
  if ( !file.exists( f ) ) stop( "File not found: ", f, call. = FALSE )
  if ( is.null( .fig4.cache[[ f ]] ) ) .fig4.cache[[ f ]] <- readRDS( f )
  .fig4.cache[[ f ]]
}

#' Messiness of each fluorophore's spectrum, per cytometer
#'
#' @param results.dir,cytometers As for load.bead.angles().
#' @param particle Particle type whose spectrum is scored (default "Cells").
#' @param exclude.fluorophores Fluorophores to drop ("AF" is always dropped).
#' @return data.frame(Cytometer, Fluorophore, N.detectors, Messiness.Linf, Messiness.PR)
load.fluor.messiness <- function( results.dir, cytometers, particle = "Cells",
                                  exclude.fluorophores = NULL ) {
  do.call( rbind, lapply( names( cytometers ), function( cy ) {
    res <- read.bead.cell.results( results.dir, cytometers[[ cy ]]$results )
    sp <- res$Extraction[[ particle ]]$spectra
    if ( is.null( sp ) ) stop( "No '", particle, "' spectra for ", cy, call. = FALSE )
    sp <- sp[ setdiff( rownames( sp ), c( "AF", exclude.fluorophores ) ), , drop = FALSE ]
    m <- t( apply( sp, 1, spectral.messiness ) )
    data.frame( Cytometer = cy, Fluorophore = rownames( sp ), N.detectors = ncol( sp ),
                Messiness.Linf = m[ , "Linf" ], Messiness.PR = m[ , "PR" ],
                stringsAsFactors = FALSE, row.names = NULL )
  } ) )
}

#' Within-control spectral variability of every particle type, per cytometer
#'
#' Uses the stored spectral variants (Extraction[[particle]]$variants$variants),
#' renormalised to unit L2 norm exactly as run.bead.cell.comparison() does
#' before its comparisons, and AutoSpectral::assess.variability(). The bead
#' values are checked against the stored Comparison[[bead]]$Variability.
#'
#' @param particles Particle types to include (NULL = all in the results).
#' @param min.variant.rows Fluorophores with fewer variant rows are dropped
#'   (same rule as run.bead.cell.comparison()).
#' @param recompute.check Stop if a recomputed bead value differs from the
#'   stored one by more than `check.tolerance`.
#' @return Long data.frame(Cytometer, Particle, Fluorophore, rSD, Scaled,
#'   Sim_rSD, Denoised_rSD, N.variants)
load.particle.variability <- function(
    results.dir, cytometers, particles = NULL, exclude.fluorophores = NULL,
    min.variant.rows = 3L, recompute.check = TRUE, check.tolerance = 1e-8
) {
  do.call( rbind, lapply( names( cytometers ), function( cy ) {
    res <- read.bead.cell.results( results.dir, cytometers[[ cy ]]$results )
    pts <- names( res$Extraction )
    if ( !is.null( particles ) ) pts <- intersect( particles, pts )

    do.call( rbind, lapply( pts, function( p ) {
      vl <- res$Extraction[[ p ]]$variants$variants
      n.rows <- vapply( vl, function( m ) if ( is.null( m ) ) 0L else nrow( m ), integer( 1 ) )
      keep <- setdiff( names( vl )[ n.rows >= min.variant.rows ], c( "AF", exclude.fluorophores ) )
      if ( length( keep ) == 0 ) return( NULL )
      vl <- lapply( vl[ keep ], l2.normalize.spectra )
      v <- assess.variability( vl )

      if ( recompute.check && p %in% names( res$Comparison ) ) {
        st <- res$Comparison[[ p ]]$Variability
        common <- intersect( rownames( st ), rownames( v ) )
        dev <- max( abs( st[ common, "Denoised_rSD" ] - v[ common, "Denoised_rSD" ] ) )
        if ( !is.finite( dev ) || dev > check.tolerance )
          stop( sprintf( "%s / %s: recomputed variability differs from stored values by up to %.3g",
                         cy, p, dev ), call. = FALSE )
      }

      data.frame( Cytometer = cy, Particle = p, Fluorophore = rownames( v ),
                  v, N.variants = n.rows[ rownames( v ) ],
                  stringsAsFactors = FALSE, row.names = NULL, check.names = FALSE )
    } ) )
  } ) )
}

#' Geometric mean of the angle over bead types, per cytometer and fluorophore
#' (one point per fluorophore per cytometer for display).
#' @param d data.frame with Cytometer, Fluorophore, Angle (+ extra columns
#'   constant within Cytometer x Fluorophore, carried over from the first row).
fluor.mean.angle <- function( d, carry = character( 0 ) ) {
  key <- paste( d$Cytometer, d$Fluorophore, sep = "\r" )
  out <- do.call( rbind, lapply( split( seq_len( nrow( d ) ), key ), function( i ) {
    data.frame( Cytometer = as.character( d$Cytometer[ i[ 1 ] ] ),
                Fluorophore = d$Fluorophore[ i[ 1 ] ],
                Angle = 2^mean( log2( d$Angle[ i ] ) ),
                N.beads = length( i ),
                d[ i[ 1 ], carry, drop = FALSE ],
                stringsAsFactors = FALSE, row.names = NULL, check.names = FALSE )
  } ) )
  rownames( out ) <- NULL
  out
}

# ---- noise-corrected spectral variation --------------------------------------

#' Noise-corrected spectral variation of every particle type, per cytometer
#'
#' For each cytometer: one detector noise model fitted jointly to every
#' particle type's controls (estimate.noise.model.multi(), the stored spectra
#' and spectral variants of the results file): kappa shared (particle types in
#' `kappa.exclude` kept out of it), sigma0 per particle type, with the
#' estimator options in `noise.options`. Then, per particle type,
#' learn.variant.terms() on its controls with that particle's view of the
#' model (noise.model.for.particle()). var.angle is each dye's spectral
#' variation beyond detector noise, in degrees (see ?learn.variant.terms).
#' Cached as <cache.dir>/noise_model_joint_<cytometer>.rds and
#' <cache.dir>/variant_terms_joint_<cytometer>_<particle>.rds; delete them (or
#' refit = TRUE) after re-running the bead-cell analysis. Cytometers in
#' `exclude.cytometers` are left out (the Xenith: its noise is not described
#' by this model form).
#'
#' v1 simplifications: learn.variant.terms() reads the whole control files
#' (saturated events dropped), not the scatter gates used for extraction;
#' the noise model applies its own scatter-core selection; the noise model's
#' held-out calibration (stored with each particle's result as
#' $noise.calibration) covers every particle type together.
#'
#' @param particle.dirs Named list (cytometers) of named character vectors
#'   (particle type = folder of that particle's controls and
#'   fcs_control_file.csv, as passed to run.bead.cell.comparison()).
#' @param reference Particle type with the unstained cells. Default "Cells".
#' @param kappa.exclude Particle types kept out of the kappa fit. Default "BD".
#' @param noise.options Named list of estimate.noise.model() options, used for
#'   every folder.
#' @param exclude.cytometers Cytometers left out. Default "Xenith".
#' @param zero.rule "floor": a var.angle of 0 (no variation beyond noise) is
#'   set to half the smallest positive value of that cytometer x particle,
#'   flagged in Var.floored; "drop": removed.
#' @return list( table = long data.frame(Cytometer, Particle, Fluorophore,
#'   Var.angle, Var.floored, Rho.q99, Term, Shapes, Events, Reason),
#'   learnt = named list "<cytometer>|<particle>" of learn.variant.terms()
#'   results, each with the spectra it was learnt with in $spectra,
#'   noise = named list (cytometers) of the joint noise models )
load.noise.corrected.variability <- function(
    results.dir, cytometers, particle.dirs, particles = NULL, exclude.fluorophores = NULL,
    cache.dir, control.filename = "fcs_control_file.csv", max.events = 40000L, seed = 0L,
    zero.rule = c( "floor", "drop" ), refit = FALSE, verbose = TRUE,
    reference = "Cells", kappa.exclude = "BD",
    noise.options = list( bead.af.rows = 3L, laser.split = TRUE, per.control.quadratic = TRUE ),
    exclude.cytometers = "Xenith"
) {
  zero.rule <- match.arg( zero.rule )
  if ( !dir.exists( cache.dir ) ) dir.create( cache.dir, recursive = TRUE )
  learnt <- list()
  noise.models <- list()
  tab <- do.call( rbind, lapply( setdiff( names( cytometers ), exclude.cytometers ), function( cy ) {
    res <- read.bead.cell.results( results.dir, cytometers[[ cy ]]$results )
    asp <- get.autospectral.param( cytometer = cytometers[[ cy ]]$asp )
    all.pts <- intersect( names( res$Extraction ), names( particle.dirs[[ cy ]] ) )
    if ( !reference %in% all.pts ) stop( "No '", reference, "' folder or results for ", cy, call. = FALSE )
    pts <- names( res$Extraction )
    if ( !is.null( particles ) ) pts <- intersect( particles, pts )
    spectra.of <- function( p ) {
      sp <- res$Extraction[[ p ]]$spectra
      sp[ rownames( sp ) != "AF", , drop = FALSE ]
    }
    parts <- lapply( stats::setNames( all.pts, all.pts ), function( p ) list(
      control.dir = particle.dirs[[ cy ]][[ p ]],
      control.def.file = file.path( particle.dirs[[ cy ]][[ p ]], control.filename ),
      spectra = spectra.of( p ), spectral.variants = res$Extraction[[ p ]]$variants ) )

    nm.cache <- file.path( cache.dir, paste0( "noise_model_joint_", cy, ".rds" ) )
    nm <- if ( !refit && file.exists( nm.cache ) ) readRDS( nm.cache ) else {
      if ( verbose ) message( "Joint noise model: ", cy, " (", paste( all.pts, collapse = ", " ), ")" )
      out <- do.call( estimate.noise.model.multi, c( list( particles = parts, asp = asp, reference = reference,
        kappa.exclude = intersect( kappa.exclude, all.pts ), save = FALSE, verbose = verbose ), noise.options ) )
      saveRDS( out, nm.cache )
      out
    }
    noise.models[[ cy ]] <<- nm

    do.call( rbind, lapply( pts, function( p ) {
      if ( is.null( particle.dirs[[ cy ]][[ p ]] ) )
        stop( "No folder in particle.dirs for ", cy, " / ", p, call. = FALSE )
      cache <- file.path( cache.dir, paste0( "variant_terms_joint_", cy, "_", p, ".rds" ) )
      if ( !refit && file.exists( cache ) ) {
        vt <- readRDS( cache )
      } else {
        if ( verbose ) message( "Variant terms: ", cy, " / ", p )
        spectra <- parts[[ p ]]$spectra
        model <- autospectral.model( spectra, asp = asp,
                                     noise.model = noise.model.for.particle( nm, p, spectra ) )
        vt <- learn.variant.terms( model, control.dir = parts[[ p ]]$control.dir,
                                   control.def.file = parts[[ p ]]$control.def.file, asp = asp,
                                   max.events = max.events, seed = seed, verbose = verbose )
        vt$spectra <- spectra
        vt$noise.calibration <- nm$calibration
        saveRDS( vt, cache )
      }
      learnt[[ paste( cy, p, sep = "|" ) ]] <<- vt
      d <- vt$dyes[ !vt$dyes$fluorophore %in% c( "AF", exclude.fluorophores ), , drop = FALSE ]
      d <- d[ is.finite( d$var.angle ), , drop = FALSE ]
      if ( !nrow( d ) ) return( NULL )
      zero <- d$var.angle <= 0
      if ( zero.rule == "floor" && any( zero ) && any( !zero ) )
        d$var.angle[ zero ] <- 0.5 * min( d$var.angle[ !zero ] )
      if ( zero.rule == "drop" ) { d <- d[ !zero, , drop = FALSE ]; zero <- zero[ !zero ] }
      data.frame( Cytometer = cy, Particle = p, Fluorophore = d$fluorophore,
                  Var.angle = d$var.angle, Var.floored = zero, Rho.q99 = d$rho.q99,
                  Term = d$term, Shapes = d$shapes, Events = d$events, Reason = d$reason,
                  stringsAsFactors = FALSE, row.names = NULL )
    } ) )
  } ) )
  list( table = tab, learnt = learnt, noise = noise.models )
}

#' Does the bead-cell difference lie along the learnt directions of variation?
#'
#' For each cytometer, bead type and fluorophore: d = the bead minus the cell
#' spectrum (both L2-normalised), made orthogonal to the cell spectrum. Its
#' fraction in the span of the dye's learnt variant shapes (also made
#' orthogonal to the cell spectrum), ||Q'd||^2 / ||d||^2, for the cell
#' control's shapes and for the bead control's shapes. Null: the same
#' fraction for the other fluorophores' d on that cytometer x bead type
#' projected on this dye's shapes (median over them), and the random-direction
#' expectation k / (D - 1). NA when the control has no term.
#'
#' @param learnt The `learnt` element of load.noise.corrected.variability().
#' @return data.frame(Cytometer, Bead, Fluorophore, Shapes.from, K, Fraction,
#'   Null.median, Null.random)
variation.alignment <- function( learnt, reference = "Cells", exclude.fluorophores = NULL ) {
  keys <- do.call( rbind, strsplit( names( learnt ), "|", fixed = TRUE ) )
  out <- list()
  for ( cy in unique( keys[ , 1 ] ) ) {
    ref <- learnt[[ paste( cy, reference, sep = "|" ) ]]
    if ( is.null( ref ) ) next
    for ( b in setdiff( keys[ keys[ , 1 ] == cy, 2 ], reference ) ) {
      bt <- learnt[[ paste( cy, b, sep = "|" ) ]]
      fl <- setdiff( intersect( rownames( ref$spectra ), rownames( bt$spectra ) ), c( "AF", exclude.fluorophores ) )
      det <- intersect( colnames( ref$spectra ), colnames( bt$spectra ) )
      D <- length( det )
      unit <- function( x ) x / sqrt( sum( x^2 ) )
      perp <- function( x, u ) x - u * sum( u * x )
      dd <- lapply( stats::setNames( fl, fl ), function( f ) {
        u <- unit( ref$spectra[ f, det ] )
        perp( unit( bt$spectra[ f, det ] ) - u, u )
      } )
      for ( f in fl ) {
        u <- unit( ref$spectra[ f, det ] )
        for ( src in c( "Cells", "Beads" ) ) {
          term <- ( if ( src == "Cells" ) ref else bt )$terms[[ f ]]
          if ( is.null( term ) ) next
          sh <- t( term$shapes[ , det, drop = FALSE ] )
          sh <- apply( sh, 2, perp, u = u )
          Q <- qr.Q( qr( sh ) )
          frac <- function( d ) { n2 <- sum( d^2 ); if ( n2 > 0 ) sum( crossprod( Q, d )^2 ) / n2 else NA_real_ }
          null <- vapply( dd[ setdiff( fl, f ) ], function( d ) frac( perp( d, u ) ), numeric( 1 ) )
          out[[ length( out ) + 1L ]] <- data.frame(
            Cytometer = cy, Bead = b, Fluorophore = f, Shapes.from = src, K = ncol( Q ),
            Fraction = frac( dd[[ f ]] ), Null.median = stats::median( null, na.rm = TRUE ),
            Null.random = ncol( Q ) / ( D - 1 ), stringsAsFactors = FALSE )
        }
      }
    }
  }
  do.call( rbind, out )
}
