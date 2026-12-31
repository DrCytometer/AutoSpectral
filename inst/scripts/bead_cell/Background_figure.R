# =============================================================================
# Background_figure.R
#
# Choice of the background (negative) for beads, and unmixing with the right and
# the wrong background: analysis behind two supplementary figures. Run
# Figure_3.R first; the figures are drawn by Manuscript_figures.R.
#
# EXPERIMENTS (all Cytek Aurora)
#   January 2025   Experiment 2 (Figure_3.R): splenocytes and BD CompBeads with
#                  biotinylated antibodies and streptavidin conjugates. The BD
#                  capture and negative beads were also acquired separately.
#   November 2025  replication experiment: UltraComp, UltraComp Spectral and
#                  BioLegend beads. The capture and negative beads of a product
#                  come mixed; BioLegend capture beads were also acquired alone.
#
# STEPS
#   1. Capture and negative beads in the unstained November tubes are divided
#      on V7-A with the two-component Gaussian mixture of the AutoGating
#      package (linear scale). Which band is the capture bead is read from the
#      tube stained with APC, whose emission does not reach V7: capture beads
#      are the APC-positive ones. Products whose bands do not separate
#      (Ashman's D below `min.ashman.d`) are left out.
#   2. Background of capture minus negative beads, per detector, as percent of
#      the highest detector of the capture-bead background, because detector
#      gains differ between the experiments.
#   3. Spectra of PerCP-Cy5.5 and BV510 with the internal negative (dimmest
#      events of the stained tube) and with separate unstained capture beads,
#      for the same positive events (fig3_extraction.R).
#   4. Unmixing of the BV510 single stains with the spectrum from the right and
#      from the wrong background. The panel starts from the 40 dyes of
#      Figure_3.R plus autofluorescence. Dyes are removed one at a time,
#      largest first, while the diagonal of the hotspot matrix is above
#      `max.hotspot`; the dyes in `keep.dyes` always stay. The cells shown are
#      in a density-based lymphocyte gate (define.lymphocyte.gate()).
#
# SETTINGS  BEAD_CELL_DIR, BEAD_CELL_OUT, BEAD_CELL_FUNCTIONS as in Figure_3.R;
#           BEAD_CELL_AUTOGATING: R folder of AutoGating, only needed when the
#           package is not installed
# OUTPUT    <BEAD_CELL_OUT>/Background/{tables,cache}
# =============================================================================

proj.dir   <- Sys.getenv( "BEAD_CELL_DIR", "/Volumes/T7 Shield/Beads vs Cells" )
work.dir   <- Sys.getenv( "BEAD_CELL_OUT", file.path( proj.dir, "Manuscript" ) )
output.dir <- file.path( work.dir, "Background" )
raw.dir <- file.path( proj.dir, "20250109 bead cell experiment", "20250110 bead cell controls", "Raw" )
nov.dir <- file.path( proj.dir, "20251124 bead cell variability" )

split.channel <- "V7-A"
min.ashman.d  <- 3
max.hotspot   <- 2
keep.dyes     <- c( "SBUV445", "BUV496", "BV510", "AF" )
y.channels    <- c( "AF", "SBUV445", "BUV496" )
fluors.40C <- c(
  "BUV395", "BUV496", "BUV563", "BUV615", "BUV661", "BUV737", "BUV805",
  "BV421", "BV480", "BV510", "BV570", "BV605", "BV650", "BV711", "BV750", "BV786",
  "FITC", "RB545", "BB630", "RB670", "BB700", "PerCP-Cy5.5", "RB705", "RB744", "RB780",
  "PE", "RY586", "PE-CF594", "PE-Cy5", "RY743", "PE-Cy7",
  "APC", "RR688", "R718", "APC-H7",
  "Spark UV 387", "SBV440", "CF405M", "SBUV540", "SBUV445" )      # as in Figure_3.R

library( AutoSpectral )
if ( requireNamespace( "AutoSpectralRcpp", quietly = TRUE ) ) library( AutoSpectralRcpp )
func.dir <- Sys.getenv( "BEAD_CELL_FUNCTIONS",
                        system.file( "scripts", "bead_cell", "figure_functions", package = "AutoSpectral" ) )
invisible( lapply( list.files( func.dir, pattern = "^[^.].*\\.R$", full.names = TRUE ), source ) )
if ( requireNamespace( "AutoGating", quietly = TRUE ) ) {
  ag <- asNamespace( "AutoGating" )
} else {
  ag <- new.env()
  sys.source( file.path( Sys.getenv( "BEAD_CELL_AUTOGATING" ), "threshold_algorithms.R" ), envir = ag )
}
for ( d in c( "tables", "cache" ) ) dir.create( file.path( output.dir, d ), recursive = TRUE, showWarnings = FALSE )
write.table.csv <- function( x, name, ... )
  utils::write.csv( x, file.path( output.dir, "tables", name ), ... )

asp <- get.autospectral.param( cytometer = "aurora" )
sc  <- asp$default.scatter.parameter
lib <- as.matrix( utils::read.csv( system.file( "extdata", "Aurora_spectral_reference_library.csv", package = "AutoSpectral" ),
                                   check.names = FALSE, row.names = 1 ) )
lib <- lib / apply( lib, 1, max )
ch  <- colnames( lib )
fig3.dir <- file.path( work.dir, "Figure_3" )
gates <- readRDS( file.path( fig3.dir, "cache", "fig3_gates.rds" ) )
arms  <- readRDS( file.path( fig3.dir, "cache", "fig3_spectra_rlm.rds" ) )
af <- unlist( utils::read.csv( file.path( fig3.dir, "tables", "Fig3_AF_reference.csv" ),
                               row.names = 1, check.names = FALSE )[ "AF.median", ch ] )

files.in <- function( dir, pattern ) {
  f <- list.files( dir, pattern = pattern, full.names = TRUE )
  f <- f[ !startsWith( basename( f ), "._" ) ]
  if ( length( f ) == 0 ) stop( "No file ", pattern, " in ", dir )
  f
}
gated <- function( files, gate ) { m <- read.events( files, ch, asp ); m[ in.gate( m, gate, asp ), , drop = FALSE ] }
med <- function( m ) apply( m[ , ch, drop = FALSE ], 2, stats::median )

# ---- 1. capture and negative beads ------------------------------------------

nov <- c( UltraComp = "UltraComp", UltraCompSpectral = "UltraComp_Spectral", BioLegend = "BioLegend" )
nov.tag <- c( UltraComp = "_UltraComp_", UltraCompSpectral = "_UltraCompSpectral_", BioLegend = "_BioLegend_" )
bands <- lapply( names( nov ), function( p ) {
  apc <- read.events( files.in( file.path( nov.dir, nov[[ p ]] ), paste0( "^A7 APC .*", nov.tag[[ p ]] ) ), ch, asp )
  top <- apc[ utils::head( order( apc[ , "R1-A" ], decreasing = TRUE ), floor( 0.1 * nrow( apc ) ) ), sc ]
  gate <- utils::getFromNamespace( "gate.scatter.match", "AutoSpectral" )( top, percentile = 0.9, bw.factor = 1, grid.n = 100 )
  m <- gated( files.in( file.path( nov.dir, nov[[ p ]], "Unstained" ), "^E1.*\\.fcs$" ), gate )
  x <- m[ , split.channel ]
  # the fit uses the two bead bands without the bright tail (aggregates)
  lim <- c( stats::quantile( x, 0.005 ), min( stats::quantile( x, 0.93 ), 4000 ) )
  fit <- ag$fit.mixture( x[ x > lim[ 1 ] & x < lim[ 2 ] ], 2L )
  cut <- ag$mixture.crossing( fit )
  apc <- apc[ in.gate( apc, gate, asp ), ]
  pos <- apc[ , "R1-A" ] > sinh( ag$threshold.mixture( asinh( apc[ , "R1-A" ] / 500 ) ) ) * 500
  list( gate = gate, fit = fit, cut = cut, x = x,
        capture = m[ x >= cut & x < 4000, ], negative = m[ x < cut, ],
        check = data.frame( Bead = p, Events = nrow( m ), Low = fit$mean[ 1 ], High = fit$mean[ 2 ], Cut = cut,
                            Ashman.D = abs( diff( fit$mean ) ) * sqrt( 2 / sum( fit$sd^2 ) ),
                            APC.capture.above.cut = mean( apc[ pos, split.channel ] >= cut ),
                            APC.negative.below.cut = mean( apc[ !pos, split.channel ] < cut ),
                            APC.capture.median = stats::median( apc[ pos, split.channel ] ),
                            APC.negative.median = stats::median( apc[ !pos, split.channel ] ) ) )
} )
names( bands ) <- names( nov )
band.check <- do.call( rbind, lapply( bands, `[[`, "check" ) )
band.check$Used <- band.check$Ashman.D >= min.ashman.d
write.table.csv( band.check, "Bead_band_separation.csv", row.names = FALSE )
print( band.check, digits = 3, row.names = FALSE )
used <- band.check$Bead[ band.check$Used ]

capture <- list( BD = gated( files.in( file.path( raw.dir, "100% CST voltages", "BD beads" ), "^C7 " ), gates$beads ) )
negative <- list( BD = gated( files.in( file.path( raw.dir, "100% CST voltages", "BD beads" ), "^C8 " ), gates$beads ) )
capture[ used ]  <- lapply( bands[ used ], `[[`, "capture" )
negative[ used ] <- lapply( bands[ used ], `[[`, "negative" )
alone <- gated( files.in( file.path( nov.dir, "BioLegend", "Unstained" ), "^G.*\\.fcs$" ), bands$BioLegend$gate )
message( "BioLegend capture beads acquired alone: ", round( 100 * mean( alone[ , split.channel ] >= bands$BioLegend$cut ), 1 ),
         "% above the cut; cosine with the upper band ", round( .cos( med( alone ), med( bands$BioLegend$capture ) ), 4 ) )

# ---- 2. background difference -----------------------------------------------

cap.med <- t( vapply( capture, med, numeric( length( ch ) ) ) )
neg.med <- t( vapply( negative, med, numeric( length( ch ) ) ) )
bg.diff <- cap.med - neg.med
bg.rel  <- bg.diff / apply( cap.med, 1, max )
write.table.csv( rbind( data.frame( Bead = rownames( cap.med ), Value = "Capture beads", cap.med, check.names = FALSE ),
                        data.frame( Bead = rownames( neg.med ), Value = "Negative beads", neg.med, check.names = FALSE ),
                        data.frame( Bead = rownames( bg.rel ), Value = "Difference, % of the capture-bead peak", 100 * bg.rel, check.names = FALSE ) ),
                 "Bead_backgrounds.csv", row.names = FALSE )
for ( p in rownames( bg.diff ) ) {
  o <- order( abs( bg.diff[ p, ] ), decreasing = TRUE )[ 1:4 ]
  message( p, ": capture minus negative ", paste( ch[ o ], round( bg.diff[ p, o ] ), collapse = ", " ),
           "; largest ", round( 100 * max( abs( bg.rel[ p, ] ) ) ), "% of the capture-bead peak; cosine ",
           round( .cos( cap.med[ p, ], neg.med[ p, ] ), 3 ) )
}

# ---- 3. spectra with the internal and the separate negative -----------------

peak <- c( "PerCP-Cy5.5" = "B9-A", BV510 = "V7-A" )
stained.file <- function( p, fl ) if ( p == "BD" )
  files.in( file.path( raw.dir, "BD Comp SA", "Cell-type AF" ), paste0( "_CD4-biotin_SA-", c( "PerCP-Cy5.5" = "PCPCy55", BV510 = "BV510" )[[ fl ]], "_" ) ) else
  files.in( file.path( nov.dir, nov[[ p ]] ), paste0( "^[A-H][0-9]+ ", fl, " .*", nov.tag[[ p ]] ) )
bead.gate <- function( p ) if ( p == "BD" ) gates$beads else bands[[ p ]]$gate
bead.stained <- list(); bead.arms <- list()
for ( p in names( capture ) ) for ( fl in names( peak ) ) {
  k <- paste( p, fl, sep = "|" )
  f <- stained.file( p, fl ); if ( length( f ) != 1 ) stop( k, ": ", length( f ), " files" )
  bead.stained[[ k ]] <- gated( f, bead.gate( p ) )
  a <- extract.arm( bead.stained[[ k ]], peak[[ fl ]], ch, asp, "random", background = capture[[ p ]] )
  b <- extract.arm( bead.stained[[ k ]], peak[[ fl ]], ch, asp, "internal", pos = a$pos )
  bead.arms[[ k ]] <- list( separate = a, internal = b, file = basename( f ) )
}
cell.arm <- function( fl, mk, arm, bg = "" ) arms[[ paste( "cells", fl, mk, arm, bg, sep = "|" ) ]]
rows <- list(); info <- list()
add <- function( label, fl, own, other, what ) {
  d <- other$spectrum[ ch ] - own$spectrum[ ch ]
  rows[[ length( rows ) + 1 ]] <<- d
  o <- order( abs( d ), decreasing = TRUE )[ 1:4 ]
  info[[ length( info ) + 1 ]] <<- data.frame(
    Sample = label, Dye = fl, Comparison = what, Signal = stats::median( own$pos[ , peak[[ fl ]] ] ),
    Max.percent = 100 * max( abs( d ) ), Angle = spectral.angle.deg( own$spectrum[ ch ], other$spectrum[ ch ] ),
    cos.AF = .cos( d, af ), Largest = paste( ch[ o ], sprintf( "%.2f", 100 * d[ o ] ), collapse = "; " ) )
}
for ( fl in names( peak ) ) {
  for ( mk in c( "CD4", "Gr-1" ) )
    add( paste( mk, "cells" ), fl, cell.arm( fl, mk, "gate", mk ), cell.arm( fl, mk, "internal" ), "internal minus separate" )
  for ( p in names( capture ) )
    add( p, fl, bead.arms[[ paste( p, fl, sep = "|" ) ]]$separate, bead.arms[[ paste( p, fl, sep = "|" ) ]]$internal, "internal minus separate" )
  add( "CD4 cells", fl, cell.arm( fl, "CD4", "gate", "CD4" ), cell.arm( fl, "CD4", "gate", "Gr-1" ), "Gr-1 gate minus own gate" )
}
neg.rows <- do.call( rbind, rows ); neg.info <- do.call( rbind, info )
write.table.csv( cbind( neg.info, 100 * neg.rows ), "Internal_vs_separate_negative.csv", row.names = FALSE )
print( neg.info, digits = 3, row.names = FALSE )

# ---- 4. unmixing ------------------------------------------------------------

panel <- rbind( lib[ fluors.40C, ch ], AF = af )
removed <- character( 0 )
repeat {
  h <- diag( calculate.hotspot.matrix( panel ) )
  h <- h[ !names( h ) %in% keep.dyes ]
  if ( max( h ) <= max.hotspot ) break
  removed <- c( removed, names( which.max( h ) ) )
  panel <- panel[ rownames( panel ) != names( which.max( h ) ), ]
}
cond <- c( panel = calculate.condition.number( panel ),
           without.AF = calculate.condition.number( panel[ rownames( panel ) != "AF", ] ) )
message( nrow( panel ) - 1, " dyes plus AF, condition number ", round( cond[[ 1 ]], 1 ), " (", round( cond[[ 2 ]], 1 ),
         " without AF); removed: ", paste( removed, collapse = ", " ) )

# the cells shown are in a density-based lymphocyte gate; the spectra come from
# the landmark gates
unstained.files <- files.in( file.path( raw.dir, "Purified T cells", "Splenocytes" ), "^E[12] .*\\.fcs$" )
lymphocytes <- define.lymphocyte.gate( read.events( unstained.files, ch, asp ), sc[ 1:2 ] )
sets <- list( Cells = list(
  stained = gated( files.in( file.path( raw.dir, "Splenocytes SA", "Cell-type AF" ), "_CD4-biotin_SA-BV510_" ), lymphocytes ),
  unstained = gated( unstained.files, lymphocytes ),
  correct = cell.arm( "BV510", "CD4", "gate", "CD4" )$spectrum,
  incorrect = cell.arm( "BV510", "CD4", "gate", "Gr-1" )$spectrum ) )
for ( p in names( capture ) ) {
  a <- bead.arms[[ paste( p, "BV510", sep = "|" ) ]]
  sets[[ p ]] <- list( stained = bead.stained[[ paste( p, "BV510", sep = "|" ) ]], unstained = capture[[ p ]],
                       correct = a$separate$spectrum, incorrect = a$internal$spectrum )
}
unmixed <- lapply( sets, function( s ) {
  mats <- lapply( s[ c( "correct", "incorrect" ) ], function( v ) { m <- panel; m[ "BV510", ] <- v[ ch ]; m } )
  u <- lapply( mats, function( m ) list( stained = unmix.ols( s$stained[ , ch ], m ), unstained = unmix.ols( s$unstained[ , ch ], m ) ) )
  keep <- u$correct$stained[ , "BV510" ] > stats::quantile( u$correct$unstained[ , "BV510" ], 0.995 )
  ssi <- do.call( rbind, lapply( names( u ), function( e ) {
    r <- suppressWarnings( calculate.ssi( u[[ e ]]$unstained, u[[ e ]]$stained[ keep, ], "BV510" ) )
    data.frame( Background = e, Channel = y.channels, SSI = r[ y.channels, "SSI" ],
                Shift = apply( u[[ e ]]$stained[ keep, y.channels ], 2, stats::median ) -
                  apply( u[[ e ]]$unstained[ , y.channels ], 2, stats::median ) )
  } ) )
  spread <- calculate.residual.spread( stained.data = s$stained, unstained.data = s$unstained, spectra = mats$correct,
                                       fluorophore = "BV510", peak.channel = "V7-A", asp = asp )
  cols <- c( "BV510", y.channels )
  list( stained = lapply( u, function( x ) x$stained[ keep, cols ] ), unstained = lapply( u, function( x ) x$unstained[ , cols ] ),
        spread = spread$spread[ y.channels ], ssi = ssi, signal = stats::median( u$correct$stained[ keep, "BV510" ] ), n = sum( keep ) )
} )
ssi <- do.call( rbind, lapply( names( unmixed ), function( n ) data.frame( Sample = n, Signal = unmixed[[ n ]]$signal, unmixed[[ n ]]$ssi ) ) )
write.table.csv( ssi, "BV510_unmixing_SSI.csv", row.names = FALSE )
write.table.csv( data.frame( Dye = rownames( panel ) ), "BV510_unmixing_panel.csv", row.names = FALSE )
write.table.csv( data.frame( Matrix = names( cond ), Condition.number = cond ), "BV510_unmixing_condition_numbers.csv", row.names = FALSE )
print( ssi, digits = 3, row.names = FALSE )

saveRDS( list( asp = asp, channels = ch, band.check = band.check, bands = lapply( bands, `[`, c( "x", "fit", "cut" ) ),
               capture.median = cap.med, negative.median = neg.med, background.difference = bg.rel,
               negative.rows = neg.rows, negative.info = neg.info, panel = rownames( panel ), condition = cond, unmixed = unmixed ),
         file.path( output.dir, "cache", "Background_objects.rds" ) )
