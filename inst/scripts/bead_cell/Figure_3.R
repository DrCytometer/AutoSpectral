# =============================================================================
# Figure_3.R  --  Figure 3: Is it autofluorescence/background?
# =============================================================================
#
# AIM
#   Show that different cell types have different backgrounds (AF), that
#   subtracting the wrong background leaves a spectral error that is
#   collinear with AF (tested statistically) and propagates into unmixing,
#   and that a universal (separate unstained) negative fixes this for cells
#   and for compensation beads.
#
# EXPERIMENT
#   2025-01-10, Cytek Aurora 5L (64 detectors), "100% CST" voltages. Mouse
#   splenocytes and BD CompBeads stained with biotinylated anti-CD4, CD19,
#   CD11b, Gr-1 (CD115, CD11c not used: minimal staining on cells / hamster
#   isotype does not bind BD beads) followed by streptavidin (SA) FITC, BV510
#   or PerCP-Cy5.5, so each dye is measured on each cell type.
#
# PANELS (one image file per letter, plus the stitched figure)
#   a  Stained spectra differ by cell type: heatmap of each cell type's
#      spectrum (correct background) minus the CD4 spectrum, per dye; side
#      column = cosine similarity of the difference with the median AF.
#   b  Backgrounds differ by cell type: median unstained spectrum inside each
#      cell type's landmark gate minus that in the CD4 gate (raw units); side
#      column = cosine similarity of each gate's AF with the median AF.
#   c  Subtracting the wrong background: spectrum of each cell type with the
#      CD4 (lymphocyte) or Gr-1 (granulocyte) background, minus the same
#      positive events with their own background (delta); side column =
#      cosine similarity of delta with the median AF and the exact empirical
#      P of the AF-subspace test in d.
#   d  Statistics for c: fraction of each delta lying in the AF subspace
#      (first k uncentered PCs of the unstained cells), bootstrap 95% CI,
#      against the same quantity for every dye in the Aurora reference
#      library (empirical P); cosine with the median AF printed.
#   e  2 x 2 biplots (also saved individually): <biplot.marker>-SA-<biplot.fluor>
#      cells unmixed in a 40-color library panel + AF (41 columns) with the
#      correct (row 1) or wrong-background (row 2) spectrum; x = stained dye,
#      y = AF (column 1) or the panel dye most collinear with delta
#      (column 2). Red = Residual Model spillover-spread boundaries; SSI in
#      the legend.
#   f  Universal negative, cells (CD4, Gr-1): spectrum with (i) the internal
#      negative of the stained file, (ii) unstained cells in the same landmark
#      gate, (iii) kNN scatter-matched unstained cells (no gate), minus the CD4
#      same-gate spectrum; side column = cosine with the median AF.
#   g  Universal negative, BD beads: spectrum with the internal negative
#      (negative beads in the stained tube) minus that with separate unstained
#      capture beads (C7); side column = largest |difference| (% of peak).
#   h  Background of unstained capture (C7) vs negative (C8) BD beads: median
#      spectra (raw units) and their difference.
#
# STRUCTURE OF THE ANALYSIS
#   1. Files: SA-stained cells and beads; unstained splenocytes E1 + E2
#      (pooled; acquired in the same session, same voltages); BD capture (C7)
#      and negative (C8) beads.
#   2. Reading and gates: all files read with read.fcs.clean() (spectral- and
#      scatter-saturated events and doublets removed, as in
#      get.spectra.automated()). One landmark FSC/SSC gate per marker
#      (define.gate.landmarks() procedure: brightest 2000 events in the peak
#      detector of each of its three dye files, densest 70%; gate plots in
#      work/gates); one density gate for all bead files (define.gate.density()).
#   3. Spectra (fig3_extraction.R): legacy-pipeline event selection and rlm
#      slope spectra on explicit event sets (see that file), 500 positive
#      events (asp$positive.n), 1000 negatives (asp$negative.n).
#   4. AF reference: unstained events inside any landmark gate; median
#      spectrum and first k uncentered principal components.
#   5. Collinearity statistics + bootstrap (af_collinearity.R).
#   6. Unmixing (OLS) for e, on cells in a density-based lymphocyte gate
#      (define.lymphocyte.gate()); spread and SSI as in Figure 1.
#   7. Checks: AutoSpectral legacy pipeline (define.flow.control ->
#      clean.controls -> get.fluorophore.spectra, landmark gate, E1 as
#      universal negative) for each correct-background cell spectrum, and the
#      FlowJo-extracted spectra (20250109_*_spectra.csv); cosine similarities
#      written to tables/.
#
# DATA SOURCES (edit below)
#   <proj.dir>/20250109 bead cell experiment/20250110 bead cell controls/Raw/
#      Splenocytes SA/Cell-type AF/*.fcs           SA-stained splenocytes
#      BD Comp SA/Cell-type AF/*.fcs               SA-stained BD beads
#      Purified T cells/Splenocytes/E1 ..., E2 ... unstained splenocytes
#      100% CST voltages/BD beads/C7 ..., C8 ...   unstained capture / negative beads
#   <proj.dir>/20250109 bead cell experiment/20250109_{FITC,BV510,PCP}_spectra.csv
#      (FlowJo spectra, check only)
#   Panel spectra: AutoSpectral inst/extdata/Aurora_spectral_reference_library.csv
#   Laser assignment: AutoSpectral inst/extdata/cytometer_database.csv
#
# OUTPUT
#   <output.dir>/Fig3a_*.png ... Fig3h_*.png (300 dpi), Fig3e_1..4 (single
#   biplots), Figure_3.png, <output.dir>/tables/*.csv, cache/, work/
# =============================================================================

# ---- user settings ----------------------------------------------------------

use.load.all <- FALSE
asp.dir      <- "/Users/oliverburton/Bioinformatics/AutoSpectral"
asp.rcpp.dir <- "/Users/oliverburton/Bioinformatics/AutoSpectralRcpp"

proj.dir   <- Sys.getenv( "BEAD_CELL_DIR", "/Volumes/T7 Shield/Beads vs Cells" )
output.dir <- file.path( Sys.getenv( "BEAD_CELL_OUT", file.path( proj.dir, "Manuscript" ) ), "Figure_3" )
# Helper functions: AutoSpectral inst/scripts/bead_cell/figure_functions/,
# located with system.file() after the package is loaded (devtools::load_all()
# points system.file() at the source copy in asp.dir).

exp.dir  <- file.path( proj.dir, "20250109 bead cell experiment" )
raw.dir  <- file.path( exp.dir, "20250110 bead cell controls", "Raw" )
cell.dir <- file.path( raw.dir, "Splenocytes SA", "Cell-type AF" )
bead.dir <- file.path( raw.dir, "BD Comp SA", "Cell-type AF" )
unstained.cell.files <- file.path(
  raw.dir, "Purified T cells", "Splenocytes",
  c( "E1 Splenocytes_universal_negative_001_Purified T cells.fcs",
     "E2 Splenocytes_universal_negative_002_Purified T cells.fcs" )
)
bead.capture.file  <- file.path( raw.dir, "100% CST voltages", "BD beads",
                                 "C7 BD positive unstained_100% CST voltages.fcs" )
bead.negative.file <- file.path( raw.dir, "100% CST voltages", "BD beads",
                                 "C8 BD negative unstained_100% CST voltages.fcs" )
flowjo.spectra.files <- c(
  "FITC"        = file.path( exp.dir, "20250109_FITC_spectra.csv" ),
  "BV510"       = file.path( exp.dir, "20250109_BV510_spectra.csv" ),
  "PerCP-Cy5.5" = file.path( exp.dir, "20250109_PCP_spectra.csv" )
)

# dyes: library name = file-name tag
fluor.tags <- c( "FITC" = "SA-FITC", "BV510" = "SA-BV510", "PerCP-Cy5.5" = "SA-PCPCy55" )
# markers as labeled in the figure (CD115 and CD11c excluded); Gr-1 (Ly-6G/Ly-6C, clone RB6-8C5)
markers <- c( "CD4", "CD19", "CD11b", "Gr-1" )
# marker label = tag in the file names and FlowJo spectra (Gr-1 is written "Ly-6G" there)
file.tags <- c( "CD4" = "CD4", "CD19" = "CD19", "CD11b" = "CD11b", "Gr-1" = "Ly-6G" )
reference.marker <- "CD4"                       # panels a, b, f: differences vs CD4
background.markers <- c( "CD4", "Gr-1" )        # panel c: lymphocyte / granulocyte backgrounds
universal.negative.markers <- c( "CD4", "Gr-1" )  # panel f
bead.markers <- markers                         # panel g
bead.knn.arm <- FALSE                           # panel g: add kNN-matched capture beads arm

# panel e toggle
biplot.fluor            <- "PerCP-Cy5.5"        # "FITC", "BV510" or "PerCP-Cy5.5"
biplot.marker           <- "CD4"                # stained control shown
biplot.wrong.background <- "Gr-1"               # its wrong background
positive.quantile   <- 0.995
positive.multiplier <- 1

# analysis options
landmark.n.cells    <- 2000
landmark.percentile <- 70
singlet.quantiles   <- c( 0.85, 0.975 )   # read.fcs.clean() doublet removal (package default)
k.neighbors   <- 3L        # kNN scatter matching (clean.controls() default)
n.af.pcs      <- 3L        # AF subspace dimension for the collinearity test
n.boot        <- 1000      # bootstrap replicates per delta
boot.cores    <- max( 1L, parallel::detectCores() - 1L )
spectrum.method <- "rlm"   # "rlm" (package) or "ols"
reuse.cache   <- TRUE
run.pipeline.check <- TRUE # full legacy pipeline check of the correct cell spectra

# 40-color panel (Aurora reference library names): the Figure 1 35-color
# panel with BB515 replaced by FITC (near-identical spectra), plus 5 dyes
# chosen to keep the condition number low. AF is added as the 41st column.
fluors.40C <- c(
  "BUV395", "BUV496", "BUV563", "BUV615", "BUV661", "BUV737", "BUV805",
  "BV421", "BV480", "BV510", "BV570", "BV605", "BV650", "BV711", "BV750", "BV786",
  "FITC", "RB545", "BB630", "RB670", "BB700", "PerCP-Cy5.5", "RB705", "RB744", "RB780",
  "PE", "RY586", "PE-CF594", "PE-Cy5", "RY743", "PE-Cy7",
  "APC", "RR688", "R718", "APC-H7",
  "Spark UV 387", "SBV440", "CF405M", "SBUV540", "SBUV445"
)

# sizes
size.units <- "in"
panel.size <- list(
  a = c( width = 9.0, height = 3.6 ),
  b = c( width = 9.0, height = 2.0 ),
  c = c( width = 9.0, height = 5.0 ),
  d = c( width = 8.0, height = 5.0 ),
  e = c( width = 8.0, height = 8.0 ),
  e1 = c( width = 4.0, height = 4.0 ),
  f = c( width = 9.0, height = 5.0 ),
  g = c( width = 9.0, height = 3.6 ),
  h = c( width = 6.0, height = 4.5 )
)
figure.size <- c( width = 17, height = 24 )
dpi         <- 300
base.size   <- 9

# ---- packages and functions -------------------------------------------------

required.packages <- c( "ggplot2", "cowplot", "ragg", "viridis", "scattermore", "FNN", "scales" )
invisible( lapply( required.packages, library, character.only = TRUE ) )

if ( use.load.all ) {
  devtools::load_all( asp.dir )
  if ( dir.exists( asp.rcpp.dir ) ) devtools::load_all( asp.rcpp.dir )
  extdata.dir <- file.path( asp.dir, "inst", "extdata" )
} else {
  library( AutoSpectral )
  if ( requireNamespace( "AutoSpectralRcpp", quietly = TRUE ) ) library( AutoSpectralRcpp )
  extdata.dir <- system.file( "extdata", package = "AutoSpectral" )
}
cytometer.db <- file.path( extdata.dir, "cytometer_database.csv" )
library.file <- file.path( extdata.dir, "Aurora_spectral_reference_library.csv" )

func.dir <- Sys.getenv( "BEAD_CELL_FUNCTIONS",
                        system.file( "scripts", "bead_cell", "figure_functions", package = "AutoSpectral" ) )
if ( !nzchar( func.dir ) ) stop( "figure_functions not found in the AutoSpectral package (inst/scripts/bead_cell)" )
invisible( lapply( list.files( func.dir, pattern = "\\.R$", full.names = TRUE ), source ) )

work.dir  <- file.path( output.dir, "work" )
table.dir <- file.path( output.dir, "tables" )
cache.dir <- file.path( output.dir, "cache" )
for ( d in c( output.dir, work.dir, table.dir, cache.dir ) )
  if ( !dir.exists( d ) ) dir.create( d, recursive = TRUE )

save.fig.panel <- function( plot, name, size )
  save.panel( plot, name, output.dir, size[[ "width" ]], size[[ "height" ]],
              units = size.units, dpi = dpi )
write.table.csv <- function( x, name, ... )
  utils::write.csv( x, file.path( table.dir, name ), ... )

asp <- get.autospectral.param( cytometer = "Aurora" )

# ---- library, detectors, peak channels --------------------------------------

library.spectra <- as.matrix( utils::read.csv( library.file, check.names = FALSE, row.names = 1 ) )
library.spectra <- library.spectra / apply( library.spectra, 1, max )
spec.ch <- colnames( library.spectra )

missing.fluors <- setdiff( c( names( fluor.tags ), fluors.40C ), rownames( library.spectra ) )
if ( length( missing.fluors ) > 0 )
  stop( "Not in the reference library: ", paste( missing.fluors, collapse = ", " ) )
if ( !biplot.fluor %in% names( fluor.tags ) ) stop( "`biplot.fluor` must be one of ",
                                                   paste( names( fluor.tags ), collapse = ", " ) )
if ( !biplot.fluor %in% fluors.40C ) stop( "`biplot.fluor` must be in fluors.40C" )

peak.channels <- vapply( names( fluor.tags ), function( fl )
  spec.ch[ which.max( library.spectra[ fl, ] ) ], character( 1 ) )
message( "Peak detectors: ", paste( names( peak.channels ), peak.channels, sep = " = ", collapse = ", " ) )

panel.spectra <- library.spectra[ fluors.40C, , drop = FALSE ]

# =============================================================================
# 1-2. Files and gates
# =============================================================================

cell.files <- find.sa.files( cell.dir, unname( file.tags[ markers ] ), fluor.tags )
bead.files <- find.sa.files( bead.dir, unname( file.tags[ bead.markers ] ), fluor.tags )
cell.files$marker <- names( file.tags )[ match( cell.files$marker, file.tags ) ]
bead.files$marker <- names( file.tags )[ match( bead.files$marker, file.tags ) ]
rownames( cell.files ) <- paste( cell.files$fluor, cell.files$marker, sep = "|" )
rownames( bead.files ) <- paste( bead.files$fluor, bead.files$marker, sep = "|" )
for ( f in c( unstained.cell.files, bead.capture.file, bead.negative.file ) )
  if ( !file.exists( f ) ) stop( "File not found: ", f )
write.table.csv( rbind( cbind( particle = "cells", cell.files ), cbind( particle = "beads", bead.files ) ),
                 "Fig3_files.csv", row.names = FALSE )

# cleaned events (read.fcs.clean(): saturated events and doublets removed)
message( "Reading cell files" )
unstained.all <- read.events( unstained.cell.files, spec.ch, asp, singlet.quantiles )
cell.events <- lapply( cell.files$file, read.events, spectral.channels = spec.ch, asp = asp,
                       singlet.quantiles = singlet.quantiles )
names( cell.events ) <- rownames( cell.files )

gate.cache <- file.path( cache.dir, "fig3_gates.rds" )
if ( reuse.cache && file.exists( gate.cache ) ) {
  message( "Reading cached gates: ", gate.cache )
  gates <- readRDS( gate.cache )
} else {
  gates <- list(
    landmark = define.marker.landmark.gates(
      cell.events, cell.files, peak.channels, asp, output.dir = file.path( work.dir, "gates" ),
      n.cells = landmark.n.cells, percentile = landmark.percentile, background = unstained.all ),
    beads = define.bead.density.gate(
      c( bead.files$file, bead.capture.file, bead.negative.file ),
      stage.dir = file.path( work.dir, "staging_beads" ), asp = asp,
      output.dir = file.path( work.dir, "gates" ) )
  )
  saveRDS( gates, gate.cache )
}

# =============================================================================
# 3. Events
# =============================================================================

gate.member <- lapply( gates$landmark, function( g ) in.gate( unstained.all, g, asp ) )
unstained.gated <- lapply( gate.member, function( idx ) unstained.all[ idx, , drop = FALSE ] )
af.events <- unstained.all[ Reduce( `|`, gate.member ), , drop = FALSE ]

stained.cells <- lapply( rownames( cell.files ), function( id ) {
  m <- cell.events[[ id ]]
  m[ in.gate( m, gates$landmark[[ cell.files[ id, "marker" ] ]], asp ), , drop = FALSE ]
} )
names( stained.cells ) <- rownames( cell.files )
# kept for panel e, which uses its own gate
e.stained <- cell.events[[ paste( biplot.fluor, biplot.marker, sep = "|" ) ]]
rm( cell.events ); invisible( gc() )

gate.beads <- function( m ) m[ in.gate( m, gates$beads, asp ), , drop = FALSE ]
stained.beads <- lapply( bead.files$file, function( f )
  gate.beads( read.events( f, spec.ch, asp, singlet.quantiles ) ) )
names( stained.beads ) <- rownames( bead.files )
capture.beads  <- gate.beads( read.events( bead.capture.file, spec.ch, asp, singlet.quantiles ) )
negative.beads <- gate.beads( read.events( bead.negative.file, spec.ch, asp, singlet.quantiles ) )

event.counts <- rbind(
  data.frame( sample = paste0( "Unstained cells, ", names( unstained.gated ), " gate" ),
              events = vapply( unstained.gated, nrow, integer( 1 ) ) ),
  data.frame( sample = "Unstained cells, any landmark gate (AF reference)", events = nrow( af.events ) ),
  data.frame( sample = "Unstained cells, all (kNN pool)", events = nrow( unstained.all ) ),
  data.frame( sample = paste0( "Cells ", names( stained.cells ), ", own gate" ),
              events = vapply( stained.cells, nrow, integer( 1 ) ) ),
  data.frame( sample = paste0( "Beads ", names( stained.beads ), ", bead gate" ),
              events = vapply( stained.beads, nrow, integer( 1 ) ) ),
  data.frame( sample = c( "Capture beads C7, bead gate", "Negative beads C8, bead gate" ),
              events = c( nrow( capture.beads ), nrow( negative.beads ) ) )
)
write.table.csv( event.counts, "Fig3_event_counts.csv", row.names = FALSE )
print( event.counts, row.names = FALSE )

# =============================================================================
# 4. AF reference
# =============================================================================

af <- af.reference( af.events, spec.ch, k = n.af.pcs, seed = asp$bird.seed )
message( "AF PCs, fraction of squared norm: ",
         paste( formatC( af$var.explained, digits = 4, format = "f" ), collapse = ", " ) )
write.table.csv( rbind( AF.median = af$median, af$basis ), "Fig3_AF_reference.csv" )

# =============================================================================
# 5. Spectra
# =============================================================================

spectra.cache <- file.path( cache.dir, sprintf( "fig3_spectra_%s.rds", spectrum.method ) )
if ( reuse.cache && file.exists( spectra.cache ) ) {
  message( "Reading cached spectra: ", spectra.cache )
  arms <- readRDS( spectra.cache )
} else {
  arms <- list()
  run.arm <- function( key, ... ) {
    message( "Spectrum: ", key )
    arms[[ key ]] <<- extract.arm( ..., spectral.channels = spec.ch, asp = asp,
                                   k.neighbors = k.neighbors, method = spectrum.method )
  }

  # cells: own-gate background first (defines the positive events for panel c)
  for ( id in rownames( cell.files ) ) {
    mk <- cell.files[ id, "marker" ]
    fl <- cell.files[ id, "fluor" ]
    pk <- peak.channels[[ fl ]]
    own <- paste( "cells", id, "gate", mk, sep = "|" )
    run.arm( own, stained = stained.cells[[ id ]], peak.channel = pk, mode = "random",
             background = unstained.gated[[ mk ]] )
    for ( bg in setdiff( background.markers, mk ) )
      run.arm( paste( "cells", id, "gate", bg, sep = "|" ),
               stained = stained.cells[[ id ]], peak.channel = pk, mode = "random",
               background = unstained.gated[[ bg ]], pos = arms[[ own ]]$pos )
    if ( mk %in% universal.negative.markers ) {
      run.arm( paste( "cells", id, "internal", "", sep = "|" ),
               stained = stained.cells[[ id ]], peak.channel = pk, mode = "internal" )
      run.arm( paste( "cells", id, "knn", "", sep = "|" ),
               stained = stained.cells[[ id ]], peak.channel = pk, mode = "knn",
               background = unstained.all )
    }
  }

  # beads
  for ( id in rownames( bead.files ) ) {
    pk <- peak.channels[[ bead.files[ id, "fluor" ] ]]
    run.arm( paste( "beads", id, "capture", "", sep = "|" ),
             stained = stained.beads[[ id ]], peak.channel = pk, mode = "random",
             background = capture.beads )
    run.arm( paste( "beads", id, "internal", "", sep = "|" ),
             stained = stained.beads[[ id ]], peak.channel = pk, mode = "internal" )
    if ( bead.knn.arm )
      run.arm( paste( "beads", id, "knn", "", sep = "|" ),
               stained = stained.beads[[ id ]], peak.channel = pk, mode = "knn",
               background = capture.beads )
  }
  saveRDS( arms, spectra.cache )
}

arm.info <- do.call( rbind, lapply( strsplit( names( arms ), "|", fixed = TRUE ), function( p )
  data.frame( particle = p[ 1 ], fluor = p[ 2 ], marker = p[ 3 ], arm = p[ 4 ],
              background = if ( length( p ) > 4 ) p[ 5 ] else "", stringsAsFactors = FALSE ) ) )
arm.info$key <- names( arms )
arm.info$n.pos <- vapply( arms, `[[`, numeric( 1 ), "n.pos" )
arm.info$n.neg <- vapply( arms, `[[`, numeric( 1 ), "n.neg" )
spectra.all <- do.call( rbind, lapply( arms, `[[`, "spectrum" ) )
write.table.csv( cbind( arm.info[ , c( "particle", "fluor", "marker", "arm", "background", "n.pos", "n.neg" ) ],
                        spectra.all ), "Fig3_spectra_all_arms.csv", row.names = FALSE )

key <- function( particle, fluor, marker, arm, background = "" )
  paste( particle, paste( fluor, marker, sep = "|" ), arm, background, sep = "|" )
spec <- function( ... ) arms[[ key( ... ) ]]$spectrum

# =============================================================================
# Panel a: stained spectra by cell type (own background) minus CD4
# =============================================================================

other.markers <- setdiff( markers, reference.marker )
rows.a <- do.call( rbind, lapply( names( fluor.tags ), function( fl ) {
  ref <- spec( "cells", fl, reference.marker, "gate", reference.marker )
  t( vapply( other.markers, function( mk ) spec( "cells", fl, mk, "gate", mk ) - ref,
             numeric( length( spec.ch ) ) ) )
} ) )
rownames( rows.a ) <- paste0( rep( names( fluor.tags ), each = length( other.markers ) ), "  ",
                              rep( other.markers, times = length( fluor.tags ) ) )
colnames( rows.a ) <- spec.ch
cos.a <- apply( rows.a, 1, .cos, b = af$median[ spec.ch ] )

p3a <- plot.difference.heatmap(
  rows.a, group = rep( names( fluor.tags ), each = length( other.markers ) ),
  annot = cos.a, annot.title = "cos(Δ, AF)",
  fill.label = sprintf( "Spectrum − %s spectrum (%% of peak)", reference.marker ),
  title = "Stained spectra differ by cell type (own-gate background)",
  asp = asp, base.size = base.size
)
save.fig.panel( p3a, "Fig3a_cell_type_spectra_vs_CD4", panel.size$a )
write.table.csv( cbind( rows.a, cos.AF = cos.a ), "Fig3a_spectra_minus_CD4.csv" )

# =============================================================================
# Panel b: unstained background in each landmark gate
# =============================================================================

gate.medians <- t( vapply( unstained.gated, function( m ) apply( m[ , spec.ch ], 2, stats::median ),
                           numeric( length( spec.ch ) ) ) )
rows.b <- sweep( gate.medians, 2, gate.medians[ reference.marker, ] )
rownames( rows.b ) <- paste( rownames( gate.medians ), "gate" )
cos.b <- apply( gate.medians, 1, .cos, b = af$median[ spec.ch ] )
names( cos.b ) <- rownames( rows.b )

p3b <- plot.difference.heatmap(
  rows.b, annot = cos.b, annot.title = "cos(AF, median AF)", annot.limits = c( 0.9, 1 ),
  scale.factor = 1e-3,
  fill.label = sprintf( "Median unstained − %s gate (×10³)", reference.marker ),
  title = "Unstained background in each cell type's landmark gate",
  asp = asp, base.size = base.size
)
save.fig.panel( p3b, "Fig3b_unstained_background_by_gate", panel.size$b )
write.table.csv( cbind( gate.medians, n.events = vapply( unstained.gated, nrow, integer( 1 ) ),
                        cos.median.AF = cos.b ), "Fig3b_unstained_gate_medians.csv" )

# =============================================================================
# Panels c, d: wrong background, collinearity with AF
# =============================================================================

cases <- do.call( rbind, lapply( names( fluor.tags ), function( fl )
  do.call( rbind, lapply( markers, function( mk )
    do.call( rbind, lapply( setdiff( background.markers, mk ), function( bg )
      data.frame( fluor = fl, marker = mk, background = bg, stringsAsFactors = FALSE ) ) ) ) ) ) )
cases$case <- sprintf( "%s+, %s bg", cases$marker, cases$background )
cases$id <- paste( cases$fluor, cases$case, sep = "  " )

delta.c <- t( vapply( seq_len( nrow( cases ) ), function( i ) {
  spec( "cells", cases$fluor[ i ], cases$marker[ i ], "gate", cases$background[ i ] ) -
    spec( "cells", cases$fluor[ i ], cases$marker[ i ], "gate", cases$marker[ i ] )
}, numeric( length( spec.ch ) ) ) )
dimnames( delta.c ) <- list( cases$id, spec.ch )

coll <- lapply( seq_len( nrow( cases ) ), function( i )
  af.collinearity( delta.c[ i, ], af, library.spectra, panel.spectra, stained = cases$fluor[ i ] ) )
names( coll ) <- cases$id

boot.cache <- file.path( cache.dir, sprintf( "fig3_bootstrap_%s_%d.rds", spectrum.method, n.boot ) )
if ( reuse.cache && file.exists( boot.cache ) ) {
  message( "Reading cached bootstrap: ", boot.cache )
  boot <- readRDS( boot.cache )
} else {
  boot <- lapply( seq_len( nrow( cases ) ), function( i ) {
    message( "Bootstrap (", n.boot, "): ", cases$id[ i ] )
    own   <- arms[[ key( "cells", cases$fluor[ i ], cases$marker[ i ], "gate", cases$marker[ i ] ) ]]
    wrong <- arms[[ key( "cells", cases$fluor[ i ], cases$marker[ i ], "gate", cases$background[ i ] ) ]]
    bootstrap.delta( own$pos, own$neg, wrong$neg, peak.channels[[ cases$fluor[ i ] ]], spec.ch, asp,
                     n.boot = n.boot, method = spectrum.method, cores = boot.cores, seed = asp$bird.seed )
  } )
  names( boot ) <- cases$id
  saveRDS( boot, boot.cache )
}

stats.c <- cbind(
  cases[ , c( "fluor", "marker", "background", "case" ) ],
  do.call( rbind, lapply( cases$id, function( id ) {
    x <- coll[[ id ]]
    data.frame(
      cos.af = x$cos.af, r2.af = x$r2.af, p.value = x$p.value,
      library.r2.median = x$null.median, n.library = length( x$null.r2 ),
      rank.af.among.panel = x$rank.af, n.compared = x$n.compared,
      most.collinear = x$most.collinear, cos.most.collinear = x$cos.most.collinear,
      t( af.collinearity.ci( boot[[ id ]], af ) )
    )
  } ) )
)
rownames( stats.c ) <- NULL
write.table.csv( stats.c, "Fig3cd_AF_collinearity_stats.csv", row.names = FALSE )
write.table.csv( delta.c, "Fig3c_wrong_background_delta.csv" )
print( stats.c[ , c( "fluor", "case", "cos.af", "cos.af.lo", "cos.af.hi", "r2.af", "r2.af.lo",
                     "r2.af.hi", "p.value", "rank.af.among.panel", "most.collinear" ) ], digits = 3 )

p3c <- plot.difference.heatmap(
  delta.c, group = cases$fluor,
  annot = stats::setNames( stats.c$cos.af, cases$id ),
  annot.text = stats::setNames( sprintf( "%.2f, %s", stats.c$cos.af, .fmt.p( stats.c$p.value ) ),
                                cases$id ),
  annot.title = "cos(Δ, AF); empirical P (d)", rel.width.annot = 0.24,
  fill.label = "Wrong − own background (% of peak)",
  title = "Subtracting another cell type's background",
  asp = asp, base.size = base.size
)
save.fig.panel( p3c, "Fig3c_wrong_background_delta", panel.size$c )

null.d <- do.call( rbind, lapply( names( fluor.tags ), function( fl ) {
  id <- cases$id[ cases$fluor == fl ][ 1 ]
  data.frame( fluor = fl, r2 = coll[[ id ]]$null.r2 )
} ) )
p3d <- plot.af.collinearity( stats.c, null.d, k = n.af.pcs, var.explained = af$var.explained,
                             base.size = base.size )
save.fig.panel( p3d, "Fig3d_AF_collinearity", panel.size$d )

# =============================================================================
# Panel e: unmixing with the wrong-background spectrum
# =============================================================================

e.id <- paste( biplot.fluor, sprintf( "%s+, %s bg", biplot.marker, biplot.wrong.background ), sep = "  " )
if ( !e.id %in% cases$id ) stop( "No panel-c case for ", e.id )
mc.fluor <- coll[[ e.id ]]$most.collinear
message( "Panel e: most collinear panel dye with delta (", e.id, "): ", mc.fluor,
         sprintf( " (cos %.3f); AF cos %.3f, rank %d of %d", coll[[ e.id ]]$cos.most.collinear,
                  coll[[ e.id ]]$cos.af, coll[[ e.id ]]$rank.af, coll[[ e.id ]]$n.compared ) )

e.matrices <- list(
  correct   = build.panel.matrix( library.spectra, fluors.40C, af$median, biplot.fluor,
                                  spec( "cells", biplot.fluor, biplot.marker, "gate", biplot.marker ) ),
  incorrect = build.panel.matrix( library.spectra, fluors.40C, af$median, biplot.fluor,
                                  spec( "cells", biplot.fluor, biplot.marker, "gate", biplot.wrong.background ) )
)
# the cells shown are in a density-based lymphocyte gate; the spectra come from
# the landmark gates
gate.lymphocytes <- define.lymphocyte.gate( unstained.all, asp$default.scatter.parameter[ 1:2 ] )
write.table.csv( as.data.frame( gate.lymphocytes ), "Fig3e_lymphocyte_gate.csv", row.names = FALSE )
e.res <- wrong.background.biplots(
  stained.raw   = e.stained[ in.gate( e.stained, gate.lymphocytes, asp ), , drop = FALSE ],
  unstained.raw = unstained.all[ in.gate( unstained.all, gate.lymphocytes, asp ), , drop = FALSE ],
  matrices = e.matrices, fluorophore = biplot.fluor, peak.channel = peak.channels[[ biplot.fluor ]],
  y.channels = c( "AF", mc.fluor ), asp = asp, marker = biplot.marker,
  wrong.background = biplot.wrong.background,
  positive.quantile = positive.quantile, positive.multiplier = positive.multiplier,
  positive.color = manuscript.colors()$particle[[ "Cells" ]]
)
message( "Condition numbers (41 columns): correct = ", e.res$condition.number[[ "correct" ]],
         ", incorrect = ", e.res$condition.number[[ "incorrect" ]],
         "; panel without AF = ", calculate.condition.number( panel.spectra ) )
write.table.csv( cbind( e.res$ssi, fluorophore = biplot.fluor, marker = biplot.marker,
                        wrong.background = biplot.wrong.background,
                        n.positive = e.res$n.positive ),
                 sprintf( "Fig3e_%s_SSI.csv", gsub( "[^A-Za-z0-9.-]", "", biplot.fluor ) ), row.names = FALSE )
write.table.csv(
  data.frame( matrix = c( names( e.res$condition.number ), "panel without AF" ),
              condition.number = c( e.res$condition.number, calculate.condition.number( panel.spectra ) ) ),
  "Fig3e_condition_numbers.csv", row.names = FALSE )
write.table.csv( data.frame( Channel = names( e.res$spread$spread ), Spread = e.res$spread$spread,
                             Intercept = e.res$spread$intercept ),
                 sprintf( "Fig3e_%s_residual_spread.csv", gsub( "[^A-Za-z0-9.-]", "", biplot.fluor ) ),
                 row.names = FALSE )

e.order <- c( paste( "correct", "AF", sep = "|" ), paste( "correct", mc.fluor, sep = "|" ),
              paste( "incorrect", "AF", sep = "|" ), paste( "incorrect", mc.fluor, sep = "|" ) )
fl.tag <- gsub( "[^A-Za-z0-9.-]", "", biplot.fluor )
for ( i in seq_along( e.order ) )
  save.fig.panel( e.res$plots[[ e.order[ i ] ]],
                  sprintf( "Fig3e_%d_%s_%s_%s", i, fl.tag, sub( "\\|.*", "", e.order[ i ] ),
                           gsub( "[^A-Za-z0-9.-]", "", sub( ".*\\|", "", e.order[ i ] ) ) ),
                  panel.size$e1 )
p3e <- cowplot::plot_grid( plotlist = e.res$plots[ e.order ], ncol = 2, align = "hv", axis = "tblr" )
save.fig.panel( p3e, sprintf( "Fig3e_%s_biplots", fl.tag ), panel.size$e )

# =============================================================================
# Panel f: universal negative, cells
# =============================================================================

f.arms <- c( internal = "Internal negative", gate = "Unstained, same gate", knn = "Unstained, kNN" )
rows.f <- list(); lab.f <- character( 0 ); grp.f <- character( 0 )
for ( fl in names( fluor.tags ) ) {
  ref <- spec( "cells", fl, reference.marker, "gate", reference.marker )
  for ( mk in universal.negative.markers ) for ( a in names( f.arms ) ) {
    s <- if ( a == "gate" ) spec( "cells", fl, mk, "gate", mk ) else spec( "cells", fl, mk, a, "" )
    rows.f[[ length( rows.f ) + 1 ]] <- s - ref
    lab.f <- c( lab.f, sprintf( "%s  %s, %s", fl, mk, f.arms[[ a ]] ) )
    grp.f <- c( grp.f, fl )
  }
}
rows.f <- do.call( rbind, rows.f ); dimnames( rows.f ) <- list( lab.f, spec.ch )
cos.f <- apply( rows.f, 1, function( v ) if ( all( abs( v ) < 1e-12 ) ) NA_real_ else .cos( v, af$median[ spec.ch ] ) )
txt.f <- ifelse( is.na( cos.f ), "ref", formatC( cos.f, digits = 2, format = "f" ) )
names( txt.f ) <- lab.f

p3f <- plot.difference.heatmap(
  rows.f, group = grp.f, annot = cos.f, annot.text = txt.f, annot.title = "cos(Δ, AF)",
  fill.label = sprintf( "Spectrum − %s same-gate spectrum (%% of peak)", reference.marker ),
  title = "Cells: internal versus separate unstained negative",
  asp = asp, base.size = base.size
)
save.fig.panel( p3f, "Fig3f_universal_negative_cells", panel.size$f )
write.table.csv( cbind( rows.f, cos.AF = cos.f ), "Fig3f_universal_negative_cells.csv" )

# =============================================================================
# Panels g, h: universal negative, BD beads
# =============================================================================

capture.median  <- apply( capture.beads[ , spec.ch ], 2, stats::median )
negative.median <- apply( negative.beads[ , spec.ch ], 2, stats::median )
bead.bg.diff <- capture.median - negative.median

g.arms <- c( internal = "Internal negative", if ( bead.knn.arm ) c( knn = "Capture beads, kNN" ) )
rows.g <- list(); lab.g <- character( 0 ); grp.g <- character( 0 )
for ( fl in names( fluor.tags ) ) for ( mk in bead.markers ) for ( a in names( g.arms ) ) {
  rows.g[[ length( rows.g ) + 1 ]] <- spec( "beads", fl, mk, a, "" ) - spec( "beads", fl, mk, "capture", "" )
  lab.g <- c( lab.g, sprintf( "%s  %s, %s", fl, mk, g.arms[[ a ]] ) )
  grp.g <- c( grp.g, fl )
}
rows.g <- do.call( rbind, rows.g ); dimnames( rows.g ) <- list( lab.g, spec.ch )
# cosine with the cell AF is not meaningful for beads; the side column gives
# the largest absolute difference (% of peak) instead
max.g <- apply( abs( rows.g ), 1, max ) * 100
cos.g <- apply( rows.g, 1, .cos, b = bead.bg.diff[ spec.ch ] )

p3g <- plot.difference.heatmap(
  rows.g, group = grp.g, annot = max.g,
  annot.text = stats::setNames( formatC( max.g, digits = 2, format = "f" ), lab.g ),
  annot.title = "max |Δ| (%)", annot.limits = c( -1, 1 ) * max( max.g, 1e-6 ),
  fill.label = "Internal − capture-bead negative (% of peak)",
  title = "BD beads: internal negative versus unstained capture beads",
  asp = asp, base.size = base.size
)
save.fig.panel( p3g, "Fig3g_universal_negative_beads", panel.size$g )
write.table.csv( cbind( rows.g, max.abs.delta.pct = max.g, cos.C7.minus.C8 = cos.g ),
                 "Fig3g_universal_negative_beads.csv" )
# background of the negatives actually used (peak detector), for the legend
bead.neg.peak <- do.call( rbind, lapply( rownames( bead.files ), function( id ) {
  pk <- peak.channels[[ bead.files[ id, "fluor" ] ]]
  data.frame( fluor = bead.files[ id, "fluor" ], marker = bead.files[ id, "marker" ], peak.channel = pk,
              internal.negative.median = stats::median( arms[[ key( "beads", bead.files[ id, "fluor" ],
                                                        bead.files[ id, "marker" ], "internal" ) ]]$neg[ , pk ] ),
              capture.C7.median = capture.median[[ pk ]], negative.C8.median = negative.median[[ pk ]],
              positive.median = stats::median( arms[[ key( "beads", bead.files[ id, "fluor" ],
                                               bead.files[ id, "marker" ], "capture" ) ]]$pos[ , pk ] ) )
} ) )
write.table.csv( bead.neg.peak, "Fig3g_bead_negative_backgrounds_peak.csv", row.names = FALSE )

p3h <- spectral.mismatch.plot(
  ref.spectrum = capture.median, test.spectrum = negative.median,
  ref.label = "Capture beads (C7)", test.label = "Negative beads (C8)",
  title = "Unstained BD bead backgrounds (medians)",
  fluorophore.colors = c( manuscript.colors()$bead[[ "BD" ]], manuscript.colors()$negative ),
  line.width = 0.5, point.size = 0.7, asp = asp, normalization = "none",
  show.cosine = TRUE, label.every = NULL, label.angle = 90, trace.labels = FALSE,
  y.label = "Intensity", diff.label = "Capture beads (C7) \u2212 Negative beads (C8)",
  legend.position = "top", legend.title = NULL, bar.line.width = 0.15, show.laser.key = TRUE, base.size = base.size,
  axis.text.size = 5.5, save = FALSE
)
save.fig.panel( p3h, "Fig3h_bead_backgrounds", panel.size$h )
write.table.csv( rbind( Capture.C7 = capture.median, Negative.C8 = negative.median,
                        Difference = bead.bg.diff ), "Fig3h_bead_background_medians.csv" )

# =============================================================================
# Checks: legacy pipeline and FlowJo
# =============================================================================

check.rows <- list()

# FlowJo spectra (percent of peak); rows "Cells_CD4", "BD_Ly6G", ...
for ( fl in names( flowjo.spectra.files ) ) {
  fj <- utils::read.csv( flowjo.spectra.files[[ fl ]], check.names = FALSE )
  rownames( fj ) <- fj[ , 1 ]
  fj <- as.matrix( fj[ , -1 ] )
  if ( !all( spec.ch %in% colnames( fj ) ) ) {
    if ( ncol( fj ) != length( spec.ch ) ) stop( "Unexpected detector columns in ", flowjo.spectra.files[[ fl ]] )
    colnames( fj ) <- spec.ch                   # same 64 detectors, same order
  }
  for ( mk in markers ) {
    fj.mk <- gsub( "-", "", file.tags[[ mk ]] )
    for ( pt in c( "Cells", "BD" ) ) {
      r <- paste( pt, fj.mk, sep = "_" )
      if ( !r %in% rownames( fj ) ) next
      ours <- if ( pt == "Cells" ) list( "own-gate unstained" = spec( "cells", fl, mk, "gate", mk ) ) else
        list( "capture beads" = spec( "beads", fl, mk, "capture", "" ),
              "internal negative" = spec( "beads", fl, mk, "internal", "" ) )
      for ( nm in names( ours ) )
        check.rows[[ length( check.rows ) + 1 ]] <- data.frame(
          check = "FlowJo", particle = pt, fluor = fl, marker = mk, arm = nm,
          cosine = .cos( ours[[ nm ]][ spec.ch ], fj[ r, spec.ch ] ) )
    }
  }
}

# full legacy pipeline, correct background (landmark gate, E1 as universal negative)
if ( run.pipeline.check ) {
  pipe.cache <- file.path( cache.dir, "fig3_pipeline_check.rds" )
  pipe <- if ( reuse.cache && file.exists( pipe.cache ) ) readRDS( pipe.cache ) else {
    res <- lapply( rownames( cell.files ), function( id ) {
      fl <- cell.files[ id, "fluor" ]; mk <- cell.files[ id, "marker" ]
      lab <- paste0( "chk", gsub( "[^A-Za-z0-9]", "", mk ), gsub( "[^A-Za-z0-9]", "", fl ) )
      tryCatch(
        extract.reference.spectrum(
          stained.files = c( "0.5" = cell.files[ id, "file" ] ),
          unstained.file = unstained.cell.files[ 1 ],
          spectrum.from = "0.5", fluorophore = fl, peak.channel = peak.channels[[ fl ]],
          particle.type = "cells", asp = asp,
          work.dir = file.path( work.dir, "pipeline_check" ), label = lab,
          gate = gates$landmark[[ mk ]], verbose = FALSE
        )$spectrum,
        error = function( e ) { message( "Pipeline check failed for ", id, ": ", conditionMessage( e ) ); NULL }
      )
    } )
    names( res ) <- rownames( cell.files )
    saveRDS( res, pipe.cache )
    res
  }
  for ( id in names( pipe ) ) {
    if ( is.null( pipe[[ id ]] ) ) next
    fl <- cell.files[ id, "fluor" ]; mk <- cell.files[ id, "marker" ]
    check.rows[[ length( check.rows ) + 1 ]] <- data.frame(
      check = "AutoSpectral legacy pipeline", particle = "Cells", fluor = fl, marker = mk,
      arm = "own-gate unstained",
      cosine = .cos( spec( "cells", fl, mk, "gate", mk )[ spec.ch ], pipe[[ id ]][ 1, spec.ch ] ) )
  }
}
checks <- do.call( rbind, check.rows )
write.table.csv( checks, "Fig3_checks_FlowJo_pipeline.csv", row.names = FALSE )
print( checks, digits = 4, row.names = FALSE )

# =============================================================================
# Stitched figure
# =============================================================================

lab.size <- 14
h <- function( p ) panel.size[[ p ]][[ "height" ]]
w <- function( p ) panel.size[[ p ]][[ "width" ]]
row1 <- cowplot::plot_grid( p3a, p3b, labels = c( "a", "b" ), ncol = 1,
                            rel_heights = c( h( "a" ), h( "b" ) ), label_size = lab.size )
row2 <- cowplot::plot_grid( p3c, p3d, labels = c( "c", "d" ), ncol = 2,
                            rel_widths = c( w( "c" ), w( "d" ) ), label_size = lab.size )
row3 <- cowplot::plot_grid( p3e, p3f, labels = c( "e", "f" ), ncol = 2,
                            rel_widths = c( w( "e" ), w( "f" ) ), label_size = lab.size )
row4 <- cowplot::plot_grid( p3g, p3h, labels = c( "g", "h" ), ncol = 2,
                            rel_widths = c( w( "g" ), w( "h" ) ), label_size = lab.size )
figure.3 <- cowplot::plot_grid(
  row1, row2, row3, row4, ncol = 1,
  rel_heights = c( h( "a" ) + h( "b" ), max( h( "c" ), h( "d" ) ),
                   max( h( "e" ), h( "f" ) ), max( h( "g" ), h( "h" ) ) )
)

save.panel( figure.3, "Figure_3", output.dir, figure.size[[ "width" ]], figure.size[[ "height" ]],
            units = size.units, dpi = dpi )

# =============================================================================
# Objects for Manuscript_figures.R
# =============================================================================

gate.points <- lapply( markers, function( mk ) {
  ids <- rownames( cell.files )[ cell.files$marker == mk ]
  sc <- asp$default.scatter.parameter
  do.call( rbind, lapply( ids, function( id ) {
    m <- stained.cells[[ id ]]
    if ( is.null( m ) ) return( NULL )
    m[ utils::head( order( m[ , peak.channels[[ cell.files[ id, "fluor" ] ]] ], decreasing = TRUE ),
                    landmark.n.cells ), sc, drop = FALSE ]
  } ) )
} )
names( gate.points ) <- markers
set.seed( asp$bird.seed )
saveRDS( list(
  asp = asp, spec.ch = spec.ch, rows.a = rows.a, cos.a = cos.a, rows.b = rows.b, cos.b = cos.b,
  delta.c = delta.c, stats.c = stats.c, null.d = null.d, n.af.pcs = n.af.pcs,
  var.explained = af$var.explained, e.plot.args = e.res$plot.args, e.order = e.order, e.ssi = e.res$ssi,
  rows.f = rows.f, cos.f = cos.f, txt.f = txt.f, grp.f = grp.f, rows.g = rows.g, max.g = max.g, grp.g = grp.g,
  capture.median = capture.median, negative.median = negative.median, checks = checks,
  gates = gates$landmark, gate.points = gate.points, gate.lymphocytes = gate.lymphocytes,
  unstained.scatter = unstained.all[ sample( nrow( unstained.all ), min( 5e4, nrow( unstained.all ) ) ),
                                     asp$default.scatter.parameter ] ),
  file.path( output.dir, "cache", "Figure_3_objects.rds" ) )
