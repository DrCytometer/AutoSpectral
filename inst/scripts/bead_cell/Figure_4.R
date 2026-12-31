# =============================================================================
# Figure_4.R  --  Figure 4: Is it the fluorophores?
# =============================================================================
#
# AIM
#   Test whether the bead-vs-cell spectral mismatch depends on properties of
#   the fluorophore itself: its chemical class, how variable its spectrum is
#   within a single-stained control, how spread out ("messy") its spectrum is
#   across the detectors, and its emission wavelength; and show that a
#   variable, mismatched dye gives unmixing error when bead-derived spectra
#   are used, whereas a consistent dye does not.
#
# ERROR METRIC
#   Spectral angle (degrees) between the cell- and bead-derived spectrum of
#   each fluorophore (AutoSpectral assess.mismatch.angle(), as in Figure 2),
#   analysed as log2(angle).
#
# PANELS (one image file per letter, plus the stitched figure)
#   a  Spectral angle by dye class, boxes split by bead type (one point per
#      fluorophore and bead type), one facet per cytometer; below, forest plot
#      of the fold difference in angle of each class vs small-molecule dyes,
#      per cytometer and pooled. `fig4a.beads` restricts a to some bead types
#      (e.g. "BD"), for both the plot and the statistics.
#   b  Within-control spectral variability by dye class, cells and each bead
#      type side by side, one facet per cytometer; below, fold difference vs
#      small-molecule dyes for cells and for beads.
#   c  Spectral angle vs bead and cell variability (each point = one
#      fluorophore x bead type x cytometer); below, fold change in angle per
#      doubling of each variability, adjusted for the other.
#   d  Spectral angle vs spectral messiness of the cell spectrum (participation
#      ratio / n detectors, (sum x)^2 / (n sum x^2); negative values set to 0);
#      below, fold change in angle per doubling of messiness. The L-infinity
#      score (||x||_1 / (n ||x||_inf)) is kept as an alternative panel
#      (`messiness.score`).
#   e  FACSDiscover A8, lymphocyte-gated single-stained cells unmixed in a
#      35-color panel + AF, with the stained dye's spectrum taken from cells
#      or from each bead type (one color per spectrum; unstained cells black).
#      Left: BB700 (variable, large mismatch); right: BB515 (consistent,
#      small mismatch). x = stained dye; y = channel with the largest |SSI|
#      over the bead-spectrum unmixings; red = spillover-spread boundaries;
#      SSI per unmixing in the legend. Same biexponential axes in both plots.
#   f  Spectral angle vs nominal emission peak (log scale by default); below,
#      fold change in angle per doubling of emission wavelength (or per 100 nm
#      with `emission.scale = "linear"`). AIC of the two scales is tabulated.
#   g  (Noise_corrected only; saved as its own file, not in Figure_4.png)
#      Fraction of each bead-cell difference along the learnt directions of
#      variation of the cell and of the bead control, against the same
#      fraction for the other fluorophores' differences.
#
# COLOURS (RColorBrewer; shared by all figures, figure_functions/figure_palettes.R)
#   Particle types: "Set1" for the bead types, cells gray (panels a-c, e).
#   Dye classes: "Dark2" (panels d, f). Forest plots: black (or cells gray /
#   beads black in b), since the terms are labeled on the axis.
#
# STRUCTURE OF THE ANALYSIS
#   1. Angles: Comparison[[ bead ]]$Angle from each cytometer's results file,
#      checked against assess.mismatch.angle() (load.bead.angles(), Figure 2).
#   2. Fluorophore properties:
#        class      `class` column of AutoSpectral's fluorophore_database.csv
#                   (names matched through its synonyms) + `class.overrides`;
#        variability `variability.metric = "Noise_corrected"` (default):
#                   spectral variation beyond detector noise, in degrees
#                   (learn.variant.terms() var.angle, after one
#                   estimate.noise.model.multi() per cytometer: kappa shared,
#                   BD kept out of kappa, sigma0 per particle type, Xenith
#                   left out; load.noise.corrected.variability());
#                   or an assess.variability() column (e.g. the earlier
#                   "Denoised_rSD") on the stored spectral variants;
#        alignment  fraction of the bead-cell difference (orthogonal to the
#                   cell spectrum) along the learnt variant shapes of the cell
#                   and of the bead control, vs the other fluorophores'
#                   differences (variation.alignment(); panel g, tables);
#        messiness  from each cytometer's cell reference spectrum;
#        emission   nominal.wavelength in fluorophore_database.csv.
#   3. Mixed models on log2 scale (fig4_stats.R), fixed cytometer x bead
#      effect (Group), random intercepts for fluorophore and
#      fluorophore:cytometer (only where repeated):
#        a, b  class contrasts vs `reference.class`, per cytometer (Holm within
#              cytometer) and pooled (Holm); classes with < `min.class.fluors`
#              fluorophores are shown but not tested; LRT for class and
#              class x cytometer.
#        c     log2A ~ log2(bead variability) + log2(cell variability) + Group + RE
#        d     log2A ~ log2(messiness) + Group + RE
#        f     log2A ~ log2(emission) [or emission/100 nm] + Group + RE
#      Per-cytometer versions fitted to each cytometer separately.
#   4. Panel e: density-based lymphocyte gate drawn on the unstained A8 cells
#      (define.lymphocyte.gate(), doublets removed);
#      35-color panel of A8 cell spectra (Figure 1 list with `panel.remove`
#      swapped for `panel.add`; candidates ranked by condition number with
#      suggest.panel.swaps()); AF row = median of the gated unstained cells;
#      the stained dye's row replaced by the cell or bead spectrum
#      (Extraction[[ particle ]]$spectra); OLS unmixing; positive events =
#      above `positive.multiplier` x 99.5th percentile of unmixed unstained
#      cells (cell unmixing), so the same events are shown for every spectrum;
#      SSI with calculate.ssi(); spread from the Residual Model
#      (calculate.residual.spread(), cell matrix).
#
# DATA SOURCES (edit below)
#   <proj.dir>/20260130 beads cells/results_lymphocyte_20261229/
#       <aurora|a8|id7000|xenith>/bead_cell_comparison_results.rds
#     produced by Experiment_1_spectra.R
#     (legacy pipeline, density gating; BUV615/BUV737 labels corrected)
#   AutoSpectral inst/extdata/fluorophore_database.csv
#   Noise-corrected variation: the particle folders of particle.dirs (FCS
#     files + fcs_control_file.csv, as in Experiment_1_spectra.R);
#     cached in <output.dir>/work/variant_terms/
#   Panel e: <proj.dir>/20260130 beads cells/20260203_A8_data/Admin/
#       Oliver 030226/Plate_Cells (FCS files + fcs_control_file.csv)
#
# PACKAGES
#   ggplot2, cowplot, ragg, RColorBrewer, lme4, lmerTest, emmeans,
#   scattermore, FNN (+ AutoSpectral, AutoSpectralRcpp)
#
# OUTPUT
#   <output.dir>/Fig4a_*.png ... Fig4f_*.png (300 dpi), Figure_4.png,
#   <output.dir>/tables/*.csv
# =============================================================================

# ---- user settings ----------------------------------------------------------

# Package: devtools::load_all() on the dev copy (TRUE) or library(AutoSpectral)
use.load.all <- FALSE
asp.dir      <- "/Users/oliverburton/Bioinformatics/AutoSpectral"
asp.rcpp.dir <- "/Users/oliverburton/Bioinformatics/AutoSpectralRcpp"

proj.dir    <- Sys.getenv( "BEAD_CELL_DIR", "/Volumes/T7 Shield/Beads vs Cells" )
output.dir  <- file.path( Sys.getenv( "BEAD_CELL_OUT", file.path( proj.dir, "Manuscript" ) ), "Figure_4" )
# Helper functions: AutoSpectral inst/scripts/bead_cell/figure_functions/,
# located with system.file() after the package is loaded (devtools::load_all()
# points system.file() at the source copy in asp.dir).

expt.dir    <- file.path( proj.dir, "20260130 beads cells" )
results.dir <- Sys.getenv( "BEAD_CELL_RESULTS", file.path( expt.dir, "results_lymphocyte_20261229" ) )

cytometers <- list(
  Aurora = list( results = "aurora", asp = "aurora" ),
  A8     = list( results = "a8",     asp = "discover" ),
  ID7000 = list( results = "id7000", asp = "id7000" ),
  Xenith = list( results = "xenith", asp = "xenith" )
)
cytometer.order <- names( cytometers )

# Particle folders (as in Experiment_1_spectra.R), for the noise model
# and variant terms of the noise-corrected variation
aurora.raw <- file.path( expt.dir, "Aurora Oliver Burton 30th January 2026", "Raw" )
a8.raw     <- file.path( expt.dir, "20260203_A8_data", "Admin", "Oliver 030226" )
id7000.raw <- file.path( expt.dir, "Oliver 30012026 ID7000" )
xenith.raw <- file.path( expt.dir, "Oliver Burton 30th January 2026 Xenith" )
particle.dirs <- list(
  Aurora = c( Cells       = file.path( aurora.raw, "Cells", "Group_001" ),
              UltraComp   = file.path( aurora.raw, "UltraComp", "Group_001" ),
              BioLegend   = file.path( aurora.raw, "BioLegend", "Group_001" ),
              BD          = file.path( aurora.raw, "BD Beads", "Group_001" ),
              SpectraComp = file.path( aurora.raw, "Spectracomps", "Group_001" ) ),
  A8     = c( Cells             = file.path( a8.raw, "Plate_Cells" ),
              UltraComp         = file.path( a8.raw, "Plate_UltraComp" ),
              BioLegend         = file.path( a8.raw, "Plate_BioLegend" ),
              BD                = file.path( a8.raw, "Plate_BD Beads" ),
              SpectraComp       = file.path( a8.raw, "Plate_Spectracomps" ),
              UltraCompSpectral = file.path( a8.raw, "Plate_UltraComp Spectral" ) ),
  ID7000 = c( Cells       = file.path( id7000.raw, "Cells", "Single Positive Controls" ),
              BD          = file.path( id7000.raw, "BD Beads", "Single Positive Controls" ),
              SpectraComp = file.path( id7000.raw, "Spectracomps", "Single Positive Controls" ) ),
  Xenith = c( Cells       = file.path( xenith.raw, "Cells" ),
              BD          = file.path( xenith.raw, "BD Beads" ),
              SpectraComp = file.path( xenith.raw, "Spectracomps" ),
              BioLegend   = file.path( xenith.raw, "BioLegend" ),
              UltraComp   = file.path( xenith.raw, "UltraComp" ) )
)

# Bead types (as in Figure_2.R)
bead.order  <- c( "BD", "UltraComp", "UltraCompSpectral", "BioLegend", "SpectraComp" )
bead.labels <- c( BD = "BD", UltraComp = "UltraComp", UltraCompSpectral = "UltraComp Spectral",
                  BioLegend = "BioLegend", SpectraComp = "SpectraComp" )
particle.order  <- c( "Cells", bead.order )
particle.labels <- c( Cells = "Cells", bead.labels )

# Colours: set once for the whole manuscript in figure_functions/figure_palettes.R
# (bead types "Set1", cells gray, dye classes "Dark2", cytometers "Set2")

# Fluorophores excluded everywhere (NULL = none; BUV615 and BUV737 were
# excluded until their swapped labels were corrected, 6 Dec 2026)
exclude.fluorophores <- NULL
recompute.check      <- TRUE      # verify stored angles / variabilities

# Dye classes
# classes are read from the package's fluorophore_database.csv; optional
# overrides, e.g. c( BV480 = "Brilliant_tandem" ) (NULL = none)
class.overrides <- NULL
class.order     <- c( "Small", "Brilliant", "Brilliant_tandem", "Real", "Protein", "Protein_tandem" )
class.labels    <- c( Small = "Small molecule", Brilliant = "Brilliant polymer",
                      Brilliant_tandem = "Brilliant tandem", Real = "Real",
                      Protein = "Protein", Protein_tandem = "Protein tandem" )
reference.class  <- "Small"
min.class.fluors <- 3             # classes with fewer fluorophores: shown, not tested

# Panel a: bead types used (NULL = all; e.g. "BD" = BD beads only, plot and statistics)
fig4a.beads <- NULL

# Fluorophore properties
# "Noise_corrected": spectral variation beyond detector noise (degrees,
# learn.variant.terms() var.angle); or a column of assess.variability(),
# e.g. "Denoised_rSD" (the earlier metric)
variability.metric <- "Noise_corrected"
variant.terms.dir  <- file.path( output.dir, "work", "variant_terms" )   # cache, per cytometer x particle
variant.terms.refit <- FALSE           # TRUE after re-running the bead-cell analysis (or delete the cache)
var.zero.rule      <- "floor"          # var.angle 0 (no variation beyond noise): "floor" (half the
                                       # smallest positive value) or "drop"
messiness.particle <- "Cells"          # spectrum scored for messiness
messiness.score    <- "PR"             # "PR" (participation ratio) or "Linf" in Figure_4.png
emission.scale     <- "log"            # panel f: "log" (per doubling) or "linear" (per emission.unit nm)
emission.unit      <- 100
emission.breaks    <- c( 400, 500, 600, 700, 800 )

conf.level <- 0.95

# Panel e (A8)
e.cytometer     <- "A8"
e.asp.cytometer <- "discover"          # get.autospectral.param( cytometer = )
e.cells.dir     <- file.path( expt.dir, "20260203_A8_data", "Admin", "Oliver 030226", "Plate_Cells" )
e.control.file  <- file.path( e.cells.dir, "fcs_control_file.csv" )
e.fluors        <- c( high = "BB700", low = "BB515" )
e.titles        <- c( high = "BB700: variable, large mismatch",
                      low  = "BB515: consistent, small mismatch" )
e.particles     <- c( "Cells", bead.order )   # spectra substituted (first = reference)
positive.quantile   <- 0.995
positive.multiplier <- 2
e.add.af            <- TRUE            # AF (median of gated unstained cells) as an unmixing parameter
e.y.exclude         <- "AF"            # never chosen automatically as the y axis
# y-axis channel per biplot (names as e.fluors); NA = automatic (largest |SSI|
# over the bead-spectrum unmixings). SSI, spread boundaries and axes follow it.
# BV711 instead of RB705 for BB700: RB705 is highly collinear with BB700, so
# its spread is large and the plot is harder to read.
e.y.channels        <- c( high = "BV711", low = NA )
e.point.alpha       <- 0.35            # lower to see overlapping populations
# Biexponential axes, identical for both biplots:
#   "fixed":  the values in e.axis.fixed
#   "shared": the lowest automatic minimum over both plots and both axes
#             (min(-1000, 2 x 1st percentile), as in Figure 1), with the width
#             basis one decade below it
e.axis.mode  <- "fixed"
e.axis.fixed <- c( x.min = -1e5, y.min = -1e5, x.width.basis = -1e4, y.width.basis = -1e4 )

# 35-color panel: Figure 1 list, with collinear dyes swapped
fluors.35C <- c(
  "BUV395", "BUV496", "BUV563", "BUV615", "BUV661", "BUV737", "BUV805",
  "BV421", "BV480", "BV510", "BV570", "BV605", "BV650", "BV711", "BV750", "BV786",
  "BB515", "RB545", "BB630", "RB670", "BB700", "PerCP-Cy5.5", "RB705", "RB744", "RB780",
  "PE", "RY586", "PE-CF594", "PE-Cy5", "RY743", "PE-Cy7",
  "APC", "RR688", "R718", "APC-H7"
)
# PerCP-Cy5.5 is collinear with BB700 (cosine 0.91 on A8 cells); RR688 belongs
# to the far-red group below. Replacements chosen from the A8 cell spectra by
# suggest.panel.swaps() (lowest condition number, no dye from panel.avoid).
panel.remove <- c( "PerCP-Cy5.5", "RR688" )
panel.add    <- c( "V450", "RY655" )
panel.avoid  <- c( "APC", "BB660", "Alexa Fluor 647", "RR688", "Spark NIR 685",
                   "Alexa Fluor 700", "R718", "RB670" )

# Panel sizes (width, height) in `size.units`
size.units  <- "in"
panel.size  <- list(
  a = c( width = 11.0, height = 9.0 ),
  b = c( width = 11.0, height = 11.0 ),
  c = c( width = 9.0,  height = 9.0 ),
  d = c( width = 9.0,  height = 8.0 ),
  e = c( width = 10.0, height = 5.0 ),
  f = c( width = 9.0,  height = 8.0 )
)
figure.size <- c( width = 22, height = 28 )             # stitched figure
dpi         <- 300
base.size   <- 9

# ---- packages and functions -------------------------------------------------

required.packages <- c( "ggplot2", "cowplot", "ragg", "RColorBrewer", "lme4", "lmerTest", "emmeans",
                        "scattermore", "FNN" )
missing.packages <- required.packages[ !vapply( required.packages, requireNamespace,
                                                logical( 1 ), quietly = TRUE ) ]
if ( length( missing.packages ) > 0 )
  stop( "Install first: install.packages(c(\"",
        paste( missing.packages, collapse = "\", \"" ), "\"))" )
invisible( lapply( c( "ggplot2", "cowplot" ), library, character.only = TRUE ) )

if ( use.load.all ) {
  devtools::load_all( asp.dir )
  if ( dir.exists( asp.rcpp.dir ) ) devtools::load_all( asp.rcpp.dir )
  fluor.db.file <- file.path( asp.dir, "inst", "extdata", "fluorophore_database.csv" )
} else {
  library( AutoSpectral )
  if ( requireNamespace( "AutoSpectralRcpp", quietly = TRUE ) ) library( AutoSpectralRcpp )
  fluor.db.file <- system.file( "extdata", "fluorophore_database.csv", package = "AutoSpectral" )
}
fluor.db <- utils::read.csv( fluor.db.file, check.names = FALSE, stringsAsFactors = FALSE )

func.dir <- Sys.getenv( "BEAD_CELL_FUNCTIONS",
                        system.file( "scripts", "bead_cell", "figure_functions", package = "AutoSpectral" ) )
if ( !nzchar( func.dir ) ) stop( "figure_functions not found in the AutoSpectral package (inst/scripts/bead_cell)" )
invisible( lapply( list.files( func.dir, pattern = "\\.R$", full.names = TRUE ), source ) )

for ( d in c( output.dir, file.path( output.dir, c( "tables", "work" ) ) ) )
  if ( !dir.exists( d ) ) dir.create( d, recursive = TRUE )

save.fig.panel <- function( plot, name, size )
  save.panel( plot, name, output.dir, size[[ "width" ]], size[[ "height" ]],
              units = size.units, dpi = dpi )

write.table.csv <- function( x, name )
  utils::write.csv( x, file.path( output.dir, "tables", paste0( name, ".csv" ) ), row.names = FALSE )

fmt.test <- function( row ) {
  if ( is.null( row ) || nrow( row ) == 0 ) return( "" )
  p <- .fmt.p( row$P.value )
  if ( row$Statistic == "Chisq" ) sprintf( "χ²(%d) = %.1f, %s", as.integer( row$Df ), row$Value, p )
  else sprintf( "F(%d, %d) = %.2f, %s", as.integer( row$Df ), as.integer( row$Df.resid ), row$Value, p )
}

# colors (manuscript-wide mapping, figure_palettes.R)
pal <- manuscript.colors()
bead.colors     <- pal$bead[ bead.order ]
cell.color      <- pal$particle[[ "Cells" ]]
particle.colors <- pal$particle
class.colors    <- pal$class[ class.order ]
forest.black <- c( all = "black" )

# =============================================================================
# 1. Data: angles, classes, variability, messiness, emission
# =============================================================================

angles <- load.bead.angles(
  results.dir = results.dir, cytometers = cytometers, beads = bead.order,
  exclude.fluorophores = exclude.fluorophores, recompute.check = recompute.check
)
bead.order <- intersect( bead.order, unique( angles$Bead ) )
d.model <- prepare.angle.model.data( angles, bead.order, cytometer.order )

all.fluors <- sort( unique( d.model$Fluorophore ) )
classes <- get.fluor.classes( all.fluors, fluor.db, overrides = class.overrides )
stokes  <- get.fluor.stokes( all.fluors, fluor.db )   # emission peak (+ laser separation, tabulated only)
fluor.props <- merge( classes, stokes, by = "Fluorophore" )
write.table.csv( fluor.props, "Fig4_fluorophore_class_and_emission" )
print( table( fluor.props$Class, useNA = "ifany" ) )

messiness <- load.fluor.messiness( results.dir, cytometers, particle = messiness.particle,
                                   exclude.fluorophores = exclude.fluorophores )
messiness <- messiness[ paste( messiness$Cytometer, messiness$Fluorophore ) %in%
                          paste( d.model$Cytometer, d.model$Fluorophore ), , drop = FALSE ]
write.table.csv( messiness, "Fig4d_messiness_cell_spectra" )

noise.corrected <- identical( variability.metric, "Noise_corrected" )
if ( noise.corrected ) {
  nc <- load.noise.corrected.variability(
    results.dir, cytometers, particle.dirs = particle.dirs, particles = particle.order,
    exclude.fluorophores = exclude.fluorophores, cache.dir = variant.terms.dir,
    zero.rule = var.zero.rule, refit = variant.terms.refit
  )
  variability <- nc$table
  variability$Variability <- variability$Var.angle
  message( "Noise-corrected variation: ", sum( variability$Var.floored ), " of ", nrow( variability ),
           " values with no variation beyond noise (", var.zero.rule, ")" )
  var.label <- "Spectral variation beyond detector noise (°)"
  var.label.short <- "variation"
} else {
  variability <- load.particle.variability(
    results.dir, cytometers, particles = particle.order,
    exclude.fluorophores = exclude.fluorophores, recompute.check = recompute.check
  )
  variability$Variability <- variability[[ variability.metric ]]
  var.label <- "Within-control spectral variability\n(sum of on-peak MAD, L2-normalized variants)"
  var.label.short <- "variability"
}
# keep the fluorophores analysed for the angle on that cytometer (cells) or
# for that cytometer x bead type (beads)
key.cf  <- paste( d.model$Cytometer, d.model$Fluorophore )
key.cbf <- paste( d.model$Cytometer, d.model$Bead, d.model$Fluorophore )
keep.v <- ifelse( variability$Particle == "Cells",
                  paste( variability$Cytometer, variability$Fluorophore ) %in% key.cf,
                  paste( variability$Cytometer, variability$Particle, variability$Fluorophore ) %in% key.cbf )
variability <- variability[ keep.v, , drop = FALSE ]
variability <- merge( variability, classes[ , c( "Fluorophore", "Class" ) ], by = "Fluorophore" )
write.table.csv( variability, "Fig4b_variability_long" )

# model table: one row per angle, with every property attached
cell.var <- variability[ variability$Particle == "Cells", c( "Cytometer", "Fluorophore", "Variability" ) ]
names( cell.var )[ 3 ] <- "Var.cells"
bead.var <- variability[ variability$Particle != "Cells", c( "Cytometer", "Particle", "Fluorophore", "Variability" ) ]
names( bead.var )[ 2:4 ] <- c( "Bead", "Fluorophore", "Var.beads" )

dm <- as.data.frame( d.model )
dm$Cytometer <- as.character( dm$Cytometer ); dm$Bead <- as.character( dm$Bead )
dm <- merge( dm, fluor.props[ , c( "Fluorophore", "Class", "Emission.nm", "Stokes.nm" ) ], by = "Fluorophore" )
dm <- merge( dm, messiness[ , c( "Cytometer", "Fluorophore", "Messiness.Linf", "Messiness.PR" ) ],
             by = c( "Cytometer", "Fluorophore" ), all.x = TRUE )
dm <- merge( dm, cell.var, by = c( "Cytometer", "Fluorophore" ), all.x = TRUE )
dm <- merge( dm, bead.var, by = c( "Cytometer", "Bead", "Fluorophore" ), all.x = TRUE )
dm$Cytometer <- factor( dm$Cytometer, levels = cytometer.order )
dm$Bead      <- factor( dm$Bead, levels = bead.order )
dm$FluorCyto <- factor( paste( dm$Fluorophore, dm$Cytometer, sep = ":" ) )
dm$Group     <- factor( paste( dm$Cytometer, dm$Bead, sep = " | " ),
                        levels = levels( d.model$Group ) )
dm <- droplevels( dm )
dm$log2.Vbead     <- log2( dm$Var.beads )
dm$log2.Vcell     <- log2( dm$Var.cells )
dm$log2.Mess.Linf <- log2( dm$Messiness.Linf )
dm$log2.Mess.PR   <- log2( dm$Messiness.PR )
dm$log2.Emission  <- log2( dm$Emission.nm )
dm$Emission.unit  <- dm$Emission.nm / emission.unit
write.table.csv( dm[ , setdiff( names( dm ), c( "FluorCyto", "Group" ) ) ], "Fig4_model_data" )

message( "Angles: ", nrow( dm ), " values (", length( unique( dm$Fluorophore ) ), " fluorophores, ",
         nlevels( dm$Group ), " cytometer x bead combinations)" )

# one point per fluorophore per cytometer (geometric mean over bead types), panels d, f
fl.mean <- fluor.mean.angle( dm, carry = c( "Class", "Emission.nm", "Messiness.Linf", "Messiness.PR",
                                            "Var.cells" ) )
write.table.csv( fl.mean, "Fig4_angle_geometric_mean_per_fluorophore" )

angle.label <- "Spectral angle, beads vs cells (°)"
angle.label.mean <- "Spectral angle, beads vs cells (°)\n(geometric mean over bead types)"

# =============================================================================
# Panel a: spectral angle by dye class, split by bead type
# =============================================================================

dm.a <- if ( is.null( fig4a.beads ) ) dm else droplevels( dm[ dm$Bead %in% fig4a.beads, , drop = FALSE ] )
if ( nrow( dm.a ) == 0 ) stop( "No angles for fig4a.beads = ", paste( fig4a.beads, collapse = ", " ) )
a.tag <- if ( is.null( fig4a.beads ) ) "all_beads" else paste( fig4a.beads, collapse = "_" )
message( "Panel a: bead types ", paste( levels( dm.a$Bead ), collapse = ", " ) )

mm.a <- fit.class.models( dm.a, response = "log2A", reference.class = reference.class,
                          min.class.fluors = min.class.fluors, class.order = class.order,
                          conf.level = conf.level )
write.table.csv( mm.a$class.n, paste0( "Fig4a_", a.tag, "_class_n_fluorophores" ) )
write.table.csv( rbind( mm.a$per.cyto, mm.a$pooled[ , names( mm.a$per.cyto ) ] ),
                 paste0( "Fig4a_", a.tag, "_class_contrasts_log2" ) )
write.table.csv( mm.a$pooled, paste0( "Fig4a_", a.tag, "_class_contrasts_pooled" ) )
write.table.csv( mm.a$lrt, paste0( "Fig4a_", a.tag, "_likelihood_ratio_tests" ) )
message( "Panel a, classes not tested (< ", min.class.fluors, " fluorophores): ",
         paste( mm.a$excluded.classes, collapse = ", " ) )

p4a.data <- plot.value.by.class(
  dm.a, value = "Angle", y.label = angle.label,
  class.order = class.order, class.labels = class.labels, class.colors = class.colors,
  cytometer.order = cytometer.order,
  dodge.by = "Bead", dodge.order = bead.order, dodge.colors = bead.colors, dodge.labels = bead.labels,
  untested.classes = mm.a$excluded.classes, base.size = base.size
)
est.a <- rbind( mm.a$per.cyto, mm.a$pooled[ , names( mm.a$per.cyto ) ] )
est.a$Term <- est.a$Class
p4a.forest <- plot.effect.forest(
  est.a, term.order = class.order, term.labels = class.labels,
  cytometer.order = cytometer.order, colour.by = "none", point.colors = forest.black,
  x.label = paste0( "Fold difference in spectral angle vs ", class.labels[[ reference.class ]],
                    "\n(ratio of geometric means, 95% CI)" ),
  subtitle = paste0( if ( is.null( fig4a.beads ) ) "" else paste0( paste( bead.labels[ fig4a.beads ], collapse = ", " ), " beads only.  " ),
                     "Class: ", fmt.test( mm.a$lrt[ mm.a$lrt$Test == "Class effect", ] ),
                     ";  class × cytometer: ",
                     fmt.test( mm.a$lrt[ mm.a$lrt$Test == "Class x cytometer interaction", ] ) ),
  base.size = base.size
)
p4a <- cowplot::plot_grid( p4a.data, p4a.forest, ncol = 1, rel_heights = c( 1, 1.15 ) )
save.fig.panel( p4a, paste0( "Fig4a_spectral_angle_by_class_", a.tag ), panel.size$a )

# =============================================================================
# Panel b: within-control variability by dye class, cells and beads
# =============================================================================

v.cells <- variability[ variability$Particle == "Cells", , drop = FALSE ]
v.beads <- variability[ variability$Particle != "Cells", , drop = FALSE ]
prep.v <- function( v ) {
  v <- v[ is.finite( v$Variability ) & v$Variability > 0, , drop = FALSE ]
  v$log2V <- log2( v$Variability )
  v$Cytometer <- factor( v$Cytometer, levels = cytometer.order )
  v$FluorCyto <- factor( paste( v$Fluorophore, v$Cytometer, sep = ":" ) )
  v$Group <- factor( paste( v$Cytometer, v$Particle, sep = " | " ) )
  droplevels( v )
}
mm.b <- list(
  Cells = fit.class.models( prep.v( v.cells ), response = "log2V", reference.class = reference.class,
                            min.class.fluors = min.class.fluors, class.order = class.order,
                            conf.level = conf.level ),
  Beads = fit.class.models( prep.v( v.beads ), response = "log2V", reference.class = reference.class,
                            min.class.fluors = min.class.fluors, class.order = class.order,
                            conf.level = conf.level )
)
est.b <- do.call( rbind, lapply( names( mm.b ), function( g ) {
  x <- rbind( mm.b[[ g ]]$per.cyto, mm.b[[ g ]]$pooled[ , names( mm.b[[ g ]]$per.cyto ) ] )
  data.frame( Group = g, x, stringsAsFactors = FALSE )
} ) )
est.b$Term <- est.b$Class
write.table.csv( est.b, "Fig4b_class_contrasts_log2" )
write.table.csv( do.call( rbind, lapply( names( mm.b ), function( g )
  data.frame( Particle = g, mm.b[[ g ]]$pooled ) ) ), "Fig4b_class_contrasts_pooled" )
write.table.csv( do.call( rbind, lapply( names( mm.b ), function( g )
  data.frame( Particle = g, mm.b[[ g ]]$lrt ) ) ), "Fig4b_likelihood_ratio_tests" )

p4b.data <- plot.value.by.class(
  variability, value = "Variability",
  y.label = var.label,
  class.order = class.order, class.labels = class.labels, class.colors = class.colors,
  cytometer.order = cytometer.order,
  dodge.by = "Particle", dodge.order = particle.order, dodge.colors = particle.colors,
  dodge.labels = particle.labels,
  untested.classes = union( mm.b$Cells$excluded.classes, mm.b$Beads$excluded.classes ),
  base.size = base.size
)
p4b.forest <- plot.effect.forest(
  est.b, term.order = class.order, term.labels = class.labels,
  cytometer.order = cytometer.order, group.order = c( "Cells", "Beads" ),
  group.shapes = c( Cells = 21, Beads = 24 ),
  colour.by = "group", point.colors = c( Cells = cell.color, Beads = "black" ),
  dodge = 0.45, label.size = 2.3,
  x.label = paste0( "Fold difference in ", var.label.short, " vs ", class.labels[[ reference.class ]],
                    "\n(ratio of geometric means, 95% CI)" ),
  subtitle = paste0(
    "Class, cells: ", fmt.test( mm.b$Cells$lrt[ mm.b$Cells$lrt$Test == "Class effect", ] ),
    ";  beads: ", fmt.test( mm.b$Beads$lrt[ mm.b$Beads$lrt$Test == "Class effect", ] ) ),
  base.size = base.size
)
p4b <- cowplot::plot_grid( p4b.data, p4b.forest, ncol = 1, rel_heights = c( 1, 1.6 ) )
save.fig.panel( p4b, "Fig4b_variability_by_class", panel.size$b )

# =============================================================================
# Panel c: variability vs spectral angle
# =============================================================================

mm.c <- fit.slope.models( dm, response = "log2A", predictors = c( "log2.Vbead", "log2.Vcell" ),
                          conf.level = conf.level )
write.table.csv( rbind( mm.c$per.cyto, mm.c$pooled[ , names( mm.c$per.cyto ) ] ), "Fig4c_variability_slopes_log2" )
write.table.csv( mm.c$pooled, "Fig4c_variability_slopes_pooled" )
write.table.csv( spearman.table( dm, "Angle", c( "Var.beads", "Var.cells" ) ), "Fig4c_spearman_by_cytometer_bead" )
print( mm.c$pooled[ , c( "Predictor", "Estimate", "Lower", "Upper", "P.holm", "N.same.direction" ) ] )

c.long <- rbind(
  data.frame( Cytometer = dm$Cytometer, Bead = dm$Bead, Panel = paste( "Bead", var.label.short ),
              X = dm$Var.beads, Y = dm$Angle ),
  data.frame( Cytometer = dm$Cytometer, Bead = dm$Bead, Panel = paste( "Cell", var.label.short ),
              X = dm$Var.cells, Y = dm$Angle )
)
c.long <- c.long[ is.finite( c.long$X ) & c.long$X > 0, , drop = FALSE ]
p4c.data <- plot.property.scatter(
  c.long, x.label = sub( "\n.*", "", var.label ), y.label = angle.label,
  cytometer.order = cytometer.order, colour.by = "Bead", colour.values = bead.colors,
  colour.labels = bead.labels, facet.rows = "Panel", base.size = base.size
)
predictor.labels.c <- c( log2.Vbead = paste( "Bead", var.label.short ),
                         log2.Vcell = paste( "Cell", var.label.short ) )
est.c <- rbind( mm.c$per.cyto, mm.c$pooled[ , names( mm.c$per.cyto ) ] )
est.c$Term <- est.c$Predictor
p4c.forest <- plot.effect.forest(
  est.c, term.order = names( predictor.labels.c ), term.labels = predictor.labels.c,
  cytometer.order = cytometer.order, colour.by = "none", point.colors = forest.black,
  x.label = paste0( "Fold change in spectral angle per doubling of ", var.label.short,
                    "\n(mutually adjusted, 95% CI)" ),
  base.size = base.size
)
p4c <- cowplot::plot_grid( p4c.data, p4c.forest, ncol = 1, rel_heights = c( 1.2, 1 ) )
save.fig.panel( p4c, "Fig4c_variability_vs_angle", panel.size$c )

# =============================================================================
# Panel g (noise-corrected only): bead-cell difference along the learnt
# directions of variation; own file and tables, not in Figure_4.png
# =============================================================================

if ( noise.corrected ) {
  al <- variation.alignment( nc$learnt, reference = "Cells", exclude.fluorophores = exclude.fluorophores )
  if ( !is.null( al ) && nrow( al ) ) {
    al <- al[ is.finite( al$Fraction ) & is.finite( al$Null.median ) &
                !is.excluded.control( al$Cytometer, al$Bead, al$Fluorophore ), , drop = FALSE ]
    write.table.csv( al, "Fig4g_variation_alignment" )
    al.test <- do.call( rbind, lapply( split( al, al$Shapes.from ), function( x ) {
      w <- stats::wilcox.test( x$Fraction, x$Null.median, paired = TRUE, conf.int = TRUE,
                               conf.level = conf.level )
      data.frame( Shapes.from = x$Shapes.from[ 1 ], N = nrow( x ),
                  N.fluorophores = length( unique( x$Fluorophore ) ),
                  Median.fraction = stats::median( x$Fraction ),
                  Median.null = stats::median( x$Null.median ),
                  Median.random = stats::median( x$Null.random ),
                  Shift = unname( w$estimate ), Lower = w$conf.int[ 1 ], Upper = w$conf.int[ 2 ],
                  P.value = w$p.value, stringsAsFactors = FALSE )
    } ) )
    write.table.csv( al.test, "Fig4g_variation_alignment_tests" )
    print( al.test )
    al.long <- rbind(
      data.frame( al[ , c( "Cytometer", "Bead", "Fluorophore", "Shapes.from" ) ], Set = "Own difference",
                  Fraction = al$Fraction ),
      data.frame( al[ , c( "Cytometer", "Bead", "Fluorophore", "Shapes.from" ) ], Set = "Other fluorochromes (median)",
                  Fraction = al$Null.median ) )
    al.long$Set <- factor( al.long$Set, levels = c( "Own difference", "Other fluorochromes (median)" ) )
    al.long$Shapes.from <- factor( paste( al.long$Shapes.from, "control's variant shapes" ),
                                   levels = paste( c( "Cells", "Beads" ), "control's variant shapes" ) )
    al.long$Bead <- factor( al.long$Bead, levels = bead.order )
    al.long$Cytometer <- factor( al.long$Cytometer, levels = cytometer.order )
    al.long$Pair <- paste( al.long$Cytometer, al.long$Bead, al.long$Fluorophore )
    lab.g <- stats::setNames( vapply( seq_len( nrow( al.test ) ), function( i )
      sprintf( "n = %d (%d fluorochromes); %s", al.test$N[ i ], al.test$N.fluorophores[ i ],
               .fmt.p( al.test$P.value[ i ] ) ), character( 1 ) ),
      paste( al.test$Shapes.from, "control's variant shapes" ) )
    p4g <- ggplot( al.long, aes( Set, Fraction ) ) +
      geom_line( aes( group = Pair ), colour = "grey80", linewidth = 0.3 ) +
      geom_boxplot( outlier.shape = NA, width = 0.45, fill = NA ) +
      geom_point( aes( colour = Bead ), size = 1.2, alpha = 0.8 ) +
      scale_colour_manual( values = bead.colors, labels = bead.labels, name = NULL ) +
      facet_grid( Shapes.from ~ Cytometer,
                  labeller = labeller( Shapes.from = function( x ) paste0( x, "\n", lab.g[ x ] ) ) ) +
      labs( x = NULL, y = "Fraction of the bead-cell difference\nalong the learnt variant shapes" ) +
      theme_bw( base_size = base.size ) +
      theme( axis.text.x = element_text( angle = 30, hjust = 1 ), legend.position = "bottom" )
    save.fig.panel( p4g, "Fig4g_variation_alignment", c( width = 11, height = 7 ) )
  } else {
    message( "Panel g: no fluorochrome has a variant term on both a control and a bead type; skipped." )
  }
}

# =============================================================================
# Panel d: spectral messiness vs spectral angle
# =============================================================================

messiness.versions <- list(
  PR   = list( col = "Messiness.PR", predictor = "log2.Mess.PR",
               label = "Spectral messiness, participation ratio / n detectors" ),
  Linf = list( col = "Messiness.Linf", predictor = "log2.Mess.Linf",
               label = "Spectral messiness, ||x||₁ / (n ||x||∞)" )
)
p4d.list <- lapply( names( messiness.versions ), function( v ) {
  mv <- messiness.versions[[ v ]]
  mm <- fit.slope.models( dm, response = "log2A", predictors = mv$predictor, conf.level = conf.level )
  write.table.csv( rbind( mm$per.cyto, mm$pooled[ , names( mm$per.cyto ) ] ),
                   paste0( "Fig4d_messiness_", v, "_slopes_log2" ) )
  write.table.csv( spearman.table( fl.mean, "Angle", mv$col, by = "Cytometer" ),
                   paste0( "Fig4d_messiness_", v, "_spearman_by_cytometer" ) )
  sc <- data.frame( Cytometer = fl.mean$Cytometer, Class = fl.mean$Class,
                    X = fl.mean[[ mv$col ]], Y = fl.mean$Angle )
  p.data <- plot.property.scatter(
    sc, x.label = mv$label, y.label = angle.label.mean,
    cytometer.order = cytometer.order, colour.by = "Class", colour.values = class.colors,
    colour.labels = class.labels, base.size = base.size
  )
  est <- rbind( mm$per.cyto, mm$pooled[ , names( mm$per.cyto ) ] )
  est$Term <- est$Predictor
  p.forest <- plot.effect.forest(
    est, term.order = mv$predictor, term.labels = stats::setNames( "Messiness", mv$predictor ),
    cytometer.order = cytometer.order, colour.by = "none", point.colors = forest.black,
    x.label = "Fold change in spectral angle per doubling of messiness (95% CI)",
    base.size = base.size
  )
  p <- cowplot::plot_grid( p.data, p.forest, ncol = 1, rel_heights = c( 1.1, 1 ) )
  save.fig.panel( p, if ( v == messiness.score ) paste0( "Fig4d_messiness_", v, "_vs_angle" )
                  else paste0( "Fig4d_alternative_messiness_", v, "_vs_angle" ), panel.size$d )
  p
} )
names( p4d.list ) <- names( messiness.versions )
p4d <- p4d.list[[ messiness.score ]]

# =============================================================================
# Panel f: emission wavelength vs spectral angle
# =============================================================================

pred.f <- if ( emission.scale == "log" ) "log2.Emission" else "Emission.unit"
mm.f <- fit.slope.models( dm, response = "log2A", predictors = pred.f, conf.level = conf.level )
write.table.csv( rbind( mm.f$per.cyto, mm.f$pooled[ , names( mm.f$per.cyto ) ] ),
                 paste0( "Fig4f_emission_", emission.scale, "_slopes_log2" ) )
write.table.csv( spearman.table( fl.mean, "Angle", "Emission.nm", by = "Cytometer" ),
                 "Fig4f_spearman_by_cytometer" )

# log vs linear emission: same data, same random effects, ML fits
aic.f <- do.call( rbind, lapply( c( log = "log2.Emission", linear = "Emission.unit" ), function( p ) {
  f <- .fig4.formula( "log2A", c( p, .fig4.nuisance( dm ) ), .fig4.random.terms( dm ) )
  m <- .fig4.fit( f, dm, REML = FALSE )
  data.frame( Predictor = p, logLik = as.numeric( stats::logLik( m ) ), AIC = stats::AIC( m ),
              stringsAsFactors = FALSE )
} ) )
aic.f$Scale <- rownames( aic.f ); aic.f$Delta.AIC <- aic.f$AIC - min( aic.f$AIC )
write.table.csv( aic.f, "Fig4f_emission_scale_AIC" )
print( aic.f )

sc.f <- data.frame( Cytometer = fl.mean$Cytometer, Class = fl.mean$Class, X = fl.mean$Emission.nm,
                    Y = fl.mean$Angle )
p4f.data <- plot.property.scatter(
  sc.f, x.label = "Nominal emission peak (nm)", y.label = angle.label.mean,
  cytometer.order = cytometer.order, colour.by = "Class", colour.values = class.colors,
  colour.labels = class.labels, x.log = emission.scale == "log", x.breaks = emission.breaks,
  base.size = base.size
)
est.f <- rbind( mm.f$per.cyto, mm.f$pooled[ , names( mm.f$per.cyto ) ] )
est.f$Term <- est.f$Predictor
p4f.forest <- plot.effect.forest(
  est.f, term.order = pred.f, term.labels = stats::setNames( "Emission", pred.f ),
  cytometer.order = cytometer.order, colour.by = "none", point.colors = forest.black,
  x.label = if ( emission.scale == "log" )
    "Fold change in spectral angle per doubling of emission wavelength (95% CI)" else
    sprintf( "Fold change in spectral angle per %d nm emission wavelength (95%% CI)", emission.unit ),
  base.size = base.size
)
p4f <- cowplot::plot_grid( p4f.data, p4f.forest, ncol = 1, rel_heights = c( 1.1, 1 ) )
save.fig.panel( p4f, paste0( "Fig4f_emission_", emission.scale, "_vs_angle" ), panel.size$f )

# =============================================================================
# Panel e: unmixing a variable vs a consistent dye with cell or bead spectra (A8)
# =============================================================================

asp.e <- get.autospectral.param( cytometer = e.asp.cytometer )
res.e <- read.bead.cell.results( results.dir, cytometers[[ e.cytometer ]]$results )
e.particles <- intersect( e.particles, names( res.e$Extraction ) )

ctrl.e <- utils::read.csv( e.control.file, stringsAsFactors = FALSE, strip.white = TRUE )
unstained.e <- file.path( e.cells.dir, ctrl.e$filename[ ctrl.e$fluorophore == "AF" ][ 1 ] )
# density-based lymphocyte gate, drawn on the unstained cells
gate.e <- list( gate = define.lymphocyte.gate(
  read.events( unstained.e, colnames( res.e$Extraction[[ "Cells" ]]$spectra ), asp.e ),
  asp.e$default.scatter.parameter[ 1:2 ] ), source = "define.lymphocyte.gate()" )
write.table.csv( as.data.frame( gate.e$gate ), "Fig4e_lymphocyte_gate" )

# panel: Figure 1 list with the collinear dyes swapped
cell.spectra.e <- res.e$Extraction[[ "Cells" ]]$spectra
pool.e <- cell.spectra.e[ setdiff( rownames( cell.spectra.e ), "AF" ), , drop = FALSE ]
af.proxy <- if ( "AF" %in% rownames( cell.spectra.e ) ) cell.spectra.e[ "AF", , drop = FALSE ] else NULL
swaps <- suggest.panel.swaps( pool.e, fluors.35C, panel.remove, avoid = panel.avoid, extra = af.proxy )
write.table.csv( swaps, "Fig4e_panel_swap_candidates" )
message( "Panel swap: remove ", paste( panel.remove, collapse = ", " ), "; condition number (+AF) ",
         attr( swaps, "original" ), " -> best ", swaps$Condition.number[ 1 ], " (", swaps$Add[ 1 ], ")" )

fluors.panel <- c( setdiff( fluors.35C, panel.remove ), panel.add )
missing.e <- setdiff( c( fluors.panel, e.fluors ), rownames( cell.spectra.e ) )
if ( length( missing.e ) > 0 ) stop( "Not in the A8 cell spectra: ", paste( missing.e, collapse = ", " ) )
if ( !all( e.fluors %in% fluors.panel ) ) stop( "e.fluors must be in the panel" )
panel.e <- cell.spectra.e[ fluors.panel, , drop = FALSE ]
message( sprintf( "Panel (%d dyes) condition number: %s; with the stored AF row: %s",
                  nrow( panel.e ), calculate.condition.number( panel.e ),
                  calculate.condition.number( rbind( panel.e, af.proxy ) ) ) )
write.table.csv( data.frame( Fluorophore = fluors.panel ), "Fig4e_panel_fluorophores" )

e.colors <- c( Negative = pal$negative, particle.colors[ e.particles ] )
e.draw.order <- c( "Negative", setdiff( e.particles, "Cells" ), "Cells" )   # cells drawn on top

# 1. unmix both controls (y axis: e.y.channels, or automatic)
e.results <- lapply( names( e.fluors ), function( k ) {
  fl <- e.fluors[[ k ]]
  stained.e <- file.path( e.cells.dir, ctrl.e$filename[ ctrl.e$fluorophore == fl ][ 1 ] )
  if ( !file.exists( stained.e ) ) stop( "Stained file not found for ", fl, ": ", stained.e )
  message( "== Panel e: ", fl, " (", basename( stained.e ), ") ==" )

  sp <- lapply( e.particles, function( p ) res.e$Extraction[[ p ]]$spectra[ fl, colnames( panel.e ) ] )
  names( sp ) <- e.particles

  u <- unmix.particle.spectra(
    stained.file = stained.e, unstained.file = unstained.e, panel = panel.e,
    particle.spectra = sp, fluorophore = fl, asp = asp.e, gate = gate.e$gate,
    reference = "Cells", positive.quantile = positive.quantile,
    positive.multiplier = positive.multiplier, add.af = e.add.af, y.exclude = e.y.exclude,
    y.channel = if ( k %in% names( e.y.channels ) ) e.y.channels[[ k ]] else NULL
  )

  peak.ch <- colnames( panel.e )[ which.max( panel.e[ fl, ] ) ]
  spread <- calculate.residual.spread(
    stained.data = u$raw$stained, unstained.data = u$raw$unstained,
    spectra = u$spectra.list[[ "Cells" ]], fluorophore = fl, peak.channel = peak.ch, asp = asp.e
  )
  y.ch <- u$y.channel
  neg <- u$unmixed[[ "Cells" ]]$unstained
  pops <- c( list( Negative = neg ),
             lapply( stats::setNames( e.particles, e.particles ), function( p )
               u$unmixed[[ p ]]$stained[ u$keep, , drop = FALSE ] ) )
  all.pos.y <- unlist( lapply( e.particles, function( p ) pops[[ p ]][ , y.ch ] ) )

  list(
    fl = fl, k = k, stained.file = stained.e, unmix = u, spread = spread, peak.ch = peak.ch,
    y.ch = y.ch, neg = neg, pops = pops[ e.draw.order ],
    spread.params = list(
      ss = spread$spread[[ y.ch ]],
      flat.pos = unname( stats::quantile( neg[ , y.ch ], 0.995 ) ),
      flat.neg = unname( stats::quantile( neg[ , y.ch ], 0.005 ) ) ),
    auto.x.min = min( -1000, 2 * unname( stats::quantile( neg[ , fl ], 0.01 ) ) ),
    auto.y.min = min( -1000, 2 * unname( stats::quantile( all.pos.y, 0.01 ) ),
                      2 * unname( stats::quantile( neg[ , y.ch ], 0.01 ) ) )
  )
} )
names( e.results ) <- names( e.fluors )

# 2. one set of biexponential parameters for both biplots
if ( e.axis.mode == "shared" ) {
  lowest <- min( unlist( lapply( e.results, function( r ) c( r$auto.x.min, r$auto.y.min ) ) ) )
  wb <- -10^( floor( log10( abs( lowest ) ) ) - 1 )
  e.axis <- c( x.min = lowest, y.min = lowest, x.width.basis = wb, y.width.basis = wb )
} else {
  e.axis <- e.axis.fixed
}
message( "Panel e axes: ", paste( names( e.axis ), signif( e.axis, 3 ), sep = " = ", collapse = ", " ) )

# 3. plots and tables
e.plots <- lapply( e.results, function( r ) {
  u <- r$unmix
  ssi.lab <- stats::setNames( formatC( u$ssi$SSI, digits = 1, format = "f" ), u$ssi$Particle )
  labs <- c( Negative = "Unstained",
             stats::setNames( sprintf( "%s  (SSI %s)", particle.labels[ e.particles ], ssi.lab[ e.particles ] ),
                              e.particles ) )
  p <- create.brightness.biplot(
    populations = r$pops, x.dim = r$fl, y.dim = r$y.ch, asp = asp.e,
    population.colors = e.colors, legend.labels = labs, spread = r$spread.params,
    x.min = e.axis[[ "x.min" ]], y.min = e.axis[[ "y.min" ]],
    x.width.basis = e.axis[[ "x.width.basis" ]], y.width.basis = e.axis[[ "y.width.basis" ]],
    drop.linear.breaks = TRUE, point.alpha = e.point.alpha, title = e.titles[[ r$k ]]
  )

  tag <- gsub( "[^A-Za-z0-9.-]", "", r$fl )
  save.fig.panel( p, sprintf( "Fig4e_%s_%s_biplot", r$k, tag ),
                  c( width = panel.size$e[[ "width" ]] / 2, height = panel.size$e[[ "height" ]] ) )
  write.table.csv( u$ssi, sprintf( "Fig4e_%s_SSI", tag ) )
  write.table.csv( data.frame( Channel = rownames( u$ssi.all ), u$ssi.all, check.names = FALSE ),
                   sprintf( "Fig4e_%s_SSI_all_channels_bead_unmixings", tag ) )
  write.table.csv( u$spectrum.comparison, sprintf( "Fig4e_%s_spectra_vs_cells", tag ) )
  if ( !is.null( u$af.spectrum ) )
    write.table.csv( data.frame( Detector = names( u$af.spectrum ), AF = u$af.spectrum ),
                     sprintf( "Fig4e_%s_AF_spectrum", tag ) )
  write.table.csv( data.frame( Fluorophore = r$fl, Stained.file = basename( r$stained.file ),
                               Unstained.file = basename( unstained.e ), Gate = gate.e$source,
                               Gated.stained = nrow( u$raw$stained ), Gated.unstained = nrow( u$raw$unstained ),
                               Threshold = u$threshold, N.positive = length( u$keep ),
                               Y.channel = r$y.ch, Y.channel.automatic = u$y.channel.auto,
                               Peak.channel = r$peak.ch,
                               Spread.y = r$spread.params$ss, Spread.events = r$spread$n.events,
                               Spread.AF.collinear = r$spread$af.collinear,
                               Condition.number.cells = u$condition.number[[ "Cells" ]],
                               t( e.axis ) ),
                   sprintf( "Fig4e_%s_summary", tag ) )
  p
} )

p4e <- cowplot::plot_grid( e.plots$high, e.plots$low, ncol = 2, align = "h", axis = "tb" )
save.fig.panel( p4e, "Fig4e_unmixing_biplots", panel.size$e )

# =============================================================================
# Stitched figure
# =============================================================================

row1 <- cowplot::plot_grid( p4a, p4b, labels = c( "a", "b" ), ncol = 2, label_size = 14 )
row2 <- cowplot::plot_grid( p4c, p4d, labels = c( "c", "d" ), ncol = 2, label_size = 14 )
row3 <- cowplot::plot_grid( p4e, p4f, labels = c( "e", "f" ), ncol = 2, rel_widths = c( 1.1, 0.9 ),
                            label_size = 14 )
figure.4 <- cowplot::plot_grid( row1, row2, row3, ncol = 1, rel_heights = c( 1.25, 1, 0.8 ) )
save.panel( figure.4, "Figure_4", output.dir,
            figure.size[[ "width" ]], figure.size[[ "height" ]], units = size.units, dpi = dpi )

# =============================================================================
# Objects for Manuscript_figures.R
# =============================================================================

dir.create( file.path( output.dir, "cache" ), showWarnings = FALSE )
e.scatter <- read.events( unstained.e, colnames( panel.e ), asp.e )[ , asp.e$default.scatter.parameter[ 1:2 ] ]
e.plot.args <- lapply( e.results, function( r ) {
  s <- stats::setNames( formatC( r$unmix$ssi$SSI, digits = 1, format = "f" ), r$unmix$ssi$Particle )
  list( populations = lapply( r$pops, function( m ) m[ , c( r$fl, r$y.ch ), drop = FALSE ] ),
        x.dim = r$fl, y.dim = r$y.ch, asp = asp.e, population.colors = e.colors,
        legend.labels = c( Negative = "Unstained", stats::setNames(
          sprintf( "%s (%s)", particle.labels[ e.particles ], s[ e.particles ] ), e.particles ) ),
        spread = r$spread.params, x.min = e.axis[[ "x.min" ]], y.min = e.axis[[ "y.min" ]],
        x.width.basis = e.axis[[ "x.width.basis" ]], y.width.basis = e.axis[[ "y.width.basis" ]],
        point.alpha = e.point.alpha )
} )
saveRDS( list(
  dm = dm, fl.mean = fl.mean, variability = variability, est.a = est.a, est.b = est.b, est.c = est.c,
  lrt.a = mm.a$lrt, lrt.b = lapply( mm.b, `[[`, "lrt" ), excluded.classes = mm.a$excluded.classes,
  est.d = lapply( messiness.versions, function( mv ) {
    m <- fit.slope.models( dm, response = "log2A", predictors = mv$predictor, conf.level = conf.level )
    rbind( m$per.cyto, m$pooled[ , names( m$per.cyto ) ] )
  } ),
  est.f = est.f, aic.f = aic.f, al = if ( noise.corrected ) al, al.test = if ( noise.corrected ) al.test,
  e.plot.args = e.plot.args, e.gate = gate.e$gate, e.scatter = e.scatter, class.order = class.order, class.labels = class.labels, bead.order = bead.order,
  bead.labels = bead.labels, cytometer.order = cytometer.order ),
  file.path( output.dir, "cache", "Figure_4_objects.rds" ) )
