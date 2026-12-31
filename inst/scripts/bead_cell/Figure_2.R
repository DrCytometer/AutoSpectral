# =============================================================================
# Figure_2.R  --  Figure 2: Is it the beads?
# =============================================================================
#
# AIM
#   Test whether the bead-vs-cell spectral mismatch depends on the type of
#   compensation bead, and whether particular bead types give consistently
#   more (or less) mismatch whatever the cytometer.
#
# ERROR METRIC
#   Spectral angle (degrees) between the cell-derived and the bead-derived
#   reference spectrum of each fluorophore (AutoSpectral assess.mismatch.angle(),
#   stored as Comparison[[ bead ]]$Angle by run.bead.cell.comparison()).
#   0 deg = identical spectral shape. Angles are analysed on the log2 scale,
#   so effects are fold differences (ratios of geometric means).
#
# PANELS (one image file per letter, plus the stitched figure)
#   a  Spectral angle per fluorophore by bead type, one facet per cytometer.
#      Box = median and IQR; points = fluorophores; gray lines join the same
#      fluorophore across bead types (all bead types on a cytometer are
#      compared with the same cell spectrum).
#   b  Forest plot: fold difference in spectral angle of each bead type versus
#      the reference bead (default BD), per cytometer (mixed-model contrasts,
#      Holm-adjusted within cytometer) and pooled over cytometers (additive
#      model; bead types measured on >= `min.cytometers` cytometers), with
#      the exact Holm-adjusted P printed for each. Subtitle: likelihood-ratio tests for a
#      bead effect and for a bead x cytometer interaction, and Kendall's W for
#      agreement of the bead ranking between cytometers.
#
# STRUCTURE OF THE ANALYSIS
#   1. Read Comparison[[ bead ]]$Angle from each cytometer's
#      bead_cell_comparison_results.rds; check each value against a fresh
#      assess.mismatch.angle() on the stored Extraction variants.
#   2. Mixed models on log2(angle) with random intercepts for fluorophore and
#      fluorophore:cytometer (bead_angle_stats.R):
#        - cell-means model (Group = cytometer x bead, all bead types)
#          -> per-cytometer contrasts (vs reference; all pairs)
#        - ML fits: Cytometer / Bead + Cytometer / Bead x Cytometer
#          -> LRT for the bead effect and for the interaction (pooled beads)
#        - REML additive model -> pooled bead contrasts; for each pooled
#          contrast, number of cytometers with the same direction and with
#          Holm P < 0.05 in that direction.
#   3. Rank-based checks: Friedman test and paired Wilcoxon signed-rank tests
#      (Holm) per cytometer, complete fluorophores only; Kendall's W of the
#      bead ranking across cytometers that have all pooled bead types
#      (permutation test).
#   UltraCompSpectral (A8 only) is shown in a and in the A8 contrasts, but is
#   not part of the pooled model, the LRT or Kendall's W.
#
# DATA SOURCES (edit below)
#   <proj.dir>/20260130 beads cells/results_lymphocyte_20261229/
#       <aurora|a8|id7000|xenith>/bead_cell_comparison_results.rds
#   produced by Experiment_1_spectra.R
#   (legacy pipeline, density gating; BUV615/BUV737 labels corrected)
#
# PACKAGES
#   ggplot2, cowplot, ragg, lme4, lmerTest, emmeans (+ AutoSpectral for the
#   angle check)
#
# OUTPUT
#   <output.dir>/Fig2a_*.png, Fig2b_*.png (300 dpi), Figure_2.png,
#   <output.dir>/tables/*.csv
# =============================================================================

# ---- user settings ----------------------------------------------------------

# Package: devtools::load_all() on the dev copy (TRUE) or library(AutoSpectral)
use.load.all <- FALSE
asp.dir      <- "/Users/oliverburton/Bioinformatics/AutoSpectral"

proj.dir    <- Sys.getenv( "BEAD_CELL_DIR", "/Volumes/T7 Shield/Beads vs Cells" )
output.dir  <- file.path( Sys.getenv( "BEAD_CELL_OUT", file.path( proj.dir, "Manuscript" ) ), "Figure_2" )
# Helper functions: AutoSpectral inst/scripts/bead_cell/figure_functions/,
# located with system.file() after the package is loaded (devtools::load_all()
# points system.file() at the source copy in asp.dir).

results.dir <- Sys.getenv( "BEAD_CELL_RESULTS", file.path( proj.dir, "20260130 beads cells", "results_lymphocyte_20261229" ) )

cytometers <- list(
  Aurora = list( results = "aurora" ),
  A8     = list( results = "a8" ),
  ID7000 = list( results = "id7000" ),
  Xenith = list( results = "xenith" )
)
cytometer.order <- names( cytometers )

# Bead types (folder names in the results) and their display labels.
# Edit the labels to the product names for the manuscript.
bead.order  <- c( "BD", "UltraComp", "UltraCompSpectral", "BioLegend", "SpectraComp" )
bead.labels <- c(
  BD                = "BD",
  UltraComp         = "UltraComp",
  UltraCompSpectral = "UltraComp Spectral",
  BioLegend         = "BioLegend",
  SpectraComp       = "SpectraComp"
)
# Colours: manuscript-wide mapping (figure_functions/figure_palettes.R;
# RColorBrewer "Set1" for bead types). Set a named vector here to override.
bead.colors <- NULL
reference.bead <- "BD"            # denominator of the fold differences in b

exclude.fluorophores <- NULL      # extra exclusions, e.g. c( "BV510" )
recompute.check      <- TRUE      # verify stored angles with assess.mismatch.angle()

# Statistics
min.cytometers <- 2               # bead types on fewer cytometers: not pooled
conf.level     <- 0.95
w.n.perm       <- 10000           # permutations for Kendall's W
w.seed         <- 42

# Panel sizes (width, height) in `size.units`
size.units  <- "in"
panel.size  <- list(
  a = c( width = 9.0, height = 4.0 ),
  b = c( width = 7.5, height = 5.0 )
)
figure.size <- c( width = 9.5, height = 9.5 )             # stitched figure
dpi         <- 300
base.size   <- 9

# Panel a options
show.pairs   <- TRUE
jitter.width <- 0.3

# ---- packages and functions -------------------------------------------------

required.packages <- c( "ggplot2", "cowplot", "ragg", "RColorBrewer", "lme4", "lmerTest", "emmeans" )
missing.packages <- required.packages[ !vapply( required.packages, requireNamespace,
                                                logical( 1 ), quietly = TRUE ) ]
if ( length( missing.packages ) > 0 )
  stop( "Install first: install.packages(c(\"",
        paste( missing.packages, collapse = "\", \"" ), "\"))" )
invisible( lapply( c( "ggplot2", "cowplot" ), library, character.only = TRUE ) )

# the package is always loaded: it holds the figure functions
if ( use.load.all ) devtools::load_all( asp.dir ) else library( AutoSpectral )

func.dir <- Sys.getenv( "BEAD_CELL_FUNCTIONS",
                        system.file( "scripts", "bead_cell", "figure_functions", package = "AutoSpectral" ) )
if ( !nzchar( func.dir ) ) stop( "figure_functions not found in the AutoSpectral package (inst/scripts/bead_cell)" )
invisible( lapply( list.files( func.dir, pattern = "\\.R$", full.names = TRUE ), source ) )
if ( is.null( bead.colors ) ) bead.colors <- manuscript.colors()$bead

for ( d in c( output.dir, file.path( output.dir, "tables" ) ) )
  if ( !dir.exists( d ) ) dir.create( d, recursive = TRUE )

save.fig.panel <- function( plot, name, size )
  save.panel( plot, name, output.dir, size[[ "width" ]], size[[ "height" ]],
              units = size.units, dpi = dpi )

write.table.csv <- function( x, name )
  utils::write.csv( x, file.path( output.dir, "tables", paste0( name, ".csv" ) ), row.names = FALSE )

# =============================================================================
# 1. Compile the spectral angles across cytometers
# =============================================================================

angles <- load.bead.angles(
  results.dir = results.dir,
  cytometers = cytometers,
  beads = bead.order,
  exclude.fluorophores = exclude.fluorophores,
  recompute.check = recompute.check
)

bead.order <- intersect( bead.order, unique( angles$Bead ) )
d.model <- prepare.angle.model.data( angles, bead.order, cytometer.order )

message( "Spectral angles: ", nrow( d.model ), " values (",
         length( unique( d.model$Fluorophore ) ), " fluorophores, ",
         nlevels( d.model$Group ), " cytometer x bead combinations)" )

write.table.csv( angles, "Fig2_spectral_angles_long" )
wide <- stats::reshape( angles[ , c( "Cytometer", "Fluorophore", "Bead", "Angle" ) ],
                        idvar = c( "Cytometer", "Fluorophore" ), timevar = "Bead",
                        direction = "wide" )
names( wide ) <- sub( "^Angle\\.", "", names( wide ) )
write.table.csv( wide, "Fig2_spectral_angles_wide" )
write.table.csv( summarize.bead.angles( angles ), "Fig2a_summary_by_cytometer_bead" )

# =============================================================================
# 2. Statistics
# =============================================================================

mm <- fit.bead.angle.models( d.model, reference.bead = reference.bead,
                             min.cytometers = min.cytometers, conf.level = conf.level )
np <- bead.angle.nonparametric( d.model )
kw <- bead.rank.concordance( d.model, beads = mm$pooled.beads, n.perm = w.n.perm, seed = w.seed )

ratio.cols <- function( x ) {
  x$Ratio <- 2^x$Estimate; x$Ratio.lower <- 2^x$Lower; x$Ratio.upper <- 2^x$Upper
  x
}
write.table.csv( mm$group.means, "Fig2b_mixed_geometric_means_by_cytometer" )
write.table.csv( ratio.cols( mm$per.cyto.vs.ref ), "Fig2b_mixed_contrasts_vs_reference_by_cytometer" )
write.table.csv( ratio.cols( mm$per.cyto.pairwise ), "Fig2b_mixed_contrasts_pairwise_by_cytometer" )
write.table.csv( mm$pooled.means, "Fig2b_mixed_geometric_means_pooled" )
write.table.csv( ratio.cols( mm$pooled.vs.ref ), "Fig2b_mixed_contrasts_vs_reference_pooled" )
write.table.csv( mm$pooled.pairwise, "Fig2b_mixed_contrasts_pairwise_pooled_log2" )
write.table.csv( mm$lrt, "Fig2b_likelihood_ratio_tests" )
write.table.csv( mm$variance, "Fig2b_variance_components" )
write.table.csv( np$friedman, "Fig2b_friedman_by_cytometer" )
write.table.csv( np$wilcoxon, "Fig2b_wilcoxon_pairwise_by_cytometer" )
write.table.csv( np$mean.ranks, "Fig2b_mean_ranks_by_cytometer" )
if ( !is.null( kw ) )
  write.table.csv(
    data.frame( Kendall.W = kw$W, P.value = kw$p.value, N.permutations = kw$n.perm,
                Cytometers = paste( kw$cytometers, collapse = ";" ),
                Beads = paste( kw$beads, collapse = ";" ),
                rbind( stats::setNames( as.numeric( t( kw$ranks ) ),
                                        paste0( "Rank.", rep( rownames( kw$ranks ), each = ncol( kw$ranks ) ),
                                                ".", colnames( kw$ranks ) ) ) ),
                check.names = FALSE ),
    "Fig2b_kendall_W_across_cytometers" )

lrt.bead <- mm$lrt[ which( mm$lrt$Test == "Bead effect" ), ]
lrt.int  <- mm$lrt[ which( mm$lrt$Test == "Bead x cytometer interaction" ), ]
message( sprintf( "LRT bead effect: chisq(%d) = %.1f, P = %.3g", lrt.bead$Df, lrt.bead$Chisq,
                  lrt.bead$P.value ) )
message( sprintf( "LRT bead x cytometer: chisq(%d) = %.1f, P = %.3g", lrt.int$Df, lrt.int$Chisq,
                  lrt.int$P.value ) )
if ( !is.null( kw ) )
  message( sprintf( "Kendall's W (%s; %s) = %.2f, permutation P = %.3g",
                    paste( kw$cytometers, collapse = ", " ), paste( kw$beads, collapse = ", " ),
                    kw$W, kw$p.value ) )
print( ratio.cols( mm$pooled.vs.ref )[ , c( "Bead1", "Bead2", "Ratio", "Ratio.lower", "Ratio.upper",
                                            "P.holm", "N.cytometers", "N.same.direction",
                                            "N.significant.same.direction" ) ] )

# =============================================================================
# Panel a: spectral angle by bead type, grouped by cytometer
# =============================================================================

p2a <- plot.bead.angles(
  d.model,
  bead.order = bead.order,
  cytometer.order = cytometer.order,
  bead.colors = bead.colors,
  bead.labels = bead.labels,
  show.pairs = show.pairs,
  jitter.width = jitter.width,
  base.size = base.size
)
save.fig.panel( p2a, "Fig2a_spectral_angle_by_bead_cytometer", panel.size$a )

# =============================================================================
# Panel b: fold difference vs reference bead, per cytometer and pooled
# =============================================================================

subtitle.b <- paste0(
  sprintf( "Bead effect: χ²(%d) = %.1f, %s;  bead × cytometer: χ²(%d) = %.1f, %s",
           lrt.bead$Df, lrt.bead$Chisq, .fmt.p( lrt.bead$P.value ),
           lrt.int$Df, lrt.int$Chisq, .fmt.p( lrt.int$P.value ) ),
  if ( !is.null( kw ) )
    sprintf( "\nRanking agreement across %s: Kendall's W = %.2f, %s (permutation)",
             paste( kw$cytometers, collapse = ", " ), kw$W, .fmt.p( kw$p.value ) ) else ""
)

p2b <- plot.bead.forest(
  per.cyto = mm$per.cyto.vs.ref,
  pooled = mm$pooled.vs.ref,
  reference.bead = reference.bead,
  bead.order = bead.order,
  cytometer.order = cytometer.order,
  bead.colors = bead.colors,
  bead.labels = bead.labels,
  pooled.label = "Pooled",
  subtitle = subtitle.b,
  base.size = base.size
)
save.fig.panel( p2b, paste0( "Fig2b_fold_difference_vs_", reference.bead ), panel.size$b )

# =============================================================================
# Stitched figure
# =============================================================================

figure.2 <- cowplot::plot_grid(
  p2a,
  cowplot::plot_grid( p2b, NULL, ncol = 2, rel_widths = c( 0.8, 0.2 ) ),
  labels = c( "a", "b" ), ncol = 1, rel_heights = c( 1, 1.2 ), label_size = 14
)
save.panel( figure.2, "Figure_2", output.dir, figure.size[[ "width" ]], figure.size[[ "height" ]],
            units = size.units, dpi = dpi )

# =============================================================================
# Objects for Manuscript_figures.R
# =============================================================================

dir.create( file.path( output.dir, "cache" ), showWarnings = FALSE )
saveRDS( list( angles = d.model, per.cyto = mm$per.cyto.vs.ref, pooled = mm$pooled.vs.ref, lrt = mm$lrt, kendall = kw,
               bead.order = bead.order, bead.labels = bead.labels, cytometer.order = cytometer.order ),
         file.path( output.dir, "cache", "Figure_2_objects.rds" ) )
