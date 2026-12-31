# Figure_instrument_comparison.R
#
# Bead-vs-cell manuscript: panels from Laura's instrument comparison (EXP 2;
# PBMC, BD CompBeads, BD CompBeads Plus and SpectraComp dim/bright beads; ten
# CD4 conjugates; Aurora, S8 and A5 SE 19 Oct 2023, ID7000 14 Feb 2024).
# Reproduces every panel from the raw FCS files. One tube per dye and control
# set, so points are fluorophores, not replicates.
#
# Panels (March 2026 layout, with Laura's slide comments of 6 Oct 2026):
#   Fig1a  BV650 spectral mismatch (beads vs cells) and biplots (cells vs BD
#          CompBeads)
#   Fig2   spectral angle by bead type; BV711 and PerCP-Cy5.5 cells unmixed with
#          cells or beads, overlaid, one plot per cytometer
#   Fig3a  PerCP-Cy5.5 brightness; one overlay per cytometer (dim, bright, cells)
#   Fig3b  ID7000 gate placement: one overlaid example (dim beads); angle vs
#          brightness
#   Supp   create.biplot() grids behind Fig3a; SSI heatmaps
# Functions: figure_functions/instrument_comparison_data.R and
# figure_functions/plot_instrument_comparison.R.

# --- settings ---------------------------------------------------------------
if ( !exists( "exp.dir" ) )
  exp.dir <- "/Volumes/Oliver T7 4/Bead-cell paper/EXP/EXP 2_Laura_instruments comparison"
if ( !exists( "output.dir" ) )
  output.dir <- "/Volumes/Oliver T7 4/Bead-cell paper/Laura panels rebuild/R"

# TRUE: load AutoSpectral and the figure functions from asp.dir;
# FALSE: use the installed package
if ( !exists( "use.load.all" ) ) use.load.all <- FALSE
if ( !exists( "asp.dir" ) ) asp.dir <- "/Users/oliverburton/Bioinformatics/AutoSpectral"

# Width basis of the biexponential scale. -1000 is create.biplot()'s default and
# shows the Aurora and S8 negatives as one population. The ID7000 and A5 SE
# signals are much smaller, and -1000 squashes them onto the axis.
width.basis <- c( Aurora = -1000, S8 = -1000, ID7000 = -100, A5SE = -100 )

cytometers      <- c( "Aurora", "S8", "ID7000", "A5SE" )
biplot.cyto     <- c( "Aurora", "S8", "ID7000" )
overlay.dyes    <- c( "BV711", "PerCP-Cy5.5" )
example.dye     <- "PerCP-Cy5.5"
# Gate placement example: stained dye and channel. Of the ID7000 pairs with a
# large error, this one changes most between the dim and bright gates.
gate.example    <- c( "BUV496", "BUV395" )

# --- set-up -----------------------------------------------------------------
if ( use.load.all ) {
  pkgload::load_all( asp.dir )
  function.dir <- file.path( asp.dir, "inst/scripts/bead_cell/figure_functions" )
} else {
  library( AutoSpectral )
  function.dir <- Sys.getenv( "BEAD_CELL_FUNCTIONS",
                              system.file( "scripts/bead_cell/figure_functions", package = "AutoSpectral" ) )
}
for ( f in c( "figure_palettes.R", "figure_helpers.R", "create_brightness_biplot.R", "plot_bead_angles.R",
              "instrument_comparison_data.R", "plot_instrument_comparison.R" ) )
  source( file.path( function.dir, f ) )
table.dir <- file.path( output.dir, "tables" )
dir.create( table.dir, recursive = TRUE, showWarnings = FALSE )
write.table.csv <- function( x, name ) utils::write.csv( x, file.path( table.dir, paste0( name, ".csv" ) ), row.names = FALSE )

colors <- instrument.colors()
asp    <- lapply( stats::setNames( cytometers, cytometers ), instrument.asp )

# --- data -------------------------------------------------------------------
data    <- lapply( stats::setNames( cytometers, cytometers ), function( cy ) load.instrument.controls( exp.dir, cy ) )
results <- lapply( data, analyse.instrument )
gates   <- lapply( data, analyse.gate.placement )

angles <- do.call( rbind, lapply( results, `[[`, "table" ) )
tiers  <- do.call( rbind, lapply( gates, `[[`, "table" ) )
fits   <- fit.brightness.slope( tiers )
write.table.csv( angles, "angles_and_SSI" )
write.table.csv( tiers, "gate_placement" )
write.table.csv( fits, "brightness_regression" )
write.table.csv( do.call( rbind, lapply( cytometers, function( cy ) do.call( rbind, lapply( names( results[[ cy ]]$ssi ), function( ct )
  data.frame( Cytometer = cy, Control = ct, Stained = instrument.dyes, results[[ cy ]]$ssi[[ ct ]], check.names = FALSE ) ) ) ) ), "SSI_matrices" )

# --- Figure 1a: BV650 -------------------------------------------------------
spectra <- lapply( biplot.cyto, function( cy )
  plot.instrument.spectra( results[[ cy ]]$matrices, "BV650", colors, asp[[ cy ]], title = cy,
                           show.legend = cy == utils::tail( biplot.cyto, 1 ) ) )
save.panel( cowplot::plot_grid( plotlist = spectra, ncol = 1, rel_heights = c( 1, 1, 1.07 ) ), "Fig1a_BV650_spectra", output.dir, 7.2, 9 )
for ( cy in biplot.cyto )
  save.panel( plot.instrument.biplots( data[[ cy ]], results[[ cy ]]$matrices, "BV650", c( "Cells", "BD" ),
                                       asp[[ cy ]], width.basis[[ cy ]] ),
              paste0( "Fig1a_BV650_biplots_", cy ), output.dir, 9, 5.2 )

# --- Figure 2: bead comparison ----------------------------------------------
bead.order <- c( "BD", "BDPlus", "SpectraCompDim", "SpectraCompBright" )
save.panel( plot.bead.angles( angles[ angles$Bead != "Cells", ], bead.order = bead.order, cytometer.order = cytometers,
                              bead.colors = colors, bead.labels = instrument.control.labels ),
            "Fig2a_spectral_angle", output.dir, 7.2, 3.4 )
overlay <- function( cy, matrices, dye, colors, labels, title = cy )
  plot.instrument.overlay( data[[ cy ]], matrices, dye,
                           worst.channel( lapply( matrices[ names( matrices ) != "Cells" ], function( m ) instrument.ssi( data[[ cy ]], m ) ), dye ),
                           asp[[ cy ]], colors, labels, title, width.basis[[ cy ]] )
save.panel( cowplot::plot_grid( plotlist = unlist( lapply( overlay.dyes, function( f ) lapply( cytometers, function( cy )
  overlay( cy, results[[ cy ]]$matrices[ c( "Cells", "BD" ) ], f, colors, instrument.control.labels ) ) ), recursive = FALSE ),
  nrow = length( overlay.dyes ) ), "Fig2b_overlay_cells_vs_BD", output.dir, 9.6, 5 )

# --- Figure 3a: dim vs bright beads -----------------------------------------
dim.bright <- c( "Cells", "SpectraCompDim", "SpectraCompBright" )
save.panel( cowplot::plot_grid( plotlist = c(
  lapply( biplot.cyto, function( cy ) plot.instrument.histogram( data[[ cy ]], example.dye, dim.bright, asp[[ cy ]], colors, cy, width.basis[[ cy ]] ) ),
  lapply( biplot.cyto, function( cy ) overlay( cy, results[[ cy ]]$matrices[ dim.bright ], example.dye, colors, instrument.control.labels, NULL ) ) ),
  nrow = 2, rel_heights = c( 0.8, 1 ), align = "v", axis = "lr" ), "Fig3a_dim_vs_bright_overlay", output.dir, 7.2, 4.8 )
for ( cy in biplot.cyto )
  save.panel( plot.instrument.biplots( data[[ cy ]], results[[ cy ]]$matrices, example.dye,
                                       c( "SpectraCompDim", "SpectraCompBright" ), asp[[ cy ]], width.basis[[ cy ]] ),
              paste0( "Supp_dim_vs_bright_biplots_", cy ), output.dir, 9, 5.2 )

# --- Figure 3b: gate placement ----------------------------------------------
gate.colors <- c( Cells = colors[[ "Cells" ]], stats::setNames( RColorBrewer::brewer.pal( 9, "Oranges" )[ c( 4, 6, 8 ) ], c( "High", "Middle", "Low" ) ) )
gate.labels <- c( Cells = "Cells", High = "Brightest 25%", Middle = "Middle 50%", Low = "Dimmest 25%" )
save.panel( plot.instrument.overlay( data$ID7000, c( results$ID7000$matrices[ "Cells" ], gates$ID7000$matrices$SpectraCompDim ),
                                     gate.example[ 1 ], gate.example[ 2 ], asp$ID7000, gate.colors, gate.labels,
                                     "ID7000, SpectraComp dim", width.basis[[ "ID7000" ]] ),
            "Fig3b_gate_placement_ID7000", output.dir, 3, 3 )
save.panel( plot.brightness.regression( tiers, fits, colors ), "Fig3b_angle_vs_brightness", output.dir, 7.2, 2.9 )

# --- Supplementary: SSI -----------------------------------------------------
save.panel( plot.instrument.ssi( results ), "Supp_SSI_heatmaps", output.dir, 7.2, 5.4 )

# --- Objects for Manuscript_figures.R ----------------------------------------
# (Figures 1a,b, 2a,b and 3, and the supplementary figure; no raw events)
overlay.args <- function( cy, matrices, dye, colors, labels, y = worst.channel( lapply( matrices[ names( matrices ) != "Cells" ],
                          function( m ) instrument.ssi( data[[ cy ]], m ) ), dye ) )
  instrument.overlay.args( data[[ cy ]], matrices, dye, y, asp[[ cy ]], colors, labels, width.basis[[ cy ]] )
per.cyto <- function( cy, f ) lapply( stats::setNames( cy, cy ), f )
objects <- list(
  asp = asp, width.basis = width.basis, colors = colors, labels = instrument.control.labels, bead.order = bead.order,
  angles = angles, tiers = tiers, fits = fits, matrices = lapply( results, `[[`, "matrices" ), ssi = lapply( results, `[[`, "ssi" ),
  pool = per.cyto( biplot.cyto, function( cy ) lapply( results[[ cy ]]$matrices[ c( "Cells", "BD" ) ], function( m ) unmix.ols( data[[ cy ]]$pool, m ) ) ),
  beads = lapply( stats::setNames( overlay.dyes, overlay.dyes ), function( f ) per.cyto( cytometers, function( cy )
    overlay.args( cy, results[[ cy ]]$matrices[ c( "Cells", "BD" ) ], f, colors, instrument.control.labels ) ) ),
  dim.bright = per.cyto( biplot.cyto, function( cy ) overlay.args( cy, results[[ cy ]]$matrices[ dim.bright ], example.dye, colors, instrument.control.labels ) ),
  histogram = per.cyto( biplot.cyto, function( cy ) list( settings = data[[ cy ]]$settings, gated = lapply( data[[ cy ]]$gated[ dim.bright ], function( g )
    stats::setNames( list( g[[ example.dye ]][ , data[[ cy ]]$settings$peak[[ example.dye ]], drop = FALSE ] ), example.dye ) ) ) ),
  gate.example = overlay.args( "ID7000", c( results$ID7000$matrices[ "Cells" ], gates$ID7000$matrices$SpectraCompDim ), gate.example[ 1 ],
                               gate.colors, gate.labels, y = gate.example[ 2 ] ) )
cache.dir <- file.path( Sys.getenv( "BEAD_CELL_OUT", output.dir ), "Instruments", "cache" )
dir.create( cache.dir, recursive = TRUE, showWarnings = FALSE )
saveRDS( objects, file.path( cache.dir, "Instruments_objects.rds" ) )
writeLines( utils::capture.output( utils::sessionInfo() ), file.path( output.dir, "sessionInfo.txt" ) )
