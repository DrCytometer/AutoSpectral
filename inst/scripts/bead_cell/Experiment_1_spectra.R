# =============================================================================
# Experiment_1_spectra.R  --  reference spectra of Experiment 1, all cytometers
# =============================================================================
#
# AIM
#   Spectra, brightness and spectral variants of the cells and of every bead
#   type of Experiment 1 (January-February 2026), and the bead-cell comparison
#   used by Figures 1, 2 and 4 (run.bead.cell.comparison(), gated pipeline).
#
# GATES
#   Cells: density-based lymphocyte gate (define.lymphocyte.gate()), drawn once
#     per cytometer on the unstained cells after removal of doublets and
#     saturated events, and used for the unstained and every stained control.
#   Beads: landmark gates (define.gate.landmarks(), default settings), one per
#     bead type and cytometer.
#
# SETTINGS (environment variables)
#   BEAD_CELL_DIR        project folder
#   BEAD_CELL_RESULTS    output folder (default: results_lymphocyte_20261229 in
#                        "20260130 beads cells")
#   BEAD_CELL_BEAD_CACHE optional folder of an earlier run: its bead extractions
#                        (<cytometer>/<bead>/<bead>_extraction_legacy.rds) are
#                        copied and not repeated. The bead gates have not changed
#                        since the run of 6 December 2026 (results_density_20261206).
#   BEAD_CELL_FUNCTIONS  folder of the figure functions
#
# OUTPUT
#   <results>/<aurora|a8|id7000|xenith>/bead_cell_comparison_results.rds
#   <results>/<cytometer>/lymphocyte_gate.csv
# =============================================================================

library( AutoSpectral )
if ( requireNamespace( "AutoSpectralRcpp", quietly = TRUE ) ) library( AutoSpectralRcpp )

proj.dir    <- Sys.getenv( "BEAD_CELL_DIR", "/Volumes/T7 Shield/Beads vs Cells" )
expt.dir    <- file.path( proj.dir, "20260130 beads cells" )
results.dir <- Sys.getenv( "BEAD_CELL_RESULTS", file.path( expt.dir, "results_lymphocyte_20261229" ) )
bead.cache  <- Sys.getenv( "BEAD_CELL_BEAD_CACHE", "" )
func.dir <- Sys.getenv( "BEAD_CELL_FUNCTIONS",
                        system.file( "scripts", "bead_cell", "figure_functions", package = "AutoSpectral" ) )
invisible( lapply( list.files( func.dir, pattern = "^[^.].*\\.R$", full.names = TRUE ), source ) )

folders <- list(
  aurora = list( asp = "aurora", root = "Aurora Oliver Burton 30th January 2026/Raw/%s/Group_001",
                 sets = c( Cells = "Cells", UltraComp = "UltraComp", BioLegend = "BioLegend",
                           BD = "BD Beads", SpectraComp = "Spectracomps" ) ),
  a8     = list( asp = "discover", root = "20260203_A8_data/Admin/Oliver 030226/Plate_%s",
                 sets = c( Cells = "Cells", UltraComp = "UltraComp", BioLegend = "BioLegend",
                           BD = "BD Beads", SpectraComp = "Spectracomps",
                           UltraCompSpectral = "UltraComp Spectral" ) ),
  id7000 = list( asp = "id7000", root = "Oliver 30012026 ID7000/%s/Single Positive Controls",
                 sets = c( Cells = "Cells", BD = "BD Beads", SpectraComp = "Spectracomps" ) ),
  xenith = list( asp = "xenith", root = "Oliver Burton 30th January 2026 Xenith/%s",
                 sets = c( Cells = "Cells", BD = "BD Beads", SpectraComp = "Spectracomps",
                           BioLegend = "BioLegend", UltraComp = "UltraComp" ) )
)
if ( !exists( "which.cytometers" ) ) which.cytometers <- names( folders )

for ( cy in which.cytometers ) {
  asp <- get.autospectral.param( cytometer = folders[[ cy ]]$asp )
  sets <- folders[[ cy ]]$sets
  dirs <- vapply( sets, function( s ) file.path( expt.dir, sprintf( folders[[ cy ]]$root, s ) ), character( 1 ) )
  out <- file.path( results.dir, cy )
  dir.create( out, recursive = TRUE, showWarnings = FALSE )

  gate.lists <- lapply( names( dirs ), function( p ) {
    control.file <- file.path( dirs[[ p ]], "fcs_control_file.csv" )
    control <- utils::read.csv( control.file, strip.white = TRUE )
    gate <- if ( p == "Cells" ) {
      unstained <- file.path( dirs[[ p ]], control$filename[ control$fluorophore == "AF" ] )
      channels <- setdiff( unique( control$channel ), c( "", NA ) )
      g <- define.lymphocyte.gate( read.events( unstained, channels, asp ), asp$default.scatter.parameter[ 1:2 ] )
      utils::write.csv( as.data.frame( g ), file.path( out, "lymphocyte_gate.csv" ), row.names = FALSE )
      c( g, list( i = seq_along( g$x ) ) )   # corner index, required by check.gates()
    } else {
      cached <- file.path( bead.cache, cy, p, paste0( p, "_extraction_legacy.rds" ) )
      if ( nzchar( bead.cache ) && file.exists( cached ) ) {
        for ( f in c( basename( cached ), file.path( "table_spectra", list.files( file.path( dirname( cached ), "table_spectra" ) ) ) ) ) {
          target <- file.path( out, p, f )
          dir.create( dirname( target ), recursive = TRUE, showWarnings = FALSE )
          source <- file.path( dirname( cached ), f )
          if ( !file.exists( target ) ) writeBin( readBin( source, "raw", file.size( source ) ), target )
        }
        return( NULL )                       # extraction is read from the copy
      }
      define.gate.landmarks( control.file = control.file, control.dir = dirs[[ p ]], asp = asp,
                             gate.name = control$gate.name[ 1 ], verbose = FALSE,
                             output.dir = out, filename = paste0( p, "_" ) )
    }
    stats::setNames( list( gate ), control$gate.name[ 1 ] )
  } )
  names( gate.lists ) <- names( dirs )

  run.bead.cell.comparison( particle.dirs = dirs, asp = asp, gate.lists = gate.lists, result.dir = out,
                            legacy.pipeline = TRUE, legacy.gating.system = "density", figures = FALSE )
  message( cy, " finished" )
}
