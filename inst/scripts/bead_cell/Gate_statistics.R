# =============================================================================
# Gate_statistics.R  --  events in the scatter gates of Experiment 1
# =============================================================================
#
# AIM
#   Report, for every control file of Experiment 1 (January-February 2026), the
#   events acquired and the events inside the scatter gate (MIFlowCyt 4.4.2),
#   and the corners of every gate (MIFlowCyt 4.4.3).
#
# GATES
#   One gate per particle type and cytometer, as in Experiment_1_spectra.R.
#   Cells: density-based lymphocyte gate (define.lymphocyte.gate()) on the
#   clean unstained cells. Beads: define.gate.landmarks(), default settings:
#   the 2,000 brightest events of every stained control in its peak detector
#   are pooled, and the gate is the convex hull of the densest 70 % of them.
#
# OUTPUT
#   <work.dir>/Gates/tables/Gate_statistics.csv, Gate_boundaries.csv
# =============================================================================

library( AutoSpectral )
in.polygon <- utils::getFromNamespace( ".point.in.polygon", "AutoSpectral" )

func.dir <- Sys.getenv( "BEAD_CELL_FUNCTIONS",
                        system.file( "scripts", "bead_cell", "figure_functions", package = "AutoSpectral" ) )
invisible( lapply( list.files( func.dir, pattern = "^[^.].*\\.R$", full.names = TRUE ), source ) )

proj.dir   <- Sys.getenv( "BEAD_CELL_DIR", "/Volumes/T7 Shield/Beads vs Cells" )
work.dir   <- Sys.getenv( "BEAD_CELL_OUT", file.path( proj.dir, "Manuscript" ) )
output.dir <- file.path( work.dir, "Gates" )
for ( d in file.path( output.dir, c( "tables", "figures" ) ) ) dir.create( d, recursive = TRUE, showWarnings = FALSE )

exp.dir <- file.path( proj.dir, "20260130 beads cells" )
folders <- list(
  Aurora = list( asp = "aurora", root = "Aurora Oliver Burton 30th January 2026/Raw/%s/Group_001",
                 sets = c( Cells = "Cells", `BD CompBeads` = "BD Beads", UltraComp = "UltraComp",
                           BioLegend = "BioLegend", SpectraComp = "Spectracomps" ) ),
  A8     = list( asp = "discover", root = "20260203_A8_data/Admin/Oliver 030226/Plate_%s",
                 sets = c( Cells = "Cells", `BD CompBeads` = "BD Beads", UltraComp = "UltraComp",
                           `UltraComp Spectral` = "UltraComp Spectral", BioLegend = "BioLegend",
                           SpectraComp = "Spectracomps" ) ),
  ID7000 = list( asp = "id7000", root = "Oliver 30012026 ID7000/%s/Single Positive Controls",
                 sets = c( Cells = "Cells", `BD CompBeads` = "BD Beads", SpectraComp = "Spectracomps" ) ),
  Xenith = list( asp = "xenith", root = "Oliver Burton 30th January 2026 Xenith/%s",
                 sets = c( Cells = "Cells", `BD CompBeads` = "BD Beads", UltraComp = "UltraComp",
                           BioLegend = "BioLegend", SpectraComp = "Spectracomps" ) )
)

counts <- list()
corners <- list()
scatter <- list()      # unstained cells and their gate, for Figure S1
for ( cy in names( folders ) ) {
  asp <- get.autospectral.param( cytometer = folders[[ cy ]]$asp )
  sc  <- asp$default.scatter.parameter[ 1:2 ]
  for ( p in names( folders[[ cy ]]$sets ) ) {
    dir <- file.path( exp.dir, sprintf( folders[[ cy ]]$root, folders[[ cy ]]$sets[[ p ]] ) )
    control <- utils::read.csv( file.path( dir, "fcs_control_file.csv" ), strip.white = TRUE )
    gate <- if ( p == "Cells" ) {
      af <- file.path( dir, control$filename[ control$fluorophore %in% c( "AF", "Negative" ) ][ 1 ] )
      unstained <- read.events( af, spectral.channels.of( af, asp ), asp )[ , sc ]
      g <- define.lymphocyte.gate( unstained, sc )
      scatter[[ cy ]] <- list( events = unstained[ seq_len( min( 40000, nrow( unstained ) ) ), ], gate = g )
      g
    } else define.gate.landmarks( control.file = file.path( dir, "fcs_control_file.csv" ), control.dir = dir,
                                  asp = asp, gate.name = control$gate.name[ 1 ], verbose = FALSE,
                                  output.dir = file.path( output.dir, "figures" ), filename = paste0( cy, "_" ) )
    corners[[ paste( cy, p ) ]] <- data.frame( Cytometer = cy, Particle = p, Corner = seq_along( gate$x ),
                                               FSC.A = signif( gate$x, 5 ), SSC.A = signif( gate$y, 5 ) )
    counts[[ paste( cy, p ) ]] <- do.call( rbind, lapply( seq_len( nrow( control ) ), function( i ) {
      x  <- readFCS( file.path( dir, control$filename[ i ] ) )
      ok <- in.polygon( x[ , sc[ 1 ] ], x[ , sc[ 2 ] ], gate$x, gate$y ) != 0
      data.frame( Cytometer = cy, Particle = p, File = control$filename[ i ],
                  Fluorochrome = control$fluorophore[ i ], Events = nrow( x ), In.gate = sum( ok ),
                  Percent = round( 100 * mean( ok ), 1 ) )
    } ) )
    message( cy, " ", p, ": ", nrow( counts[[ paste( cy, p ) ]] ), " files, median ",
             stats::median( counts[[ paste( cy, p ) ]]$In.gate ), " events in the gate" )
  }
}
utils::write.csv( do.call( rbind, counts ), file.path( output.dir, "tables", "Gate_statistics.csv" ), row.names = FALSE )
utils::write.csv( do.call( rbind, corners ), file.path( output.dir, "tables", "Gate_boundaries.csv" ), row.names = FALSE )
dir.create( file.path( output.dir, "cache" ), showWarnings = FALSE )
saveRDS( scatter, file.path( output.dir, "cache", "Lymphocyte_gates.rds" ) )
