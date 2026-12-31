# =============================================================================
# Monocyte_block_replicates.R
#
# Did the effect of the monocyte blocking buffer replicate?
#
# Four Aurora experiments compare beads stained with and without the buffer
# against stained cells:
#   23 July 2025    UltraComp; PerCP-eFluor 710 and BV750 (human PBMC), also
#                   other blocking reagents
#    1 August 2025  BioLegend beads; PerCP-eFluor 710 and KB520 (human PBMC),
#                   also CellBlox Plus
#   12 August 2025  UltraComp and SpectraComp; 49 dyes (mouse cells). Taken
#                   from the cache of Supplementary_experiments.R
#   15 August 2025  BD anti-mouse and BioLegend beads; PerCP-eFluor 710 (human
#                   PBMC, with and without the buffer)
#
# Spectra and angles are computed as in Supplementary_experiments.R
# (figure_functions/single_stain_spectra.R). Every condition is one tube.
# Intervals come from resampling the events of the tubes, so they cover event
# sampling only, not the variation between stainings.
#
# INPUT   BEAD_CELL_DIR (default: T7 Shield), including the two zip files
# OUTPUT  <output.dir>/tables/Monocyte_block_replicates.csv
#         <output.dir>/cache/monocyte_block_replicates.rds
# =============================================================================

proj.dir   <- Sys.getenv( "BEAD_CELL_DIR", "/Volumes/T7 Shield/Beads vs Cells" )
output.dir <- file.path( Sys.getenv( "BEAD_CELL_OUT", file.path( proj.dir, "Manuscript" ) ),
                         "Supplementary" )
n.boot <- 200
seed   <- 42

library( AutoSpectral )
if ( requireNamespace( "AutoSpectralRcpp", quietly = TRUE ) ) library( AutoSpectralRcpp )
func.dir <- Sys.getenv( "BEAD_CELL_FUNCTIONS",
                        system.file( "scripts", "bead_cell", "figure_functions", package = "AutoSpectral" ) )
invisible( lapply( list.files( func.dir, pattern = "^[^.].*\\.R$", full.names = TRUE ), source ) )

# FCS files of a zip made on Windows (backslashes in the names)
unzip.fcs <- function( zip.file ) {
  out <- file.path( tempdir(), gsub( "[^A-Za-z0-9]", "_", basename( zip.file ) ) )
  dir.create( out, showWarnings = FALSE )
  utils::unzip( zip.file, exdir = out )
  f <- list.files( out, pattern = "\\.fcs$", recursive = TRUE, full.names = TRUE )
  stats::setNames( f, sub( ".*[\\\\/]", "", f ) )
}
jul <- unzip.fcs( file.path( proj.dir, "20250723 bead cell test.zip" ) )
a15 <- unzip.fcs( file.path( proj.dir, "20250815 BD beads MonoBlock.zip" ) )
a01 <- list.files( file.path( proj.dir, "20250801 BioLegend beads MB", "Extra controls" ),
                   pattern = "^[^.].*\\.fcs$", recursive = TRUE, full.names = TRUE )
names( a01 ) <- basename( a01 )
one <- function( set, start ) {
  hit <- set[ startsWith( names( set ), paste0( start, " " ) ) ]
  if ( length( hit ) != 1 ) stop( start, ": ", length( hit ), " files" )
  unname( hit )
}
tube <- function( set, exp, dye, particle, reagent, stained, unstained )
  data.frame( Experiment = exp, Dye = dye, Particle = particle, Reagent = reagent,
              File = one( set, stained ),
              Unstained = paste( vapply( unstained, one, "", set = set ), collapse = "|" ) )
P <- "PerCP-eFluor 710"
others <- c( "Monocyte block", "CellBlox Plus", "MultiFluor buffer", "Biotinylated antibody",
             "Biotinylated antibody + SA-HRP", "PEG", "Tween-20", "Triton X-100" )
tubes <- rbind(
  tube( jul, "2025-07-23", P, "Cells", "None", "G8", "E7" ),
  tube( jul, "2025-07-23", P, "UltraComp", "None", "C8", "C7" ),
  do.call( rbind, Map( function( r, w ) tube( jul, "2025-07-23", P, "UltraComp", r, w, "C7" ),
                       others, c( "C9", "C10", "C11", "D7", "D8", "D9", "D10", "D11" ) ) ),
  tube( jul, "2025-07-23", "BV750", "Cells", "None", "E8", "E7" ),
  tube( jul, "2025-07-23", "BV750", "UltraComp", "None", "A8", "A7" ),
  do.call( rbind, Map( function( r, w ) tube( jul, "2025-07-23", "BV750", "UltraComp", r, w, "A7" ),
                       others, c( "A9", "A10", "A11", "B7", "B8", "B9", "B10", "B11" ) ) ),
  tube( a01, "2025-08-01", P, "Cells", "None", "A5", "A6" ),
  tube( a01, "2025-08-01", P, "BioLegend", "None", "G6", c( "G1", "G2" ) ),
  tube( a01, "2025-08-01", P, "BioLegend", "Monocyte block", "G7", c( "G1", "G2" ) ),
  tube( a01, "2025-08-01", P, "BioLegend", "CellBlox Plus", "G8", c( "G1", "G2" ) ),
  tube( a01, "2025-08-01", "KB520", "Cells", "None", "A3", "A6" ),
  tube( a01, "2025-08-01", "KB520", "BioLegend", "None", "G3", c( "G1", "G2" ) ),
  tube( a01, "2025-08-01", "KB520", "BioLegend", "Monocyte block", "G4", c( "G1", "G2" ) ),
  tube( a01, "2025-08-01", "KB520", "BioLegend", "CellBlox Plus", "G5", c( "G1", "G2" ) ),
  tube( a15, "2025-08-15", P, "Cells", "None", "A11", "A10" ),
  tube( a15, "2025-08-15", P, "Cells", "Monocyte block", "A12", "A10" ),
  tube( a15, "2025-08-15", P, "BD anti-mouse", "None", "A2", "A1" ),
  tube( a15, "2025-08-15", P, "BD anti-mouse", "Monocyte block", "A3", "A1" ),
  tube( a15, "2025-08-15", P, "BioLegend", "None", "A5", "A4" ),
  tube( a15, "2025-08-15", P, "BioLegend", "Monocyte block", "A6", "A4" ) )
rownames( tubes ) <- NULL

asp <- get.autospectral.param( cytometer = "aurora" )
ch  <- spectral.channels.of( tubes$File[ 1 ], asp )
boot.spectra <- function( st, un, peak, n ) lapply( seq_len( n ), function( b ) tryCatch(
  single.stain.spectrum( st[ sample( nrow( st ), replace = TRUE ), ], un[ sample( nrow( un ), replace = TRUE ), ],
                         peak, ch, asp )$spectrum, error = function( e ) NULL ) )

set.seed( seed )
spec <- list(); boots <- list(); peaks <- list()
for ( i in seq_len( nrow( tubes ) ) ) {
  t <- tubes[ i, ]
  st <- read.events( t$File, ch, asp )
  un <- read.events( strsplit( t$Unstained, "|", fixed = TRUE )[[ 1 ]], ch, asp )
  # the peak detector of the cells (first tube of each dye and experiment)
  k <- paste( t$Experiment, t$Dye )
  if ( is.null( peaks[[ k ]] ) ) peaks[[ k ]] <- find.peak.channel( st, un, ch )
  r <- tryCatch( single.stain.spectrum( st, un, peaks[[ k ]], ch, asp ),
                 error = function( e ) { message( basename( t$File ), ": ", conditionMessage( e ) ); NULL } )
  tubes$Peak[ i ] <- peaks[[ k ]]; tubes$N.events[ i ] <- nrow( st )
  if ( is.null( r ) ) next
  tubes$N.positive[ i ] <- r$n.pos; tubes$Signal[ i ] <- r$signal
  spec[[ as.character( i ) ]]  <- r$spectrum
  boots[[ as.character( i ) ]] <- boot.spectra( st, un, peaks[[ k ]], n.boot )
}
for ( i in seq_len( nrow( tubes ) ) ) {
  ref <- which( tubes$Experiment == tubes$Experiment[ i ] & tubes$Dye == tubes$Dye[ i ] &
                  tubes$Particle == "Cells" & tubes$Reagent == "None" )
  a <- spec[[ as.character( ref ) ]]; b <- spec[[ as.character( i ) ]]
  if ( is.null( a ) || is.null( b ) || ref == i ) next
  tubes$Angle[ i ] <- spectral.angle.deg( a, b )
  ba <- unlist( Map( function( x, y ) if ( is.null( x ) || is.null( y ) ) NULL else spectral.angle.deg( x, y ),
                     boots[[ as.character( ref ) ]], boots[[ as.character( i ) ]] ) )
  tubes[ i, c( "Lower", "Upper" ) ] <- stats::quantile( ba, c( 0.025, 0.975 ) )
}
tubes$File <- basename( gsub( "\\", "/", tubes$File, fixed = TRUE ) )
tubes$Unstained <- vapply( strsplit( tubes$Unstained, "|", fixed = TRUE ), function( x )
  paste( basename( gsub( "\\", "/", x, fixed = TRUE ) ), collapse = "; " ), "" )
for ( d in file.path( output.dir, c( "tables", "cache" ) ) ) dir.create( d, recursive = TRUE, showWarnings = FALSE )
utils::write.csv( tubes, file.path( output.dir, "tables", "Monocyte_block_replicates.csv" ), row.names = FALSE )
saveRDS( list( tubes = tubes, spectra = spec, channels = ch ),
         file.path( output.dir, "cache", "monocyte_block_replicates.rds" ) )
print( tubes[ , c( "Experiment", "Dye", "Particle", "Reagent", "Peak", "N.events", "N.positive", "Signal", "Angle", "Lower", "Upper" ) ], digits = 3 )
