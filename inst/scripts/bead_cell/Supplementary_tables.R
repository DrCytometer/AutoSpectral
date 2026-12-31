# =============================================================================
# Supplementary_tables.R  --  data tables S3 and S5 to S7 of the manuscript
# =============================================================================
#
# AIM
#   Collect the results of Figure_1.R to Figure_4.R, Background_figure.R,
#   Supplementary_experiments.R, Monocyte_block_replicates.R, CaptureBody.R
#   and Figure_instrument_comparison.R in readable tables, one CSV file per sheet.
#   Run it after those scripts.
#
# TABLES
#   S3   spectral angle of every fluorochrome, bead product and cytometer
#   S5   model estimates (bead product, dye class, fluorochrome properties)
#   S6   titration (a), monocyte blocking buffer (b), replication (c),
#        repeats of the monocyte block (d), CaptureBody (e), instrument
#        comparison with human cells (f)
#   S7   unmixing panels and condition numbers
#
# DATA SOURCES
#   <work.dir>/Figure_<n>/{tables,cache}, <work.dir>/Supplementary/tables
#
# OUTPUT
#   <work.dir>/Figures/tables/Table_S*.csv
# =============================================================================

proj.dir   <- Sys.getenv( "BEAD_CELL_DIR", "/Volumes/T7 Shield/Beads vs Cells" )
work.dir   <- Sys.getenv( "BEAD_CELL_OUT", file.path( proj.dir, "Manuscript" ) )
output.dir <- file.path( work.dir, "Figures", "tables" )
dir.create( output.dir, recursive = TRUE, showWarnings = FALSE )

tab  <- function( folder, name ) utils::read.csv( file.path( work.dir, folder, "tables", paste0( name, ".csv" ) ), check.names = FALSE )
save <- function( x, name ) utils::write.csv( x, file.path( output.dir, paste0( name, ".csv" ) ), row.names = FALSE, na = "" )
func.dir <- Sys.getenv( "BEAD_CELL_FUNCTIONS",
                        system.file( "scripts", "bead_cell", "figure_functions", package = "AutoSpectral" ) )
source( file.path( func.dir, "bead_angle_data.R" ) )   # is.excluded.control()
bead.names <- c( BD = "BD CompBeads", UltraComp = "UltraComp", UltraCompSpectral = "UltraComp Spectral",
                 BioLegend = "BioLegend", SpectraComp = "SpectraComp" )

o4 <- readRDS( file.path( work.dir, "Figure_4", "cache", "Figure_4_objects.rds" ) )
class.names <- o4$class.labels

# S3: angles, one column per bead product
a <- tab( "Figure_2", "Fig2_spectral_angles_wide" )
info <- tab( "Figure_4", "Fig4_fluorophore_class_and_emission" )
i <- match( a$Fluorophore, info$Fluorophore )
s3 <- data.frame( Cytometer = a$Cytometer, Fluorochrome = a$Fluorophore, Class = class.names[ info$Class[ i ] ],
                  Emission.nm = info$Emission.nm[ i ], round( a[ , names( bead.names ) ], 2 ), check.names = FALSE )
names( s3 )[ 5:9 ] <- paste( bead.names, "angle (degrees)" )
v <- o4$variability
s3[[ "Variation on cells beyond noise (degrees)" ]] <- signif( v$Variability[ match(
  paste( s3$Cytometer, s3$Fluorochrome, "Cells" ), paste( v$Cytometer, v$Fluorophore, v$Particle ) ) ], 3 )
m <- o4$fl.mean
x <- is.excluded.control( s3$Cytometer, "UltraCompSpectral", s3$Fluorochrome )
s3[[ "UltraComp Spectral angle (degrees)" ]] <- ifelse( x, "excluded (failed control)", s3[[ "UltraComp Spectral angle (degrees)" ]] )
s3[[ "Spectral complexity (participation ratio / detectors)" ]] <- signif(
  m$Messiness.PR[ match( paste( s3$Cytometer, s3$Fluorochrome ), paste( m$Cytometer, m$Fluorophore ) ) ], 3 )
save( s3, "Table_S3_angles" )

# S5: estimates as ratios
ratios <- function( e, model, term ) data.frame(
  Model = model, Cytometer = e$Cytometer, Term = term, Ratio = round( 2^e$Estimate, 3 ),
  Lower.95 = round( 2^e$Lower, 3 ), Upper.95 = round( 2^e$Upper, 3 ), P = signif( e$P.value, 3 ), P.Holm = signif( e$P.holm, 3 ) )
b.pool <- tab( "Figure_2", "Fig2b_mixed_contrasts_vs_reference_pooled" )
b.cyto <- tab( "Figure_2", "Fig2b_mixed_contrasts_vs_reference_by_cytometer" )
bead.term <- function( e ) paste( bead.names[ e$Bead1 ], "vs", bead.names[ e$Bead2 ] )
class.term <- function( e ) paste( class.names[ e$Class ], "vs", tolower( class.names[[ "Small" ]] ) )
property <- c( log2.Vbead = "Variation on beads", log2.Vcell = "Variation on cells", log2.Mess.PR = "Participation ratio",
               log2.Mess.Linf = "Mean / peak", log2.Emission = "Emission wavelength" )
slope.term <- function( e ) paste( property[ e$Predictor ], "(per doubling)" )
b <- o4$est.b
s5 <- rbind(
  ratios( b.pool, "Spectral angle: bead product", bead.term( b.pool ) ),
  ratios( b.cyto, "Spectral angle: bead product", bead.term( b.cyto ) ),
  ratios( o4$est.a, "Spectral angle: dye class", class.term( o4$est.a ) ),
  ratios( b, paste( "Spectral variation on", tolower( b$Group ) ), class.term( b ) ),
  ratios( o4$est.c, "Spectral angle: variation on beads and cells, fitted together", slope.term( o4$est.c ) ),
  ratios( o4$est.d$PR, "Spectral angle: complexity", slope.term( o4$est.d$PR ) ),
  ratios( o4$est.d$Linf, "Spectral angle: complexity, alternative measure", slope.term( o4$est.d$Linf ) ),
  ratios( o4$est.f, "Spectral angle: emission wavelength", slope.term( o4$est.f ) ) )
save( s5, "Table_S5_model_estimates" )

# S6: supplementary experiments
t <- tab( "Supplementary", "Titration_angles" )
save( data.frame( Cytometer = t$Cytometer, Fluorochrome = t$Dye, Particle = t$Particle, `Labeled antibody (ug/ml)` = t$Amount,
                  `Unlabeled antibody` = ifelse( t$Unlabeled, "6.67 ug/ml", "none" ), `Peak detector` = t$Peak,
                  `Positive events` = t$N.positive, `Median signal above background` = signif( t$Signal, 4 ),
                  `Angle vs cells at 20 ug/ml (degrees)` = round( t$Angle.vs.cells, 2 ), Included = ifelse( t$Kept %in% TRUE, "yes", "no" ),
                  check.names = FALSE ), "Table_S6a_titration" )
k <- tab( "Supplementary", "Monocyte_block_paired" )
save( data.frame( Bead = bead.names[ k$Bead ], Fluorochrome = k$Dye, `Angle, no buffer (degrees)` = round( k$Angle.vs.cells.none, 2 ),
                  `Angle, with buffer (degrees)` = round( k$Angle.vs.cells.block, 2 ), `Signal, no buffer` = signif( k$Signal.none, 4 ),
                  `Signal, with buffer` = signif( k$Signal.block, 4 ), check.names = FALSE ), "Table_S6b_monocyte_block" )
r <- tab( "Supplementary", "Replication_angles" )
r <- stats::reshape( r[ , c( "Fluorophore", "Bead", "Angle" ) ], idvar = "Fluorophore", timevar = "Bead", direction = "wide" )
names( r ) <- c( "Fluorochrome", paste( bead.names[ sub( "Angle.", "", names( r )[ -1 ] ) ], "angle (degrees)" ) )
r[ -1 ] <- round( r[ -1 ], 2 )
save( r[ order( r$Fluorochrome ), ], "Table_S6c_replication" )

cb <- readRDS( file.path( work.dir, "CaptureBody", "cache", "CaptureBody_objects.rds" ) )
w <- cb$angles
wide <- function( v, digits ) {
  x <- stats::reshape( w[ , c( "Set", "Marker", "Fluorophore", v ) ], idvar = c( "Marker", "Fluorophore" ), timevar = "Set", direction = "wide" )
  x[ paste0( v, ".", c( "Direct", "CaptureBody", "BD", "BioLegend" ) ) ]
}
ids <- unique( w[ , c( "Marker", "Fluorophore" ) ] )
sets <- c( "directly stained cells", "CaptureBody-coated cells", "BD anti-mouse beads", "BioLegend beads" )
an <- wide( "Angle" )[ -1 ]; names( an ) <- paste0( "Angle, ", sets[ -1 ], " (degrees)" )
sg <- wide( "Signal" ); names( sg ) <- paste0( "Signal, ", sets )
save( data.frame( Marker = ids$Marker, Fluorochrome = ids$Fluorophore, round( an, 2 ), signif( sg, 4 ), check.names = FALSE ), "Table_S6e_CaptureBody" )

# S6g: every dye of the thinned panel into every other
g <- cb$ssi[ cb$ssi$Channel != "AF" & cb$ssi$Channel != cb$ssi$Fluorophore, ]
save( data.frame( `Stained fluorochrome` = g$Fluorophore, `Unmixed into` = g$Channel, round( g[ , c( "CaptureBody", "BD", "BioLegend" ) ], 2 ), check.names = FALSE ) |>
        stats::setNames( c( "Stained fluorochrome", "Unmixed into", paste( "SSI,", sets[ -1 ] ) ) ), "Table_S6g_CaptureBody_SSI" )

h <- readRDS( file.path( work.dir, "Instruments", "cache", "Instruments_objects.rds" ) )
ha <- h$angles[ h$angles$Bead != "Cells", ]
save( data.frame( Cytometer = ha$Cytometer, Bead = h$labels[ ha$Bead ], Fluorochrome = ha$Fluorophore, `Positive events` = ha$N.positive,
                  `Angle (degrees)` = round( ha$Angle, 2 ), `Angle without the 320 nm detectors (degrees; ID7000)` = round( ha$Angle.no.320nm, 2 ),
                  `Mean absolute SSI` = round( ha$Mean.abs.SSI, 2 ), check.names = FALSE ), "Table_S6f_human_cells" )

# S7: panels, read from the channels of the unmixing results
channels <- function( folder, name, drop = character() ) setdiff( tab( folder, name )$Channel, c( "AF", drop ) )
p1 <- channels( "Figure_1", "Fig1de_PerCP-Cy5.5_residual_spread" )
p6 <- tab( "Figure_4", "Fig4e_panel_fluorophores" )$Fluorophore
p.bv510 <- setdiff( tab( "Background", "BV510_unmixing_panel" )$Dye, "AF" )
p.cb <- setdiff( rownames( cb$panel ), "AF" )
n <- max( lengths( list( p1, p6, p.bv510, p.cb ) ) )
s7 <- data.frame( `Fig. 1e,f (Aurora)` = p1[ seq_len( n ) ],
                  `Fig. S10 (Aurora; plus autofluorescence)` = p.bv510[ seq_len( n ) ],
                  `Fig. 5a,b (A8; plus autofluorescence)` = p6[ seq_len( n ) ],
                  `Fig. 5f (Aurora, human cells; plus autofluorescence)` = p.cb[ seq_len( n ) ], check.names = FALSE )
save( s7, "Table_S7_panels" )
message( "Panel sizes: ", paste( lengths( list( p1, p.bv510, p6, p.cb ) ), collapse = ", " ) )
