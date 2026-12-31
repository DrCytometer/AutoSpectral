# =============================================================================
# CaptureBody.R  --  cells coated with a CaptureBody as single-stained controls
# =============================================================================
#
# DATA  4 August 2026, Aurora; human PBMC, 21 conjugates (18 fluorochromes),
#       one tube each:
#         direct       PBMC stained directly (the reference)
#         CaptureBody  PBMC coated with CaptureBody-3 (anti-CD45 x anti-mouse
#                      IgG kappa) before staining, so that every leukocyte binds
#                      the conjugate
#         BD, BioLegend   antibody-capture beads
#       Every set has its own unstained tubes. The detector gains of the four
#       sets are the same (checked below); only the scatter gains differ. The
#       limiting-dilution tubes, some acquired at six times higher gains, are
#       not used.
#
# METHODS
#   Spectra: single.stain.spectrum(). Cells: density-based lymphocyte gate
#     (define.lymphocyte.gate()), drawn on the unstained tubes of the set.
#     Beads: landmark gate around the brightest events.
#   Statistics: log2 angle, linear mixed model with the control as fixed effect
#     and random intercepts for the fluorochrome and the conjugate; Holm.
#   Unmixing: directly stained lymphocytes unmixed with the spectrum of the
#     stained fluorochrome from each control in turn; SSI with calculate.ssi().
#     Some of the 18 fluorochromes are nearly collinear (Pacific Orange and
#     Spark Violet 538, for example) and inflate each other's variance, so the
#     panel is thinned first: the fluorochrome with the largest diagonal value
#     of calculate.hotspot.matrix() is removed until none is above max.hotspot.
#     Fluorochromes in extra.dyes, not stained here, are added from the
#     package's Aurora reference library to fill empty parts of the spectrum.
#     Only fluorochromes that stay in the panel get SSI values.
#
# OUTPUT  <BEAD_CELL_OUT>/CaptureBody/tables/*.csv, cache/CaptureBody_objects.rds
# =============================================================================

proj.dir   <- Sys.getenv( "BEAD_CELL_DIR", "/Volumes/T7 Shield/Beads vs Cells" )
output.dir <- file.path( Sys.getenv( "BEAD_CELL_OUT", file.path( proj.dir, "Manuscript" ) ), "CaptureBody" )
raw.dir <- file.path( proj.dir, "20260803 bead cell capturebody", "20260804 beads cells and capturebody", "Raw" )
folders <- c( Direct = "Cells/PBMC direct stain", CaptureBody = "Cells/PBMC CaptureBody3",
              BD = "Beads/BD beads", BioLegend = "Beads/BioLegend beads" )
cell.sets <- c( "Direct", "CaptureBody" )
seed <- 42
max.hotspot <- 2         # largest diagonal of the hotspot matrix kept in the panel
extra.dyes  <- "BV570"   # from the Aurora reference library

library( AutoSpectral ); library( lme4 ); library( lmerTest ); library( emmeans )
if ( requireNamespace( "AutoSpectralRcpp", quietly = TRUE ) ) library( AutoSpectralRcpp )
func.dir <- Sys.getenv( "BEAD_CELL_FUNCTIONS",
                        system.file( "scripts", "bead_cell", "figure_functions", package = "AutoSpectral" ) )
invisible( lapply( list.files( func.dir, pattern = "^[^.].*\\.R$", full.names = TRUE ), source ) )
for ( d in c( "tables", "cache" ) ) dir.create( file.path( output.dir, d ), recursive = TRUE, showWarnings = FALSE )
write.table.csv <- function( x, name ) utils::write.csv( x, file.path( output.dir, "tables", name ), row.names = FALSE )

# ---- files ------------------------------------------------------------------

files <- do.call( rbind, lapply( names( folders ), function( s ) {
  f <- list.files( file.path( raw.dir, folders[[ s ]] ), pattern = "^[^.].*\\.fcs$", full.names = TRUE )
  id <- sub( "_(Cells|Beads)(_1)?\\.fcs$", "", sub( "^[A-Z][0-9]+ ", "", basename( f ) ) )
  uns <- grepl( "^unstained", id )
  data.frame( Set = s, File = f, Marker = ifelse( uns, "", sub( " .*", "", id ) ),
              Fluorophore = ifelse( uns, "Unstained", sub( "^[^ ]+ ", "", id ) ) )
} ) )
files$Conjugate <- paste( files$Marker, files$Fluorophore )
asp <- get.autospectral.param( cytometer = "aurora" )
ch  <- spectral.channels.of( files$File[ 1 ], asp )

# detector voltages ($PnV) must agree across the four sets
gains <- vapply( files$File, function( f ) {
  con <- file( f, "rb" ); on.exit( close( con ) )
  b <- readBin( con, "raw", 2e5 )
  pos <- as.integer( trimws( rawToChar( b[ 11:26 ], multiple = FALSE ) |> substring( c( 1, 9 ), c( 8, 16 ) ) ) )
  txt <- iconv( rawToChar( b[ ( pos[ 1 ] + 1 ):min( pos[ 2 ] + 1, length( b ) ) ] ), "latin1", "UTF-8" )
  k <- strsplit( substring( txt, 2 ), substring( txt, 1, 1 ), fixed = TRUE )[[ 1 ]]
  key <- stats::setNames( k[ c( FALSE, TRUE ) ], toupper( k[ c( TRUE, FALSE ) ] )[ seq_along( k[ c( FALSE, TRUE ) ] ) ] )
  n <- seq_len( as.integer( key[[ "$PAR" ]] ) ); nm <- key[ paste0( "$P", n, "N" ) ]
  paste( key[ paste0( "$P", n, "V" ) ][ match( ch, nm ) ], collapse = " " )
}, character( 1 ) )
if ( length( unique( gains ) ) != 1 ) stop( "The detector gains differ between files" )

# ---- spectra ----------------------------------------------------------------

set.seed( seed )
events <- function( f ) read.events( f, ch, asp )
unstained <- lapply( stats::setNames( names( folders ), names( folders ) ), function( s )
  events( files$File[ files$Set == s & files$Fluorophore == "Unstained" ] ) )
# position of the lymphocytes on scatter: the brightest CD4 cells of the APC tube
scatter <- asp$default.scatter.parameter[ 1:2 ]
cd4 <- events( files$File[ files$Set == "Direct" & files$Conjugate == "CD4 APC" ] )
cd4 <- cd4[ order( -cd4[ , find.peak.channel( cd4, unstained$Direct, ch ) ] )[ 1:500 ], scatter ]
gates <- lapply( unstained[ cell.sets ], define.lymphocyte.gate, scatter = scatter, landmark = apply( cd4, 2, stats::median ) )
conj <- unique( files$Conjugate[ files$Fluorophore != "Unstained" ] )

spec <- lapply( folders, function( x ) list() )
rows <- list()
for ( cj in conj ) {
  st <- lapply( stats::setNames( names( folders ), names( folders ) ), function( s )
    events( files$File[ files$Set == s & files$Conjugate == cj ] ) )
  # peak detector: from the coated cells, which are all stained
  peak <- find.peak.channel( st$CaptureBody, unstained$CaptureBody, ch )
  for ( s in names( folders ) ) {
    r <- tryCatch( single.stain.spectrum( st[[ s ]], unstained[[ s ]], peak, ch, asp, gate = gates[[ s ]] ),
                   error = function( e ) { message( s, " ", cj, ": ", conditionMessage( e ) ); NULL } )
    if ( is.null( r ) ) next
    spec[[ s ]][[ cj ]] <- r$spectrum
    rows[[ length( rows ) + 1 ]] <- data.frame(
      Set = s, Conjugate = cj, Marker = sub( " .*", "", cj ), Fluorophore = sub( "^[^ ]+ ", "", cj ), Peak = peak,
      N.events = nrow( st[[ s ]] ), N.positive = r$n.pos, Signal = r$signal,
      Angle = if ( s == "Direct" || is.null( spec$Direct[[ cj ]] ) ) NA else spectral.angle.deg( spec$Direct[[ cj ]], r$spectrum ) )
  }
}
angles <- do.call( rbind, rows )
write.table.csv( angles, "CaptureBody_angles.csv" )
print( stats::reshape( angles[ angles$Set != "Direct", c( "Set", "Conjugate", "Angle" ) ], idvar = "Conjugate", timevar = "Set", direction = "wide" ), digits = 3, row.names = FALSE )
print( stats::reshape( angles[ , c( "Set", "Conjugate", "Signal" ) ], idvar = "Conjugate", timevar = "Set", direction = "wide" ), digits = 3, row.names = FALSE )

# ---- statistics -------------------------------------------------------------

d <- angles[ is.finite( angles$Angle ), ]
d$Set <- factor( d$Set, levels = c( "BD", "BioLegend", "CaptureBody" ) )
fit <- lmer( log2( Angle ) ~ Set + ( 1 | Fluorophore ) + ( 1 | Conjugate ), data = d,
             control = lmerControl( check.conv.singular = "ignore" ) )
em <- emmeans( fit, "Set" )
est <- as.data.frame( summary( em, infer = TRUE ) )
means <- data.frame( Set = est$Set, Geometric.mean = 2^est$emmean, Lower = 2^est$lower.CL, Upper = 2^est$upper.CL )
con <- as.data.frame( summary( pairs( em, reverse = TRUE, adjust = "none" ), infer = TRUE ) )
contrasts <- data.frame( Contrast = con$contrast, Ratio = 2^con$estimate, Lower = 2^con$lower.CL, Upper = 2^con$upper.CL,
                         P = con$p.value, P.holm = stats::p.adjust( con$p.value, "holm" ) )
write.table.csv( means, "CaptureBody_means.csv" ); write.table.csv( contrasts, "CaptureBody_contrasts.csv" )
print( means, digits = 3 ); print( contrasts, digits = 3 )

# ---- unmixing ---------------------------------------------------------------

# one conjugate per fluorochrome: the one against CD2, CD3, CD4 or CD8, not
# the second conjugate against CD16, CD127 or Vd2
first <- conj[ sub( " .*", "", conj ) %in% c( "CD2", "CD3", "CD4", "CD8" ) ]
stopifnot( !anyDuplicated( sub( "^[^ ]+ ", "", first ) ) )
first <- first[ vapply( first, function( cj ) all( vapply( spec, function( s ) !is.null( s[[ cj ]] ), logical( 1 ) ) ), logical( 1 ) ) ]
panel <- do.call( rbind, spec$Direct[ first ] ); rownames( panel ) <- sub( "^[^ ]+ ", "", first )
af <- apply( unstained$Direct[ in.gate( unstained$Direct, gates$Direct, asp ), ch ], 2, stats::median )
af <- af / max( af )
hotspot <- function( p ) { h <- diag( calculate.hotspot.matrix( rbind( p, AF = af ) ) ); h[ names( h ) != "AF" ] }
hotspot.all <- hotspot( panel ); removed <- character( 0 )
while ( max( h <- hotspot( panel ) ) > max.hotspot ) {
  removed <- c( removed, names( which.max( h ) ) )
  panel <- panel[ rownames( panel ) != names( which.max( h ) ), ]
}
lib <- as.matrix( utils::read.csv( system.file( "extdata", "Aurora_spectral_reference_library.csv", package = "AutoSpectral" ),
                                   row.names = 1, check.names = FALSE ) )
panel <- rbind( panel, lib[ extra.dyes, ch, drop = FALSE ] )   # both scaled to a peak of 1
if ( max( hotspot( panel ) ) > max.hotspot ) stop( "extra.dyes create a hotspot" )
first <- first[ sub( "^[^ ]+ ", "", first ) %in% rownames( panel ) ]
hot <- data.frame( Fluorophore = names( hotspot.all ), Hotspot.all = hotspot.all, Hotspot.panel = hotspot( panel )[ names( hotspot.all ) ] )
write.table.csv( hot, "CaptureBody_hotspots.csv" ); print( hot, digits = 3, row.names = FALSE )
message( "Removed: ", paste( removed, collapse = ", " ), "; panel of ", nrow( panel ), " dyes, condition number ",
         signif( calculate.condition.number( panel ), 3 ) )
un.file <- files$File[ files$Set == "Direct" & files$Fluorophore == "Unstained" ]
unmixed <- lapply( stats::setNames( first, sub( "^[^ ]+ ", "", first ) ), function( cj ) {
  fl <- sub( "^[^ ]+ ", "", cj )
  u <- unmix.particle.spectra( stained.file = files$File[ files$Set == "Direct" & files$Conjugate == cj ], unstained.file = un.file,
                               panel = panel, particle.spectra = lapply( spec, `[[`, cj ), fluorophore = fl, asp = asp,
                               gate = gates$Direct, reference = "Direct" )
  list( ssi = data.frame( Fluorophore = fl, Channel = rownames( u$ssi.all ), u$ssi.all, row.names = NULL ), y = u$y.channel,
        table = u$ssi, condition = u$condition.number, u = u )
} )
ssi <- do.call( rbind, lapply( unmixed, `[[`, "ssi" ) )
write.table.csv( ssi, "CaptureBody_SSI.csv" )
worst <- do.call( rbind, lapply( split( ssi, ssi$Fluorophore ), function( x ) data.frame(
  Fluorophore = x$Fluorophore[ 1 ], t( apply( abs( x[ , c( "CaptureBody", "BD", "BioLegend" ) ] ), 2, max, na.rm = TRUE ) ) ) ) )
print( worst, digits = 3, row.names = FALSE )
write.table.csv( do.call( rbind, lapply( unmixed, `[[`, "table" ) ), "CaptureBody_SSI_worst_channel.csv" )

# events for the biplots
biplots <- lapply( unmixed, function( m ) {
  u <- m$u; fl <- m$table$Fluorophore[ 1 ]; y <- m$y; neg <- u$unmixed$Direct$unstained
  sp <- calculate.residual.spread( stained.data = u$raw$stained, unstained.data = u$raw$unstained, spectra = u$spectra.list$Direct,
                                   fluorophore = fl, peak.channel = ch[ which.max( panel[ fl, ] ) ], asp = asp )
  list( fluorophore = fl, y = y, table = m$table, unstained = neg[ , c( fl, y ) ], n = length( u$keep ),
        stained = lapply( u$unmixed, function( x ) x$stained[ u$keep, c( fl, y ) ] ),
        spread = list( ss = sp$spread[[ y ]], flat.pos = unname( stats::quantile( neg[ , y ], 0.995 ) ),
                       flat.neg = unname( stats::quantile( neg[ , y ], 0.005 ) ) ) )
} )
saveRDS( list( asp = asp, channels = ch, angles = angles, means = means, contrasts = contrasts, spectra = spec, panel = panel, removed = removed, extra = extra.dyes, hotspots = hot, gates = gates,
               scatter = lapply( unstained[ cell.sets ], function( x ) x[ seq_len( min( 40000, nrow( x ) ) ), asp$default.scatter.parameter[ 1:2 ] ] ),
               ssi = ssi, biplots = biplots, condition = unmixed[[ 1 ]]$condition ),
         file.path( output.dir, "cache", "CaptureBody_objects.rds" ) )
