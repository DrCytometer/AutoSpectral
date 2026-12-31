# =============================================================================
# Supplementary_experiments.R
#
# Extra experiments behind the supplementary figures and Figure 5 of the
# bead-vs-cell manuscript:
#   1. Antibody titration, 9-10 July 2025: BD beads and mouse cells stained
#      with five amounts of four conjugates, with or without unlabeled antibody
#      in competition, on four cytometers (Aurora, ID7000, Xenith, Mosaic).
#   2. Monocyte blocking buffer, 12 August 2025: UltraComp and SpectraComp
#      beads stained with or without the buffer, and mouse cells (Aurora).
#   3. Replication with other conjugates, 24-27 November 2025: UltraComp,
#      UltraComp Spectral and BioLegend beads (Aurora), from the results of
#      run.bead.cell.comparison().
#
# Every spectrum of parts 1 and 2 comes from raw FCS files by the same steps
# (figure_functions/single_stain_spectra.R).
#
# OUTPUT  <output.dir>/tables/*.csv and <output.dir>/cache/*.rds, read by
#         Manuscript_figures.R
# =============================================================================

# ---- user settings ----------------------------------------------------------

proj.dir   <- Sys.getenv( "BEAD_CELL_DIR", "/Volumes/T7 Shield/Beads vs Cells" )
output.dir <- file.path( Sys.getenv( "BEAD_CELL_OUT", file.path( proj.dir, "Manuscript" ) ),
                         "Supplementary" )

tit.dir <- file.path( proj.dir, "20250709 Bead Cells with Laura" )
mb.dir  <- file.path( proj.dir, "20250812 beads cells monoblock", "Raw" )
rep.dir <- file.path( proj.dir, "20251124 bead cell variability", "results" )

tit.dyes    <- c( "PerCP", "PerCP-Cy5.5", "BV421", "BV711" )
tit.amounts <- c( "20", "6.7", "2", "0.67", "0.2" )        # ug/ml
# noted as unusable in the experiment record: BUV615 (cells), Alexa Fluor 700
# (cells cross-contaminated), SB436 (cells too infrequent), Spark Violet 538
# (UltraComp background shifted)
mb.exclude  <- c( "BUV615", "AF700", "SB436", "Spark Violet 538" )
rep.exclude <- c( "Alexa Fluor 350", "cFluor BYG750" )
n.boot      <- 10000
seed        <- 42

# ---- packages and functions -------------------------------------------------

library( AutoSpectral )
if ( requireNamespace( "AutoSpectralRcpp", quietly = TRUE ) ) library( AutoSpectralRcpp )
func.dir <- Sys.getenv( "BEAD_CELL_FUNCTIONS",
                        system.file( "scripts", "bead_cell", "figure_functions", package = "AutoSpectral" ) )
invisible( lapply( list.files( func.dir, pattern = "^[^.].*\\.R$", full.names = TRUE ), source ) )
for ( d in file.path( output.dir, c( "tables", "cache" ) ) )
  dir.create( d, recursive = TRUE, showWarnings = FALSE )
write.table.csv <- function( x, name )
  utils::write.csv( x, file.path( output.dir, "tables", paste0( name, ".csv" ) ), row.names = FALSE )
fcs.in <- function( dir ) {
  f <- list.files( dir, pattern = "\\.fcs$", recursive = TRUE, full.names = TRUE )
  f[ !startsWith( basename( f ), "." ) & !grepl( "/Backup/", f ) ]
}
pick <- function( files, pattern ) {
  hit <- files[ grepl( pattern, basename( files ), ignore.case = TRUE ) ]
  if ( length( hit ) < 1 ) NA_character_ else sort( hit )[ 1 ]
}

# =============================================================================
# 1. Titration on four cytometers
# =============================================================================

titration.file.table <- function() {
  grid <- expand.grid( Dye = tit.dyes, Amount = tit.amounts, Particle = c( "Cells", "Beads" ),
                       Unlabeled = c( FALSE, TRUE ), stringsAsFactors = FALSE )
  esc <- function( x ) gsub( ".", "\\.", x, fixed = TRUE )
  aurora.raw <- file.path( tit.dir, "Aurora Beads and cells072025", "Raw" )
  aurora <- fcs.in( aurora.raw )
  xenith <- fcs.in( file.path( tit.dir, "Xenith 9th July 2025", "fcs" ) )
  id7000 <- fcs.in( file.path( tit.dir, "ID7000 9th July 2025" ) )
  id7000 <- id7000[ grepl( "Raw\\.fcs$", id7000 ) ]
  mosaic <- fcs.in( file.path( tit.dir, "Mosaic OB 10th July 2025" ) )

  out <- do.call( rbind, lapply( seq_len( nrow( grid ) ), function( i ) {
    g <- grid[ i, ]
    unl <- if ( g$Unlabeled ) " unlabelled" else ""
    # Aurora: one folder per series, files named by amount
    fo <- basename( dirname( aurora ) )
    want <- tolower( gsub( "[- ]", "", paste0( g$Particle, g$Dye, unl ) ) )
    a <- aurora[ tolower( gsub( "[- ]", "", fo ) ) == want ]
    x.dye <- if ( g$Dye == "BV711" ) "B(V)?711" else esc( g$Dye )
    data.frame( g, row.names = NULL,
      Cytometer = c( "Aurora", "Xenith", "ID7000", "Mosaic" ),
      File = c(
        pick( a, sprintf( "^[A-H][0-9]+ %s_", esc( g$Amount ) ) ),
        pick( xenith, sprintf( "^%s %s %s%s Run", g$Particle, esc( g$Amount ), x.dye, unl ) ),
        pick( id7000, sprintf( "%s %s %s%s Raw", g$Particle, esc( g$Amount ), esc( g$Dye ), unl ) ),
        pick( mosaic, sprintf( "^%s %s %s%s_raw", g$Particle, esc( g$Amount ), esc( g$Dye ), unl ) ) ),
      stringsAsFactors = FALSE )
  } ) )
  # unstained controls: every unstained tube of that particle on that
  # cytometer (both plates were acquired in one session)
  unstained.of <- function( files, particle )
    files[ grepl( sprintf( "(Unstained %s|%s Unstained)", particle, particle ), basename( files ), ignore.case = TRUE ) ]
  all.files <- list( Aurora = aurora, Xenith = xenith, ID7000 = id7000, Mosaic = mosaic )
  list( stained = out, unstained = lapply( all.files, function( f )
    list( Cells = unstained.of( f, "Cells" ), Beads = unstained.of( f, "Beads" ) ) ) )
}

tit.cache <- file.path( output.dir, "cache", "titration.rds" )
if ( file.exists( tit.cache ) ) {
  titration <- readRDS( tit.cache )
} else {
  tf <- titration.file.table()
  ft <- tf$stained
  message( "Titration files not found: ", sum( is.na( ft$File ) ) )
  spectra <- list(); rows <- list()
  for ( cy in unique( ft$Cytometer ) ) {
    asp <- get.autospectral.param( cytometer = tolower( cy ) )
    fc <- ft[ ft$Cytometer == cy & !is.na( ft$File ), ]
    ch <- spectral.channels.of( fc$File[ 1 ], asp )
    message( cy, ": ", length( ch ), " detectors" )
    unstained <- lapply( tf$unstained[[ cy ]], read.events, spectral.channels = ch, asp = asp )
    message( "Unstained events: cells ", nrow( unstained$Cells ), ", beads ", nrow( unstained$Beads ) )
    for ( dye in tit.dyes ) {
      peak <- NULL
      for ( pt in c( "Cells", "Beads" ) ) {
        fd <- fc[ fc$Dye == dye & fc$Particle == pt, ]
        if ( nrow( fd ) == 0 ) next
        un <- unstained[[ pt ]]
        for ( i in seq_len( nrow( fd ) ) ) {
          st <- read.events( fd$File[ i ], ch, asp )
          if ( is.null( peak ) ) peak <- find.peak.channel( st, un, ch )
          r <- tryCatch( single.stain.spectrum( st, un, peak, ch, asp ), error = function( e ) {
            message( basename( fd$File[ i ] ), ": ", conditionMessage( e ) ); NULL } )
          id <- paste( cy, dye, pt, fd$Amount[ i ], fd$Unlabeled[ i ], sep = "|" )
          if ( !is.null( r ) ) spectra[[ id ]] <- r$spectrum
          rows[[ id ]] <- data.frame( fd[ i, c( "Cytometer", "Dye", "Particle", "Amount", "Unlabeled" ) ],
            Peak = peak, N.positive = if ( is.null( r ) ) NA else r$n.pos,
            Signal = if ( is.null( r ) ) NA else r$signal, id = id, row.names = NULL )
        }
      }
    }
  }
  titration <- list( table = do.call( rbind, rows ), spectra = spectra )
  saveRDS( titration, tit.cache )
}
tt <- titration$table
tt$Amount <- as.numeric( tt$Amount )
# reference: cells at the highest amount without unlabeled antibody
tt$Angle.vs.cells <- vapply( seq_len( nrow( tt ) ), function( i ) {
  ref <- tt[ tt$Cytometer == tt$Cytometer[ i ] & tt$Dye == tt$Dye[ i ] & tt$Particle == "Cells" &
               !tt$Unlabeled & is.finite( tt$N.positive ), ]
  s <- titration$spectra[[ tt$id[ i ] ]]
  if ( is.null( s ) || nrow( ref ) == 0 ) return( NA_real_ )
  spectral.angle.deg( titration$spectra[[ ref$id[ which.max( ref$Amount ) ] ]], s )
}, numeric( 1 ) )
# Fraction of a spectrum's maximum found in the peak detector of the reference:
# a low value marks spectra dominated by background or by other bright events.
# Those spectra are kept in the table (Kept = FALSE) and left out of the figure.
tt$Peak.fraction <- vapply( seq_len( nrow( tt ) ), function( i ) {
  s <- titration$spectra[[ tt$id[ i ] ]]
  if ( is.null( s ) || !tt$Peak[ i ] %in% names( s ) ) NA_real_ else unname( s[ tt$Peak[ i ] ] ) / max( s )
}, numeric( 1 ) )
tt$Kept <- is.finite( tt$Peak.fraction ) & tt$Peak.fraction >= 0.9
write.table.csv( tt, "Titration_angles" )

# =============================================================================
# 2. Monocyte blocking buffer
# =============================================================================

mb.cache <- file.path( output.dir, "cache", "monocyte_block.rds" )
if ( file.exists( mb.cache ) ) {
  mb <- readRDS( mb.cache )
} else {
  sets <- c( Cells = "Cells", UltraComp = "UltraComp", `UltraComp block` = "UltraComp MonoBlock",
             SpectraComp = "Slingshot", `SpectraComp block` = "Slingshot MonoBlock" )
  asp <- get.autospectral.param( cytometer = "aurora" )
  mb <- list( spectra = list(), rows = list() )
  peaks <- list(); ch <- NULL
  for ( s in names( sets ) ) {
    f <- fcs.in( file.path( mb.dir, sets[[ s ]] ) )
    dye <- sub( "_[^_]*\\.fcs$", "", sub( "^[A-H][0-9]+ ", "", basename( f ) ) )
    un <- f[ grepl( "Unstained", basename( f ) ) ]
    if ( is.null( ch ) ) ch <- spectral.channels.of( f[ 1 ], asp )
    un.ev <- read.events( un, ch, asp )
    message( s, ": ", length( f ), " files, ", nrow( un.ev ), " unstained events" )
    for ( i in which( !grepl( "Unstained", dye ) & !dye %in% mb.exclude ) ) {
      st <- read.events( f[ i ], ch, asp )
      if ( is.null( peaks[[ dye[ i ] ]] ) ) peaks[[ dye[ i ] ]] <- find.peak.channel( st, un.ev, ch )
      r <- tryCatch( single.stain.spectrum( st, un.ev, peaks[[ dye[ i ] ]], ch, asp ), error = function( e ) {
        message( basename( f[ i ] ), ": ", conditionMessage( e ) ); NULL } )
      if ( is.null( r ) ) next
      id <- paste( s, dye[ i ], sep = "|" )
      mb$spectra[[ id ]] <- r$spectrum
      mb$rows[[ id ]] <- data.frame( Set = s, Dye = dye[ i ], Peak = peaks[[ dye[ i ] ]],
                                     N.positive = r$n.pos, Signal = r$signal )
    }
  }
  saveRDS( mb, mb.cache )
}
mb.t <- do.call( rbind, mb$rows )
mb.t$Angle.vs.cells <- vapply( rownames( mb.t ), function( id ) {
  ref <- mb$spectra[[ paste( "Cells", mb.t[ id, "Dye" ], sep = "|" ) ]]
  if ( is.null( ref ) ) NA_real_ else spectral.angle.deg( ref, mb$spectra[[ id ]] )
}, numeric( 1 ) )
write.table.csv( mb.t, "Monocyte_block_angles" )

# paired comparison: ratio of geometric means (block / no block)
mb.w <- do.call( rbind, lapply( c( "UltraComp", "SpectraComp" ), function( b ) {
  a <- mb.t[ mb.t$Set == b, ]; z <- mb.t[ mb.t$Set == paste( b, "block" ), ]
  m <- merge( a, z, by = "Dye", suffixes = c( ".none", ".block" ) )
  data.frame( Bead = b, m[ , c( "Dye", "Angle.vs.cells.none", "Angle.vs.cells.block",
                                "Signal.none", "Signal.block" ) ] )
} ) )
mb.w <- mb.w[ is.finite( mb.w$Angle.vs.cells.none ) & is.finite( mb.w$Angle.vs.cells.block ), ]
write.table.csv( mb.w, "Monocyte_block_paired" )
mb.test <- do.call( rbind, lapply( split( mb.w, mb.w$Bead ), function( x ) {
  t <- stats::t.test( log2( x$Angle.vs.cells.block ), log2( x$Angle.vs.cells.none ), paired = TRUE )
  data.frame( Bead = x$Bead[ 1 ], N = nrow( x ), Ratio = 2^unname( t$estimate ),
              Lower = 2^t$conf.int[ 1 ], Upper = 2^t$conf.int[ 2 ], P.value = t$p.value,
              Median.none = stats::median( x$Angle.vs.cells.none ),
              Median.block = stats::median( x$Angle.vs.cells.block ),
              N.lower = sum( x$Angle.vs.cells.block < x$Angle.vs.cells.none ) )
} ) )
write.table.csv( mb.test, "Monocyte_block_tests" )
print( mb.test, digits = 3 )

# =============================================================================
# 3. Replication, November 2025
# =============================================================================

rep.beads <- c( "UltraComp", "UltraCompSpectral", "BioLegend" )
# this results file stores cosine similarities; the angle is their arc cosine
rp.res <- readRDS( file.path( rep.dir, "bead_cell_comparison", "bead_cell_comparison_results.rds" ) )$Comparison
rp <- do.call( rbind, lapply( rep.beads, function( b ) {
  cs <- rp.res[[ b ]]$Cosine[ , 1 ]
  data.frame( Cytometer = "Aurora", Bead = b, Fluorophore = names( cs ), Cosine = unname( cs ),
              Angle = unname( acos( pmin( cs, 1 ) ) ) * 180 / pi )
} ) )
# these results were saved when the control files still gave the 30S version of
# the dye; the conjugate used (M001T02B06) is the 70S version
rp$Fluorophore[ rp$Fluorophore == "NovaFluor Blue 610-30S" ] <- "NovaFluor Blue 610-70S"
rp <- rp[ !rp$Fluorophore %in% rep.exclude & is.finite( rp$Angle ) & rp$Angle > 0, ]
write.table.csv( rp, "Replication_angles" )
rp$log2A <- log2( rp$Angle )
rp.sum <- do.call( rbind, lapply( rep.beads, function( b ) {
  x <- rp$log2A[ rp$Bead == b ]
  ci <- stats::t.test( x )$conf.int
  data.frame( Bead = b, N = length( x ), Geometric.mean = 2^mean( x ), Lower = 2^ci[ 1 ], Upper = 2^ci[ 2 ],
              Median = 2^stats::median( x ), Max = 2^max( x ) )
} ) )
write.table.csv( rp.sum, "Replication_summary" )
rp.w <- stats::reshape( rp[ , c( "Fluorophore", "Bead", "log2A" ) ], idvar = "Fluorophore",
                        timevar = "Bead", direction = "wide" )
rp.test <- do.call( rbind, lapply( rep.beads[ -1 ], function( b ) {
  t <- stats::t.test( rp.w[[ paste0( "log2A.", b ) ]], rp.w$log2A.UltraComp, paired = TRUE )
  data.frame( Comparison = paste( b, "vs UltraComp" ), N = t$parameter + 1, Ratio = 2^unname( t$estimate ),
              Lower = 2^t$conf.int[ 1 ], Upper = 2^t$conf.int[ 2 ], P.value = t$p.value )
} ) )
rp.test$P.holm <- stats::p.adjust( rp.test$P.value, "holm" )
write.table.csv( rp.test, "Replication_tests" )
print( rp.sum, digits = 3 ); print( rp.test, digits = 3 )
