# instrument_comparison_data.R
#
# Data for the instrument comparison (EXP 2: PBMC and four bead types on the
# Aurora, S8, A5 SE and ID7000; ten CD4 conjugates): file lookup, gating,
# spectra, unmixing and secondary stain index. Files are read with readFCS(),
# unmixed with unmix.ols() and the SSI is calculate.ssi(), all from AutoSpectral.
#
# Background subtracted from the positive events:
#   cells  the negative events of the same tube
#   beads  the separate unstained bead tube
# With these choices the spectral angles match those of the original analysis.

instrument.dyes <- c( "BUV395", "BUV496", "BUV661", "BV510", "BV605", "BV650",
                      "BV711", "PE", "PE-Cy7", "PerCP-Cy5.5" )

# One entry per cytometer: AutoSpectral name, scatter columns, detector name
# pattern, peak detector of each dye (order of instrument.dyes) and cofactor of
# the asinh scale used only to place the positive/negative threshold.
instrument.settings <- list(
  Aurora = list(
    asp.name = "aurora", scatter = c( "FSC-A", "FSC-H", "SSC-A" ),
    detectors = "^(UV|V|B|YG|R)[0-9]+-A$", cofactor = 1000,
    peak = c( "UV2-A", "UV7-A", "UV11-A", "V7-A", "V10-A", "V11-A", "V13-A", "YG1-A", "YG9-A", "B9-A" ) ),
  S8 = list(
    asp.name = "s8", scatter = c( "FSC-A", "FSC-H", "SSC (Violet)-A" ),
    detectors = "^(UV|V|B|YG|R)[0-9]+ \\([0-9]+\\)-A$", cofactor = 1000,
    peak = c( "UV3 (420)-A", "UV7 (500)-A", "R1 (655)-A", "V6 (515)-A", "V11 (605)-A", "V13 (655)-A",
              "V15 (700)-A", "YG1 (575)-A", "YG10 (780)-A", "B11 (700)-A" ) ),
  ID7000 = list(
    asp.name = "id7000", scatter = c( "FSC-A", "FSC-H", "SSC-A" ),
    detectors = "^[0-9]+CH[0-9]+-A$", cofactor = 300,
    peak = c( "355CH1-A", "320CH5-A", "637CH18-A", "405CH6-A", "405CH13-A", "405CH18-A", "405CH23-A",
              "561CH11-A", "561CH29-A", "405CH21-A" ) ),
  A5SE = list(
    asp.name = "a5se", scatter = c( "FSC-A", "FSC-H", "SSC-A" ),
    detectors = "^(UV|V|B|YG|R)[0-9]+-A$", cofactor = 100,
    peak = c( "UV379-A", "UV515-A", "UV660-A", "V510-A", "V595-A", "V660-A", "V710-A", "YG585-A",
              "YG780-A", "B710-A" ) )
)
for ( cy in names( instrument.settings ) )
  names( instrument.settings[[ cy ]]$peak ) <- instrument.dyes
rm( cy )

# Folder pattern (Sys.glob) of each control set, relative to the EXP 2 folder.
instrument.folders <- list(
  Aurora = c(
    Cells             = "Aurora/Aurora/Aurora/Exp1*/Raw/Reference Group/*.fcs",
    SpectraCompDim    = "Aurora/Aurora/Aurora/Exp2*/Raw/Reference Group/*.fcs",
    SpectraCompBright = "Aurora/Aurora/Aurora/Exp3*/Raw/SS Bright/*.fcs",
    BD                = "Aurora/Aurora/Aurora/Exp3*/Raw/BD CB/*.fcs" ),
  S8 = c(
    Cells             = "S8/Exp1*/*/*.fcs",
    SpectraCompDim    = "S8/Exp2*/*/*.fcs",
    SpectraCompBright = "S8/Exp3*/*SS_Bright*/*.fcs",
    BD                = "S8/Exp3*/*_CB_S8/*.fcs" ),
  ID7000 = local( {
    f <- function( x ) paste0( "ID7000_Michele Black_Feb24/021424 ", x,
                               "/24 Tube Rack (5mL) - 1/Single Positive Controls/*.fcs" )
    c( Cells             = f( "PBMCs SS controls" ),
       SpectraCompDim    = f( "BD Next Generation Dim Beads Cells AF" ),
       SpectraCompBright = f( "BD Next Generation Bright Beads Cells AF SS" ),
       BD                = f( "BD Comp Beads Cells AF SS" ),
       BDPlus            = f( "BD Comp Beads Plus Cells AF SS" ) )
  } ),
  A5SE = c(
    Cells             = "A5SE_exp/Exp1*/*.fcs",
    SpectraCompDim    = "A5SE_exp/Exp2*/*.fcs",
    SpectraCompBright = "A5SE_exp/Exp3*/*_SSB_*.fcs",
    BD                = "A5SE_exp/Exp3*/*_CB_*.fcs" )
)

# PBMC pool of all single stains ("fully stained" file)
instrument.pool.files <- c(
  Aurora = "Aurora/Aurora/Aurora/Exp1*/Raw/FP/*.fcs",
  S8     = "S8/Exp1*/FP PBMC/*.fcs",
  ID7000 = paste0( "ID7000_Michele Black_Feb24/021424 PBMCs SS controls/",
                   "24 Tube Rack (5mL) - 1/Sample Group - 1/*.fcs" )
)

# Dye of a control file, "Unstained", or NA
instrument.dye.from.name <- function( path ) {
  b <- basename( path )
  if ( grepl( "unstain", b, ignore.case = TRUE ) ) return( "Unstained" )
  if ( grepl( "autof", b, ignore.case = TRUE ) ) return( NA_character_ )
  s <- gsub( "[^A-Z0-9]", "", toupper( b ) )
  key <- c( PERCPCY55 = "PerCP-Cy5.5", PECY7 = "PE-Cy7", BUV395 = "BUV395", BUV496 = "BUV496",
            BUV661 = "BUV661", BV510 = "BV510", BV605 = "BV605", BV650 = "BV650", BV711 = "BV711" )
  hit <- which( vapply( names( key ), grepl, logical( 1 ), x = s, fixed = TRUE ) )
  if ( length( hit ) > 0 ) return( key[[ hit[ 1 ] ]] )
  if ( grepl( "(^|[ _])PE([ _.]|$)", b ) ) "PE" else NA_character_
}

.instrument.glob <- function( exp.dir, pattern ) {
  f <- Sys.glob( file.path( exp.dir, pattern ) )
  f[ !startsWith( basename( f ), "._" ) ]
}

.instrument.read <- function( path, settings ) {
  x <- readFCS( path )
  det <- grep( settings$detectors, colnames( x ), value = TRUE )
  x[ , c( settings$scatter, det ), drop = FALSE ]
}

# --- thresholds and gates ---------------------------------------------------

.hist.counts <- function( z, edges )
  tabulate( findInterval( z, edges, rightmost.closed = TRUE ), length( edges ) )[ seq_len( length( edges ) - 1 ) ]

# Smoothing matrix (Gaussian, zero padded)
.gauss.matrix <- function( n, sd, half.width, normalise = TRUE ) {
  d <- outer( seq_len( n ), seq_len( n ), "-" )
  k <- exp( -d^2 / ( 2 * sd^2 ) ) * ( abs( d ) <= half.width )
  if ( normalise ) k / sum( exp( -( -half.width:half.width )^2 / ( 2 * sd^2 ) ) ) else k
}

#' Threshold between negative and positive events: the density minimum between
#' the two populations split by Otsu's method, on an asinh scale.
positive.threshold <- function( v, cofactor ) {
  z <- asinh( v / cofactor )
  q <- stats::quantile( z, c( 0.002, 0.998 ), names = FALSE )
  e <- seq( q[ 1 ], q[ 2 ], length.out = 201 )
  h <- .hist.counts( z, e )
  mid <- ( e[ -1 ] + e[ -201 ] ) / 2
  w <- cumsum( h ); m <- cumsum( h * mid ); W <- w[ 200 ]
  crit <- ( m[ 200 ] * w / W - m )^2 / ( w * ( W - w ) + 1e-9 )
  t <- mid[ which.max( crit[ -200 ] ) ]
  a <- stats::median( z[ z < t ] ); b <- stats::median( z[ z >= t ] )
  hs <- as.vector( .gauss.matrix( 200, 3, 8 ) %*% h )
  ok <- which( mid > a + 0.2 * ( b - a ) & mid < b - 0.1 * ( b - a ) )
  sinh( mid[ ok[ which.min( hs[ ok ] ) ] ] ) * cofactor
}

# Region of highest scatter density holding `fraction` of the events; returns
# a function( x, y ) giving TRUE inside the region.
density.gate <- function( x, y, fraction ) {
  n <- 100
  grid <- function( v ) {
    q <- stats::quantile( v, c( 0.01, 0.99 ), names = FALSE ); pad <- 0.3 * diff( q )
    seq( q[ 1 ] - pad, q[ 2 ] + pad, length.out = n + 1 )
  }
  ex <- grid( x ); ey <- grid( y )
  bin <- function( v, e ) { b <- findInterval( v, e, rightmost.closed = TRUE ); b[ b < 1 | b > n ] <- NA; b }
  i <- bin( x, ex ); j <- bin( y, ey ); ok <- !is.na( i ) & !is.na( j )
  h <- matrix( tabulate( i[ ok ] + ( j[ ok ] - 1 ) * n, n * n ), n, n )
  k <- .gauss.matrix( n, 2, 6 ); h <- k %*% h %*% t( k )
  o <- sort( h, decreasing = TRUE )
  level <- o[ which( cumsum( o ) / sum( o ) >= fraction )[ 1 ] ]
  function( x, y ) {
    i <- bin( x, ex ); j <- bin( y, ey )
    ok <- !is.na( i ) & !is.na( j )
    ok[ ok ] <- h[ cbind( i[ ok ], j[ ok ] ) ] >= level
    ok
  }
}

# Singlets: FSC-A/FSC-H within 12% of the median ratio of the file
.singlets <- function( x, sc ) {
  r <- x[ , sc[ 1 ] ] / x[ , sc[ 2 ] ]; r[ !is.finite( r ) ] <- NA
  m <- stats::median( r, na.rm = TRUE )
  !is.na( r ) & abs( r - m ) < 0.12 * m
}

# Lymphocyte gate, placed on the CD4+ events of four bright dyes
.cell.gate <- function( files, cytometer, settings ) {
  sc <- settings$scatter; dyes <- c( "PE", "PE-Cy7", "BV605", "BV711" )
  pos <- do.call( rbind, lapply( dyes, function( d ) {
    x <- files[[ d ]]; pk <- settings$peak[[ d ]]
    if ( cytometer == "ID7000" ) {
      # many debris events in these files: coarse lymphocyte box first
      x <- x[ x[ , sc[ 1 ] ] > 1.3e5 & x[ , sc[ 1 ] ] < 4.2e5 & x[ , sc[ 3 ] ] < 1.6e5, , drop = FALSE ]
      return( x[ x[ , pk ] > positive.threshold( x[ , pk ], settings$cofactor ), , drop = FALSE ] )
    }
    x <- x[ .singlets( x, sc ), , drop = FALSE ]
    n.top <- floor( 0.12 * nrow( x ) )
    x <- x[ x[ , pk ] > positive.threshold( x[ , pk ], settings$cofactor ), , drop = FALSE ]
    x[ utils::head( order( x[ , pk ], decreasing = TRUE ), n.top ), , drop = FALSE ]
  } ) )
  region <- density.gate( pos[ , sc[ 1 ] ], pos[ , sc[ 3 ] ], 0.85 )
  if ( cytometer != "ID7000" )
    return( function( x ) .singlets( x, sc ) & region( x[ , sc[ 1 ] ], x[ , sc[ 3 ] ] ) )
  r <- pos[ , sc[ 1 ] ] / pos[ , sc[ 2 ] ]; r0 <- stats::median( r )
  tol <- 4 * stats::mad( r, constant = 1 )
  function( x ) {
    ratio <- x[ , sc[ 1 ] ] / x[ , sc[ 2 ] ]
    is.finite( ratio ) & abs( ratio - r0 ) < tol & region( x[ , sc[ 1 ] ], x[ , sc[ 3 ] ] )
  }
}

# Single-bead gate, placed on all stained tubes of one bead type
.bead.gate <- function( files, cytometer, settings ) {
  sc <- settings$scatter
  p <- do.call( rbind, lapply( instrument.dyes, function( d ) {
    x <- files[[ d ]]; x[ .singlets( x, sc ), sc, drop = FALSE ] } ) )
  floor.fsc <- ( if ( cytometer == "S8" ) 0.02 else 0.12 ) * stats::quantile( p[ , sc[ 1 ] ], 0.9, names = FALSE )
  p <- p[ p[ , sc[ 1 ] ] > floor.fsc, , drop = FALSE ]
  region <- density.gate( p[ , sc[ 1 ] ], p[ , sc[ 3 ] ], 0.88 )
  function( x ) .singlets( x, sc ) & region( x[ , sc[ 1 ] ], x[ , sc[ 3 ] ] )
}

#' Read and gate every control of one cytometer
#'
#' @param exp.dir EXP 2 folder.
#' @param cytometer Name in instrument.settings.
#' @return list( settings, detectors, gated = [[ control ]][[ dye ]] detector
#'   matrices, threshold = [[ control ]][ dye ], pool = gated detector matrix
#'   of the pooled PBMC file or NULL ).
load.instrument.controls <- function( exp.dir, cytometer ) {
  settings <- instrument.settings[[ cytometer ]]
  controls <- names( instrument.folders[[ cytometer ]] )
  gated <- threshold <- list(); cell.gate <- detectors <- NULL

  for ( ct in controls ) {
    f <- .instrument.glob( exp.dir, instrument.folders[[ cytometer ]][[ ct ]] )
    dye <- vapply( f, instrument.dye.from.name, character( 1 ), USE.NAMES = FALSE )
    need <- c( instrument.dyes, "Unstained" )
    if ( !all( need %in% dye ) )
      stop( cytometer, " / ", ct, ": no file for ", paste( setdiff( need, dye ), collapse = ", " ), call. = FALSE )
    # last file wins if a dye was recorded twice
    files <- lapply( stats::setNames( need, need ), function( d )
      .instrument.read( utils::tail( f[ which( dye == d ) ], 1 ), settings ) )
    detectors <- setdiff( colnames( files[[ 1 ]] ), settings$scatter )
    gate <- if ( ct == "Cells" ) .cell.gate( files, cytometer, settings ) else .bead.gate( files, cytometer, settings )
    if ( ct == "Cells" ) cell.gate <- gate
    gated[[ ct ]] <- lapply( files, function( x ) x[ gate( x ), detectors, drop = FALSE ] )
    threshold[[ ct ]] <- vapply( instrument.dyes, function( d )
      positive.threshold( gated[[ ct ]][[ d ]][ , settings$peak[[ d ]] ], settings$cofactor ), numeric( 1 ) )
    message( cytometer, " / ", ct, ": ", sum( vapply( gated[[ ct ]], nrow, integer( 1 ) ) ), " gated events" )
  }

  pool <- NULL
  if ( cytometer %in% names( instrument.pool.files ) ) {
    x <- .instrument.read( .instrument.glob( exp.dir, instrument.pool.files[[ cytometer ]] )[ 1 ], settings )
    pool <- x[ cell.gate( x ), detectors, drop = FALSE ]
  }
  list( cytometer = cytometer, settings = settings, detectors = detectors,
        gated = gated, threshold = threshold, pool = pool )
}

# --- spectra, unmixing, SSI -------------------------------------------------

#' Background-subtracted median spectrum of one control
#' @param quantiles Part of the positive events used, by peak-detector signal
#'   (c( 0, 1 ) = all; c( 0, 0.25 ) = the dimmest quarter).
instrument.spectrum <- function( d, control, dye, quantiles = c( 0, 1 ) ) {
  x <- d$gated[[ control ]][[ dye ]]; pk <- x[ , d$settings$peak[[ dye ]] ]
  pos <- pk > d$threshold[[ control ]][[ dye ]]
  negative <- if ( control == "Cells" ) x[ !pos, , drop = FALSE ] else d$gated[[ control ]]$Unstained
  lim <- stats::quantile( pk[ pos ], quantiles, names = FALSE )
  keep <- pos & pk >= lim[ 1 ] & pk <= lim[ 2 ]
  apply( x[ keep, , drop = FALSE ], 2, stats::median ) - apply( negative, 2, stats::median )
}

#' Mixing matrix (dyes + one PBMC autofluorescence spectrum), peak = 1
instrument.matrix <- function( d, control, quantiles = c( 0, 1 ) ) {
  m <- t( vapply( instrument.dyes, function( f )
    instrument.spectrum( d, control, f, quantiles ), numeric( length( d$detectors ) ) ) )
  m <- rbind( m, AF = apply( d$gated$Cells$Unstained, 2, stats::median ) )
  colnames( m ) <- d$detectors
  m / apply( m, 1, max )
}

#' Spectral angle (degrees) between two spectra
instrument.angle <- function( a, b )
  acos( max( -1, min( 1, sum( a * b ) / sqrt( sum( a^2 ) * sum( b^2 ) ) ) ) ) * 180 / pi

#' SSI of every single-stained PBMC control in every channel, for one matrix
#' @return Matrix, stained dye (rows) x unmixed dye (columns), NA diagonal.
instrument.ssi <- function( d, spectra ) {
  unstained <- unmix.ols( d$gated$Cells$Unstained, spectra )
  out <- t( vapply( instrument.dyes, function( f ) {
    s <- calculate.ssi( unstained, unmix.ols( d$gated$Cells[[ f ]], spectra ), f )
    s[ instrument.dyes, "SSI" ]
  }, numeric( length( instrument.dyes ) ) ) )
  dimnames( out ) <- list( instrument.dyes, instrument.dyes )
  diag( out ) <- NA
  out
}

#' Angles and SSI of every control set of one cytometer
#' @return list( matrices, ssi, table )
analyse.instrument <- function( d ) {
  controls <- names( d$gated )
  matrices <- lapply( stats::setNames( controls, controls ), function( ct ) instrument.matrix( d, ct ) )
  ssi <- lapply( matrices, function( m ) instrument.ssi( d, m ) )
  table <- do.call( rbind, lapply( controls, function( ct ) do.call( rbind, lapply( instrument.dyes, function( f ) {
    pk <- d$gated[[ ct ]][[ f ]][ , d$settings$peak[[ f ]] ]
    a <- matrices$Cells[ f, ]; b <- matrices[[ ct ]][ f, ]
    keep <- !startsWith( d$detectors, "320CH" )
    data.frame(
      Cytometer = d$cytometer, Bead = ct, Fluorophore = f,
      N.positive = sum( pk > d$threshold[[ ct ]][[ f ]] ),
      Median.positive = stats::median( pk[ pk > d$threshold[[ ct ]][[ f ]] ] ),
      Angle = if ( ct == "Cells" ) NA else instrument.angle( a, b ),
      Angle.no.320nm = if ( ct == "Cells" || all( keep ) ) NA else instrument.angle( a[ keep ], b[ keep ] ),
      Mean.abs.SSI = mean( abs( ssi[[ ct ]][ f, ] ), na.rm = TRUE ),
      stringsAsFactors = FALSE )
  } ) ) ) )
  list( matrices = matrices, ssi = ssi, table = table )
}

#' Spectra from the dimmest 25%, middle 50% and brightest 25% of the positive
#' SpectraComp beads.
#' @return list( matrices = [[ control ]][[ gate ]], table )
analyse.gate.placement <- function( d, controls = c( "SpectraCompDim", "SpectraCompBright" ),
                                    gates = list( Low = c( 0, 0.25 ), Middle = c( 0.25, 0.75 ), High = c( 0.75, 1 ) ) ) {
  matrices <- lapply( stats::setNames( controls, controls ), function( ct )
    lapply( gates, function( q ) instrument.matrix( d, ct, q ) ) )
  table <- do.call( rbind, lapply( controls, function( ct ) do.call( rbind, lapply( names( gates ), function( g )
    do.call( rbind, lapply( instrument.dyes, function( f ) {
      cell <- instrument.spectrum( d, "Cells", f ); bead <- instrument.spectrum( d, ct, f, gates[[ g ]] )
      pk <- d$settings$peak[[ f ]]
      data.frame( Cytometer = d$cytometer, Bead = ct, Gate = g, Fluorophore = f,
                  Relative.brightness = bead[[ pk ]] / cell[[ pk ]], Angle = instrument.angle( cell, bead ),
                  stringsAsFactors = FALSE )
    } ) ) ) ) ) )
  list( matrices = matrices, table = table )
}

#' Fold change of the angle per doubling of bead brightness, within dye
#'
#' Log-log slope after centring each dye; 95% interval from resampling dyes.
fit.brightness.slope <- function( table, n.boot = 1000, seed = 42 ) {
  slope <- function( t, id ) {
    x <- log2( t$Relative.brightness ); y <- log2( t$Angle )
    x <- x - stats::ave( x, id ); y <- y - stats::ave( y, id )
    sum( x * y ) / sum( x^2 )
  }
  set.seed( seed )
  do.call( rbind, lapply( unique( table$Cytometer ), function( cy ) {
    t <- table[ table$Cytometer == cy, ]; rows <- split( seq_len( nrow( t ) ), t$Fluorophore )
    b <- replicate( n.boot, {
      pick <- sample( length( rows ), replace = TRUE )
      i <- unlist( rows[ pick ] ); slope( t[ i, ], rep( seq_along( pick ), lengths( rows[ pick ] ) ) ) } )
    ci <- 2^stats::quantile( b, c( 0.025, 0.975 ), names = FALSE )
    data.frame( Cytometer = cy, Fold.per.doubling = 2^slope( t, t$Fluorophore ), Lower = ci[ 1 ], Upper = ci[ 2 ] )
  } ) )
}
