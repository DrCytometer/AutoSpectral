# particle_type.R
#
# Unstained samples and particle type (cells or beads), from file names and,
# when the name does not say, from forward and side scatter. The rules and
# thresholds are those of Honeychrome (unstained_selection.py and
# particle_type.py), so a folder is read the same way by both.
#
# Unstained: "unstained" anywhere in the path, or "Unst" / "Unstain" as a
# word of its own in the tube name. The tube name is the file name without
# ".fcs" and without a trailing "_<group>" (Cytek writes "<well> <tube>_<group>",
# and "FlowCode Control_Unst Samples" is a stained control of the group
# "Unst Samples"). "Unstim" (unstimulated) does not count.
#
# Cells or beads from the name: a file name holding "bead" and not "cells" is
# beads; "cells" and not "bead" is cells; anything else is left to scatter.
#
# Cells or beads from scatter: beads are all the same size, so their main
# population is far tighter in log10(FSC) x log10(SSC) than any cell
# population. The measure is the log10 area of the tightest ellipse holding a
# quarter of the events, found with the concentration steps of FAST-MCD
# (Rousseeuw & Van Driessen 1999): start from the median and covariance, keep
# the quarter of events nearest the centre (Mahalanobis distance), recompute
# centre and covariance from them, four times. On log scatter the area does
# not depend on detector gain. On 305 controls named cells or beads (117
# bead, 188 cell, several cytometers) bead controls scored -4.74 to -3.05 and
# cell controls -2.78 to -0.95; Slingshot beads, made to scatter like cells,
# scored -3.25 and -3.15. A file is beads below -2.9 and, when an unstained
# sample scores as cell-like, also more than 0.4 below the broadest unstained
# sample, which guards tight cell preparations.

.PARTICLE.CORE.FRACTION <- 0.25
.PARTICLE.CORE.STEPS    <- 4L
.PARTICLE.MIN.EVENTS    <- 200L
.PARTICLE.MAX.EVENTS    <- 20000L
.BEAD.CORE.LOG.AREA     <- -2.9
.BEAD.ANCHOR.MARGIN     <- 0.4

# The tube name of each path: the file name without ".fcs" and without a
# trailing "_<group>".
.tube.part <- function( paths ) {
  name <- sub( "\\.fcs$", "", basename( as.character( paths ) ), ignore.case = TRUE )
  head <- sub( "_[^_]*$", "", name )
  ifelse( grepl( "_", name ) & nzchar( trimws( head ) ), head, name )
}

# Whether each path names an unstained sample (see the file header).
.is.unstained.name <- function( paths ) {
  paths <- as.character( paths )
  paths[ is.na( paths ) ] <- ""
  grepl( "unstained", paths, ignore.case = TRUE ) |
    grepl( "(?<![a-z0-9])unst(?:ain)?(?![a-z])", .tube.part( paths ), ignore.case = TRUE, perl = TRUE )
}

# "beads", "cells" or "" (the name does not say) from each file name.
.particle.from.name <- function( paths ) {
  base <- basename( as.character( paths ) )
  bead <- grepl( "bead", base, ignore.case = TRUE )
  cells <- grepl( "cells", base, ignore.case = TRUE )
  ifelse( bead & !cells, "beads", ifelse( cells & !bead, "cells", "" ) )
}

# log10 area of the tightest ellipse holding `fraction` of the events of a
# two-column log10 scatter matrix; NA with too few events or a degenerate
# covariance.
.scatter.core.log.area <- function( xy, fraction = .PARTICLE.CORE.FRACTION, steps = .PARTICLE.CORE.STEPS ) {
  if ( nrow( xy ) < .PARTICLE.MIN.EVENTS ) return( NA_real_ )
  h <- max( 3L, as.integer( nrow( xy ) * fraction ) )
  centre <- apply( xy, 2, stats::median )
  cov <- stats::cov( xy )
  for ( s in seq_len( steps ) ) {
    md <- tryCatch( stats::mahalanobis( xy, centre, cov ), error = function( e ) NULL )
    if ( is.null( md ) ) return( NA_real_ )
    core <- xy[ order( md )[ seq_len( h ) ], , drop = FALSE ]
    centre <- colMeans( core )
    cov <- stats::cov( core )
  }
  d <- det( cov )
  if ( !is.finite( d ) || d <= 0 ) NA_real_ else log10( pi * sqrt( d ) )
}

# Core area of each file, from up to `max.events` events (NA when the file
# cannot be read or scored).
.particle.scatter.scores <- function( paths, asp, max.events = .PARTICLE.MAX.EVENTS, seed = 0L ) {
  ceilings <- c( if ( is.null( asp$scatter.data.max.x ) ) Inf else asp$scatter.data.max.x,
                 if ( is.null( asp$scatter.data.max.y ) ) Inf else asp$scatter.data.max.y )
  unname( vapply( paths, function( p ) tryCatch(
    .scatter.core.log.area( .af.assign.log.scatter( .af.assign.read.scatter( p, asp, max.events, seed ), ceilings ) ),
    error = function( e ) NA_real_ ), numeric( 1 ) ) )
}

# Cells or beads for each file: from its name, else from scatter. `unstained`
# marks the unstained files, whose broadest core is the reference for the
# margin. Returns list( type ("cells", "beads", or "" when neither the name
# nor scatter decides), score (core log10 area, NA where not read), anchor,
# from.scatter (logical) ).
.particle.types <- function( paths, asp, unstained = rep( FALSE, length( paths ) ) ) {
  type <- .particle.from.name( paths )
  score <- rep( NA_real_, length( paths ) )
  todo <- which( type == "" )
  out <- list( type = type, score = score, anchor = NA_real_, from.scatter = rep( FALSE, length( paths ) ) )
  if ( !length( todo ) || is.null( asp ) ) return( out )
  anchor.idx <- which( unstained & type != "beads" )
  read <- sort( union( todo, anchor.idx ) )
  score[ read ] <- .particle.scatter.scores( paths[ read ], asp )
  anchor <- if ( any( is.finite( score[ anchor.idx ] ) ) ) max( score[ anchor.idx ], na.rm = TRUE ) else NA_real_
  tight <- score[ todo ] < .BEAD.CORE.LOG.AREA
  if ( is.finite( anchor ) && anchor >= .BEAD.CORE.LOG.AREA )
    tight <- tight & score[ todo ] < anchor - .BEAD.ANCHOR.MARGIN
  type[ todo ] <- ifelse( is.na( tight ), "", ifelse( tight, "beads", "cells" ) )
  list( type = type, score = score, anchor = anchor, from.scatter = seq_along( paths ) %in% todo & type != "" )
}
