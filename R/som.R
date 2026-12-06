# som.R

#' @title Cluster Data with a Self-Organizing Map
#'
#' @description
#' Batch self-organizing map used as the clustering engine behind
#' `get.af.spectra()` and `get.fluor.variants()`. Uses the OpenMP-accelerated
#' trainer (`som_train_batch_cpp()`) from AutoSpectralRcpp when available and
#' otherwise runs the same batch algorithm in base R, so a plain
#' `AutoSpectral` install gives the same codebook as one with AutoSpectralRcpp,
#' only more slowly. Both paths share the seeded initial codebook and radius
#' schedule.
#'
#' Each epoch assigns every event to its nearest code, then moves each code to
#' the mean of all events weighted by the neighbourhood kernel
#' `exp(-d^2 / radius^2)` between the code and each event's nearest code, where
#' `d` is their distance on the SOM grid.
#'
#' @param data Numeric matrix, training events x features. Must have colnames.
#' @param som.dim Integer, side length of the square SOM grid.
#' @param rlen Integer, number of epochs (full passes over the data).
#'   Default `10`.
#' @param radius Length-2 numeric vector, start/end neighbourhood radius.
#'   Default `NULL`, which derives both ends from the grid's own neighbour
#'   distances (67th percentile down to a small non-zero floor). The radius
#'   decreases linearly from the first value to the second over `rlen`
#'   epochs.
#' @param dist Integer 1:4, distance function (1 manhattan, 2 euclidean,
#'   3 chebyshev, 4 cosine). Default `4`.
#' @param seed Integer, RNG seed for the initial codebook sample. Callers
#'   should pass `asp$bird.seed`.
#' @param threads Integer, OpenMP threads for the accelerated path. Default
#'   `0` (all available cores). Ignored on the base R path, which uses
#'   whatever threading the linked BLAS provides for the euclidean and cosine
#'   distance searches.
#' @param unit.norm Logical, default `FALSE`. Scale every training row to unit
#'   L2 length before training. Appropriate with `dist = 4` (cosine), where the
#'   distortion-minimising code is the mean of unit event vectors rather than
#'   the mean of raw ones; without it, bright events dominate each node's code.
#'   Leaves cosine distances, and therefore node assignments, unchanged. Has no
#'   principled justification under `dist = 2` and is left off by default so
#'   existing callers are unaffected. Note that the returned codes are then on
#'   the unit-normalised scale.
#'
#' @return A list with `codes` (matrix, SOM nodes x features), `grid`, and
#'   `nNodes`.
#'
#' @keywords internal
#' @export

get.som.codes <- function(
    data,
    som.dim,
    rlen      = 10L,
    radius    = NULL,
    dist      = 4L,
    seed      = 1337L,
    threads   = 0L,
    unit.norm = FALSE
) {

  if ( is.null( colnames( data ) ) )
    stop( "`data` must have colnames.", call. = FALSE )

  # Under cosine distance the code minimising within-node distortion is the
  # direction of the sum of unit event vectors, not the arithmetic mean of the
  # raw vectors. The batch trainer accumulates raw values, so scaling each row
  # to unit length here makes the update consistent with the distance. Row
  # scaling leaves cosine distances unchanged, so assignments are unaffected;
  # only the relative influence of bright and dim events on each code changes.
  if ( unit.norm ) {
    row.norm <- sqrt( rowSums( data^2 ) )
    keep     <- row.norm > 0
    if ( !all( keep ) ) {
      data     <- data[ keep, , drop = FALSE ]
      row.norm <- row.norm[ keep ]
    }
    data <- data / row.norm
  }

  grid   <- expand.grid( seq_len( som.dim ), seq_len( som.dim ) )
  ncodes <- nrow( grid )

  if ( nrow( data ) < ncodes )
    stop(
      paste0(
        "Not enough events (", nrow( data ), ") to initialise a ",
        som.dim, "x", som.dim, " SOM (", ncodes, " nodes)."
      ),
      call. = FALSE
    )

  nhbrdist <- as.matrix( stats::dist( grid, method = "maximum" ) )

  if ( is.null( radius ) )
    radius <- as.numeric( stats::quantile( nhbrdist, 0.67 ) * c( 1, 0.1 ) )
  # NOTE: batch SOM's neighbourhood kernel is exp(-d^2/radius^2), so unlike
  # the retired online trainer the end radius must stay strictly positive --
  # collapsing to 0 starves every node outside the exact best-matching unit.

  has.rcpp.som <- requireNamespace( "AutoSpectralRcpp", quietly = TRUE ) &&
    ( "som_train_batch_cpp" %in% ls( getNamespace( "AutoSpectralRcpp" ) ) )

  set.seed( seed )
  init.codes <- data[ sample( seq_len( nrow( data ) ), ncodes, replace = FALSE ), , drop = FALSE ]
  radii      <- seq( radius[ 1 ], radius[ 2 ], length.out = rlen )

  if ( has.rcpp.som ) {

    codes <- AutoSpectralRcpp::som_train_batch_cpp(
      data       = data,
      init_codes = init.codes,
      nhbrdist   = nhbrdist,
      radii      = radii,
      dist       = dist,
      n_threads  = threads
    )

    colnames( codes ) <- colnames( data )

  } else {

    # Euclidean and cosine find the nearest code from one matrix product per
    # block of events: euclidean maximises 2 x.c - |c|^2, cosine maximises
    # x.c / |c| (|x| is the same for every code). Manhattan and chebyshev
    # compare each event against each code in turn. Ties go to the lowest
    # code index, as in the compiled trainer.
    n.events <- nrow( data )
    blocks   <- split( seq_len( n.events ), ceiling( seq_len( n.events ) / 65536 ) )
    nearest  <- integer( n.events )
    codes    <- init.codes
    rownames( codes ) <- NULL

    for ( r in radii ) {

      if ( dist == 2L || dist == 4L ) {

        code.sq    <- rowSums( codes^2 )
        code.scale <- if ( dist == 4L ) ifelse( code.sq > 0, 1 / sqrt( code.sq ), 0 ) else code.sq
        codes.t    <- t( codes )

        for ( idx in blocks ) {
          dots  <- data[ idx, , drop = FALSE ] %*% codes.t
          score <- if ( dist == 4L ) sweep( dots, 2, code.scale, "*" ) else
            sweep( 2 * dots, 2, code.scale, "-" )
          nearest[ idx ] <- max.col( score, ties.method = "first" )
        }

      } else {

        best <- rep( Inf, n.events )
        for ( cd in seq_len( ncodes ) ) {
          d <- abs( data[ , 1 ] - codes[ cd, 1 ] )
          for ( j in seq_len( ncol( data ) )[ -1 ] ) {
            dj <- abs( data[ , j ] - codes[ cd, j ] )
            d  <- if ( dist == 1L ) d + dj else pmax( d, dj )
          }
          closer            <- d < best
          best[ closer ]    <- d[ closer ]
          nearest[ closer ] <- cd
        }

      }

      counts <- tabulate( nearest, ncodes )
      sums   <- matrix( 0, ncodes, ncol( data ) )
      grp    <- rowsum( data, nearest )
      sums[ as.integer( rownames( grp ) ), ] <- grp

      kernel <- exp( -nhbrdist^2 / max( r, 1e-10 )^2 )
      weight <- drop( crossprod( kernel, counts ) )
      update <- crossprod( kernel, sums )

      # A node with no weighted events in range keeps its previous code.
      moved <- weight > 0
      codes[ moved, ] <- update[ moved, , drop = FALSE ] / weight[ moved ]
    }

    colnames( codes ) <- colnames( data )

  }

  list( codes = codes, grid = grid, nNodes = ncodes )
}
