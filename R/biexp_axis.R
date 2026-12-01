# biexp_axis.R

#' @title Biexponential Axis Breaks, Minor Ticks and Labels
#'
#' @description
#' Internal helper shared by every plot in the package that draws a
#' biexponential (logicle) fluorescence axis, so that all of them carry the
#' same log-style tick marks. Starting from the cytometer profile's
#' `asp$ribbon.breaks`, it returns, in untransformed data units:
#' \itemize{
#'   \item major breaks: the profile breaks plus every whole decade
#'     (+/-10^n) from the smallest positive profile break outwards,
#'     restricted to the axis limits;
#'   \item minor breaks: +/-k x 10^n for k = 2 to 9, from the decade of the
#'     smallest positive profile break outwards, restricted to the axis
#'     limits (on the Aurora profile: +/-2000 to 9000 in steps of 1000, then
#'     +/-20000 to 90000 in steps of 10000, and so on);
#'   \item labels: "0" at zero and a power of ten (with a minus sign on the
#'     negative side) on every other major break, except the breaks at
#'     +/- the smallest positive profile break (+/-10^3 on the Aurora
#'     profile). Those keep their tick but get no label: at the default width
#'     basis of -1000 they sit 3-5% of the axis span from zero, so their
#'     labels would overprint the "0".
#' }
#' Transform the returned `breaks` and `minor.breaks` with the plot's own
#' biexponential transform, pass them to `scale_x_continuous()` or
#' `scale_y_continuous()` together with
#' `guide = ggplot2::guide_axis( minor.ticks = TRUE )`, and set
#' `axis.minor.ticks.length = ggplot2::rel( 0.55 )` in the plot theme so the
#' minor ticks are 55% of the major tick length.
#'
#' @param breaks Numeric vector of major break values in data units,
#' normally `asp$ribbon.breaks`. If `NULL` or without a positive value,
#' decades from 10^3 are used.
#' @param limits Numeric vector of length 2, the untransformed axis limits.
#'
#' @return A list with `breaks` and `minor.breaks` (numeric, data units) and
#' `labels` (an expression vector the same length as `breaks`).
#'
#' @keywords internal

.biexp.axis.breaks <- function( breaks, limits ) {

  lo <- min( limits )
  hi <- max( limits )
  tol <- 1e-9

  pos.breaks <- breaks[ breaks > 0 ]
  label.floor <- if ( length( pos.breaks ) > 0 ) min( pos.breaks ) else 1e3
  first.decade <- floor( log10( label.floor ) + tol )
  last.decade <- floor( log10( max( abs( c( lo, hi ) ) ) ) + tol )

  if ( last.decade >= first.decade ) {
    decades <- 10 ^ seq( first.decade, last.decade )
  } else {
    decades <- numeric( 0 )
  }

  major <- sort( unique( c( 0, breaks, decades, -decades ) ) )
  major <- major[ major >= lo * ( 1 + tol ) - tol & major <= hi * ( 1 + tol ) + tol ]

  minor <- as.vector( outer( 2:9, decades ) )
  minor <- c( minor, -minor )
  minor <- minor[ minor >= lo & minor <= hi & !( minor %in% major ) ]
  minor <- sort( minor )

  format.label <- function( v ) {
    if ( v == 0 ) return( "0" )
    if ( abs( v ) <= label.floor * ( 1 + tol ) ) return( "''" )
    sign.text <- if ( v < 0 ) "-" else ""
    exponent <- floor( log10( abs( v ) ) + tol )
    mantissa <- abs( v ) / 10 ^ exponent
    if ( abs( mantissa - 1 ) < tol ) {
      paste0( sign.text, "10^", exponent )
    } else {
      paste0( sign.text, signif( mantissa, 3 ), " %*% 10^", exponent )
    }
  }

  labels <- parse( text = vapply( major, format.label, character( 1 ) ) )

  list( breaks = major, minor.breaks = minor, labels = labels )
}
