# estimate_biexp.R

#' @title Estimate Biexponential Transforms From the Data
#'
#' @description
#' Sets a biexponential (logicle) transform for each channel automatically, in
#' the way of `flowCore::estimateLogicle()`. The top of the scale and the
#' number of decades come from the cytometer's parameters, and the width comes
#' from the channel's own negative events. The transforms are those of
#' [biexp.transform()].
#'
#' @details
#' The width follows Parks, Roederer & Moore (2006):
#' \deqn{W = (M - \log_{10}(T / (k |r|))) / 2}
#' where \eqn{T} is the top of the scale, \eqn{M} the number of decades,
#' \eqn{r} the 5th percentile of the events below zero and \eqn{k} the
#' `headroom`. \eqn{W} is kept between 0 and \eqn{M / 2}, and is returned as
#' the FlowJo-style width basis, \eqn{-10^{2W}}.
#'
#' The negative events of a sample count only when they are at least
#' `min.negative.fraction` of its events. Where nearly every event is positive,
#' the few events below zero are outliers and say nothing about the spread of
#' the negatives. With several samples, \eqn{r} is the median over the samples,
#' so one sample cannot set it. A channel without enough negative events gets
#' the cytometer's default width basis, with a message.
#'
#' Debris, doublets and dead cells spread far below zero and make the widths
#' too large. Gate them out first: pass in viable single cells.
#'
#' @param data Unmixed (or compensated) data: a matrix or data frame with
#'   events in rows and named channels in columns, or a list of these with one
#'   element per sample.
#' @param channels Character vector, the channels to transform. Default `NULL`
#'   uses every numeric column except scatter, time and the other
#'   non-fluorescence channels of the cytometer.
#' @param cytometer The type of cytometer, as for [get.autospectral.param()].
#'   Default is `aurora`. Ignored when `asp` is given.
#' @param asp The AutoSpectral parameter list. Default `NULL` uses the
#'   parameters for `cytometer`.
#' @param max.range Numeric, the top of the scale. Default is the cytometer's.
#' @param pos Numeric, the number of decades of the whole display. Default is
#'   the cytometer's.
#' @param headroom Numeric, how far beyond the 5th percentile of the negative
#'   events the display reaches, as a multiple of it. Default `2`.
#' @param min.negative.fraction Numeric, the smallest share of a sample's
#'   events below zero for the sample to count. Default `0.01`.
#' @param min.negative.events Numeric, the fewest negative events needed to
#'   estimate a width. Default `50`.
#'
#' @return A list with
#' * `transform`: a function that takes a matrix or data frame and returns it
#'   with the estimated channels transformed. Other columns are unchanged.
#' * `inverse`: the function that undoes `transform`.
#' * `parameters`: a data frame with one row per channel: `channel`,
#'   `max.range`, `pos`, `width.basis` and `estimated`, which is `FALSE` where
#'   the default width basis was used.
#'
#' @references
#' Parks DR, Roederer M, Moore WA (2006). A new "Logicle" display method
#' avoids deceptive effects of logarithmic scaling for low signals and
#' compensated data. Cytometry A, 69(6):541-551.
#'
#' @seealso [biexp.transform()], [create.biplot()]
#'
#' @examples
#' set.seed( 1 )
#' unmixed <- cbind(
#'   "BV421-A" = c( rnorm( 2000, 0, 200 ), rnorm( 1000, 20000, 3000 ) ),
#'   "PE-A" = c( rnorm( 2000, 0, 800 ), rnorm( 1000, 50000, 8000 ) )
#' )
#' biexp <- estimate.biexp( unmixed, cytometer = "aurora" )
#' biexp$parameters
#' scaled <- biexp$transform( unmixed )
#'
#' @export

estimate.biexp <- function(
    data,
    channels = NULL,
    cytometer = "aurora",
    asp = NULL,
    max.range = NULL,
    pos = NULL,
    headroom = 2,
    min.negative.fraction = 0.01,
    min.negative.events = 50
  ) {

  # the ID7000's warning about detector voltages has no bearing on the display
  if ( is.null( asp ) )
    asp <- suppressWarnings( get.autospectral.param( cytometer = cytometer, figures = FALSE ) )
  defaults <- asp$default.transformation.param

  if ( is.null( max.range ) ) max.range <- defaults$max.range
  if ( is.null( pos ) ) pos <- defaults$pos

  # one matrix or data frame per sample
  samples <- if ( is.list( data ) && !is.data.frame( data ) ) data else list( data )
  if ( length( samples ) == 0 || any( lengths( lapply( samples, dim ) ) != 2 ) )
    stop( "`data` must be a matrix or data frame, or a list of them.", call. = FALSE )

  shared <- Reduce( intersect, lapply( samples, colnames ) )

  if ( is.null( channels ) ) {
    first <- samples[[ 1 ]]
    is.num <- vapply( shared, function( ch ) is.numeric( first[ , ch ] ), logical( 1 ) )
    skip <- grepl( paste( c( asp$non.spectral.channel, "AF Index" ), collapse = "|" ), shared )
    channels <- shared[ is.num & !skip ]
    if ( length( channels ) == 0 )
      stop( "No fluorescence channels were found in `data`.", call. = FALSE )
  } else {
    missing <- setdiff( channels, shared )
    if ( length( missing ) > 0 )
      stop( "Channels not in the data: ", paste( missing, collapse = ", " ), call. = FALSE )
  }

  width.basis <- vapply( channels, function( ch ) {
    .estimate.width.basis(
      lapply( samples, function( s ) s[ , ch ] ),
      max.range, pos, headroom, min.negative.fraction, min.negative.events )
  }, numeric( 1 ) )

  estimated <- !is.na( width.basis )
  width.basis[ !estimated ] <- defaults$width

  if ( any( !estimated ) )
    message(
      "Too few negative events to estimate a width, so the default width basis (",
      defaults$width, ") is used for: ",
      paste( channels[ !estimated ], collapse = ", " )
    )

  make.transforms <- function( inverse ) {
    lapply( stats::setNames( width.basis, channels ), function( w ) {
      biexp.transform(
        channelRange = defaults$length,
        maxValue = max.range,
        pos = pos,
        neg = defaults$neg,
        widthBasis = w,
        inverse = inverse )
    } )
  }

  apply.transforms <- function( transforms ) {
    force( transforms )
    function( data ) {
      for ( ch in intersect( names( transforms ), colnames( data ) ) )
        data[ , ch ] <- transforms[[ ch ]]( data[ , ch ] )
      data
    }
  }

  list(
    transform = apply.transforms( make.transforms( FALSE ) ),
    inverse = apply.transforms( make.transforms( TRUE ) ),
    parameters = data.frame(
      channel = channels,
      max.range = max.range,
      pos = pos,
      width.basis = unname( width.basis ),
      estimated = unname( estimated ) )
  )
}


#' @title Width Basis From the Negative Events
#'
#' @description
#' The width rule of [estimate.biexp()] for one channel.
#'
#' @param x List of numeric vectors, the channel's events in each sample.
#' @param max.range,pos,headroom,min.negative.fraction,min.negative.events See
#'   [estimate.biexp()].
#'
#' @return Numeric, the (negative) width basis, or `NA` when there are too few
#'   negative events.
#'
#' @noRd

.estimate.width.basis <- function(
    x,
    max.range,
    pos,
    headroom = 2,
    min.negative.fraction = 0.01,
    min.negative.events = 50
  ) {

  negatives <- lapply( x, function( values ) {
    values <- values[ is.finite( values ) ]
    below <- values[ values < 0 ]
    if ( length( below ) < min.negative.fraction * length( values ) ) numeric( 0 ) else below
  } )
  enough <- lengths( negatives ) >= min.negative.events

  if ( any( enough ) ) {
    r <- stats::median( vapply( negatives[ enough ], stats::quantile, numeric( 1 ),
                                probs = 0.05, names = FALSE ) )
  } else {
    # small samples count together
    pooled <- unlist( negatives )
    if ( length( pooled ) == 0 || length( pooled ) < min.negative.events ) return( NA_real_ )
    r <- stats::quantile( pooled, 0.05, names = FALSE )
  }

  w <- ( pos - log10( max.range / ( headroom * abs( r ) ) ) ) / 2

  # a hair inside the limit, which biexp.transform() checks on the rounded value
  -10 ^ ( 2 * max( 0, min( w, pos / 2 * ( 1 - 1e-9 ) ) ) )
}
