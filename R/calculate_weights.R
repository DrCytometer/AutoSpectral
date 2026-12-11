# calculate_weights.r

#' @title Calculate Weights
#'
#' @description
#' This function calculates weights for generating a weighted least-squares (WLS)
#' unmixing matrix. It does so using mean expression levels in the provided FCS
#' file. The provided FCS file should thus be representative of the data to which
#' the unmixing matrix will be applied. One option would be to concatenate samples
#' of all FCS files to be unmixed and use that as input to `fcs.file`.
#'
#' @param fcs.file A character string specifying the path to the FCS file.
#' @param spectral.channels Character string specifying the names of the spectral
#' detectors in the FCS file. Can be obtained from `flow.control$spectral.channel`
#' or `colnames(spectra)`.
#' @param save Logical, if `TRUE`, save the weights to a CSV file in `output.dir`.
#' @param output.dir Character string specifying the directory to save the CSV
#' file, if generated.
#' @param filename Character string specifying the filename for the CSV file.
#' Default is `weights.csv`.#'
#' @param noise.floor Numeric, default `125`. Lower clamp on mean channel
#' signal before inversion, preventing near-dark channels from producing an
#' unbounded weight. Signal units, same convention as `noise.floor` elsewhere
#' in the package.
#' @param verbose Logical, default is `TRUE`. Set to `FALSE` to suppress messages.
#'
#' @return A named numeric vector with weighting for each detector.
#'
#' @export


calculate.weights <- function(
    fcs.file,
    spectral.channels,
    save = FALSE,
    output.dir = "./table_spectra",
    filename = "weights.csv",
    noise.floor = 125,
    verbose = TRUE
) {

  if ( save & !dir.exists( output.dir ) ) dir.create( output.dir )

  # import FCS
  if ( verbose ) message( "\033[32m", paste( "Reading FCS file:", fcs.file ), "\033[0m" )
  spectral.exprs <- readFCS( fcs.file, columns = spectral.channels )

  weights <- pmax( abs( colMeans( spectral.exprs ) ), noise.floor )
  weights <- 1 / weights

  names( weights ) <- spectral.channels

  if ( save ) {
    if ( verbose ) message( "\033[32mWeights saved to: ", output.dir, "\033[0m" )
    utils::write.csv( weights, file = file.path( output.dir, filename ) )
  }

  return( weights )
}
