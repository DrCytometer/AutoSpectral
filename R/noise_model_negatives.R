# noise_model_negatives.R

#' Negative variances without AF under other spectra.
#'
#' The variances of the noise fit's held-out negatives (unstained cells and
#' bead negatives, unmixed by OLS) are what the positivity prior uses for a
#' sample unmixed without AF. Under other spectra (a corrected set) the
#' stored variances are moved by the change the kept negatives show between
#' the spectra the fit used (`noise.model$null.spectra`) and `spectra`:
#' stored + var(spectra) - var(fit spectra), floored at 0. When the fit kept
#' no negatives, or the spectra are the fit's own, the stored variances are
#' returned.
#'
#' @param noise.model The list returned by `estimate.noise.model()`.
#' @param spectra Fluorophore spectra (fluorophores x detectors), the same
#'   fluorophores as the fit.
#'
#' @return A list: `cells` and `beads` (named per fluorophore; `beads` is
#'   `NULL` without bead negatives).
#'
#' @noRd
.noise.null.variances <- function( noise.model, spectra ) {

  base <- noise.model$null.spectra
  ols.var <- function( x, s ) apply( unmix.ols( x, s ), 2, stats::mad )^2

  moved <- function( stored, events ) {
    if ( is.null( stored ) || is.null( events ) || is.null( base ) ||
         isTRUE( all.equal( unname( as.matrix( spectra ) ), unname( as.matrix( base ) ),
                            tolerance = 0 ) ) )
      return( stored )
    pmax( stored + ols.var( events, spectra ) - ols.var( events, base ), 0 )
  }

  list( cells = moved( noise.model$cell.null.var, noise.model$cell.negatives ),
        beads = moved( noise.model$bead.null.var, noise.model$bead.negatives ) )
}
