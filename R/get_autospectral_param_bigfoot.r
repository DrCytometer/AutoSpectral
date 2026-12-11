# get_autospectral_param_bigfoot.r

#' @title Get Autospectral Parameters for the Bigfoot Cytometer
#'
#' @description
#' Returns parameters for running a calculation of unmixing with
#' AutoSpectral on the Thermo Fisher Bigfoot spectral cell sorter, without
#' creating any figures or tables. The scatter channels (`FSC07-A`,
#' `SSC58-A`), the data ceiling (100,000) and the channels left out of the
#' spectral detectors are those Honeychrome uses for the Bigfoot. The 51
#' spectral detectors (`FL04-A` to `FL55-A`, six lasers) are listed with
#' their lasers and filters in the `Bigfoot` columns of
#' `cytometer_database.csv`. Bigfoot exports can be clamped at zero (no
#' negative values); the noise model detects this and unmixes such files
#' with its weights for clamped data.
#'
#' @param autosp.param A list of initial AutoSpectral parameters.
#'
#' @return A list of AutoSpectral parameters specific to the Bigfoot.
#'
#' @export

get.autospectral.param.bigfoot <- function( autosp.param )
{
  # add cytometer-specific parameters
  autosp.param$cytometer <- "Bigfoot"

  autosp.param$scatter.data.min.x <- 0

  autosp.param$scatter.data.max.x <- 100000

  autosp.param$scatter.data.min.y <- 0

  autosp.param$scatter.data.max.y <- 100000

  autosp.param$expr.data.min <- -20

  autosp.param$expr.data.max <- 100000

  autosp.param$default.scatter.parameter <- c( "FSC07-A", "SSC58-A" )

  autosp.param$default.time.parameter <- "Time"

  autosp.param$default.transformation.param <- list(
          length = 256,
          max.range = 100000,
          pos = 4.00,
          neg = 0,
          width = -500
        )

  autosp.param$time.and.scatter <- c(
    "FSC", "SSC", "Time", "Clock"
  )

  # the -Comp channels are the instrument's own unmixed or compensated
  # values (including FSC07-Comp), not detectors
  autosp.param$non.spectral.channel <- c(
    "Time", "Clock", "SSC", "FSC", "-H", "-W", "Comp", "GateMatch", "SortIndex",
    "DropsSorted", "SortDestination"
  )

  # 405 nm, 507/19
  autosp.param$af.channel <- "FL30-A"

  autosp.param$data.step <- 1e4

  autosp.param$large.gate.scaling.x <- 1.5
  autosp.param$large.gate.scaling.y <- 4.5

  autosp.param$ribbon.breaks <- c( -1e3, 0, 1e3, 3e3, 1e4, 3e4 )

  autosp.param$sim.threshold <- 0.975

  return( autosp.param )

}
