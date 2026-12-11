# fluorophore_database.r

#' @title Fluorophore Database
#'
#' @description
#' Information about fluorophores and their detection on various cytometers.
#'
#' @format A data frame with the following columns:
#' - `fluorophore`: Fluorophore name
#' - `synonym1`: Fluorophore synonym 1
#' - `synonym2`: Fluorophore synonym 2
#' - `synonym3`: Fluorophore synonym 3
#' - `synonym4`: Fluorophore synonym 4
#' - `synonym5`: Fluorophore synonym 5
#' - `synonym6`: Fluorophore synonym 6
#' - `synonym7`: Fluorophore synonym 7
#' - `synonym8`: Fluorophore synonym 8 (every `synonymN` column is searched by
#'   `match.fluorophores()` and `convert.flowjo.workspace()`, so more can be added)
#' - `channel.Aurora`: Peak channels for fluorophores on the 5-laser Aurora
#' - `channel.NL`: Peak channels for fluorophores on the 3-laser Aurora
#' - `channel.ID7000`: Peak channels for fluorophores on the 5-laser ID7000
#' - `channel.s8`: Peak channels for fluorophores on the FACSDiscover S8
#' - `channel.opteon`: Peak channels for fluorophores on the Opteon
#' - `channel.mosaic`: Peak channels for fluorophores on the Mosaic
#' - `channel.xenith`: Peak channels for fluorophores on the Xenith
#' - `channel.A5SE`: Peak channels for fluorophores on the A5 SE
#' - `channel.cytostellar`: Peak channels for fluorophores on the CytoStellar
#' - `channel.bigfoot`: Peak channels for fluorophores on the Bigfoot (the
#'   Xenith's peak channel taken to the Bigfoot detector with the nearest
#'   filter on the same laser)
#' - `excitation.laser`: Excitation laser
#' - `nominal.wavelength`: Numeric; nominal peak emission wavelength
#' - `is.viability`: Logical; whether the fluorophore is a viability dye
#' - `class`: Dye class (e.g. `Protein tandem`, `Small molecule`)
#' - `tandem.parent`: For a tandem dye, the fluorophore its donor is on its
#'   own (e.g. `PE` for `PE-Cy7`); empty otherwise
