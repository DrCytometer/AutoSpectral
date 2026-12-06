# launch_autospectral_app.R

#' @title Launch the AutoSpectral App
#'
#' @description
#' Opens the AutoSpectral app, an optional point-and-click front end to the
#' package's functions, in a web browser. The app prepares the small files a
#' run needs; the unmixing itself is done by the package's functions.
#'
#' Pages:
#' - **Control file**: lists the single-stained control FCS files of a
#'   folder with their fluorophores, markers, peak channels and negatives
#'   filled in by `create.control.file()`, lets you correct them, checks the
#'   table with `check.control.file()` and saves the control file.
#' - **Samples**: one row per sample FCS file with the AF profile it is
#'   unmixed with, cells or beads, and its correction group. The AF profiles
#'   offered are those a run with the control file will extract (its AF row,
#'   its negative cell rows and the cell controls' universal negatives), or
#'   those held by a saved model (`prepare.unmixing()`). Saves the table as a
#'   CSV for `run.autospectral( samples = )` and, when a model was opened,
#'   into the model's per-sample table (`set.model.samples()`), where
#'   `unmix.folder()` reads it.
#'
#' The app needs the packages shiny, DT, shinyFiles and shinyjs. AutoSpectral
#' suggests them but does not install them, and the app installs nothing: if
#' any is missing the call stops and names them.
#'
#' @param dir Character, the folder the app starts in. It is the first place
#'   offered when browsing for files and the "Working directory" the app can
#'   save to. Default: the current working directory.
#' @param launch.browser Logical, open the app in the default web browser.
#'   Default `TRUE`. Passed to `shiny::runApp()`.
#' @param port Optional port for the app. Default `NULL`: chosen by shiny.
#'
#' @return Nothing; the call returns when the app is closed (close the
#'   browser tab, then press Escape or Stop in the R console).
#'
#' @seealso [create.control.file()], [check.control.file()],
#'   [define.sample.table()], [set.model.samples()], [run.autospectral()]
#'
#' @export

launch.autospectral.app <- function( dir = getwd(), launch.browser = TRUE, port = NULL ) {

  needed <- c( "shiny", "DT", "shinyFiles", "shinyjs" )
  missing <- needed[ !vapply( needed, requireNamespace, logical( 1 ), quietly = TRUE ) ]
  if ( length( missing ) )
    stop( "The AutoSpectral app needs these packages: ", paste( missing, collapse = ", " ),
          ". Install them with install.packages( c( ",
          paste0( "\"", missing, "\"", collapse = ", " ), " ) ).", call. = FALSE )
  if ( !dir.exists( dir ) ) stop( "Folder not found: ", dir, call. = FALSE )

  app.dir <- system.file( "shiny", package = "AutoSpectral" )
  if ( !nzchar( app.dir ) )
    stop( "The app's files are missing from this installation of AutoSpectral. Install the package again.",
          call. = FALSE )

  old <- options( autospectral.app.dir = normalizePath( dir ) )
  on.exit( options( old ), add = TRUE )
  shiny::runApp( app.dir, launch.browser = launch.browser, port = port )
  invisible( NULL )
}
