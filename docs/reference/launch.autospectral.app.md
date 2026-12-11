# Launch the AutoSpectral App

Opens the AutoSpectral app, an optional point-and-click front end to the
package's functions, in a web browser. The app prepares the small files
a run needs; the unmixing itself is done by the package's functions.

Pages:

- **Control file**: lists the single-stained control FCS files of a
  folder with their fluorophores, markers, peak channels and negatives
  filled in by
  [`create.control.file()`](https://drcytometer.github.io/AutoSpectral/reference/create.control.file.md),
  lets you correct them, checks the table with
  [`check.control.file()`](https://drcytometer.github.io/AutoSpectral/reference/check.control.file.md)
  and saves the control file.

- **Samples**: one row per sample FCS file with the AF profile it is
  unmixed with, cells or beads, and its correction group. The AF
  profiles offered are those a run with the control file will extract
  (its AF row, its negative cell rows and the cell controls' universal
  negatives), or those held by a saved model
  ([`prepare.unmixing()`](https://drcytometer.github.io/AutoSpectral/reference/prepare.unmixing.md)).
  Saves the table as a CSV for `run.autospectral( samples = )` and, when
  a model was opened, into the model's per-sample table
  ([`set.model.samples()`](https://drcytometer.github.io/AutoSpectral/reference/set.model.samples.md)),
  where
  [`unmix.folder()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.folder.md)
  reads it. AF profiles can be suggested from each file's forward and
  side scatter
  ([`suggest.af.profiles()`](https://drcytometer.github.io/AutoSpectral/reference/suggest.af.profiles.md)).

- **Run**: starts
  [`run.autospectral()`](https://drcytometer.github.io/AutoSpectral/reference/run.autospectral.md)
  with those settings in a separate R process that keeps going when the
  app is closed, follows its stages, unmixed files and log, and stops or
  resumes it. The run folder gets `run_autospectral.R`, a script making
  the same call without the app.

- **Review**: any run folder's stages, control file issues, sample
  table, unmixed files, model and figures, and biaxial plots of an
  unmixed file drawn on request from a random subsample of a chosen
  size.

The Control file and Samples pages find FCS files in subfolders, take
unstained samples outside the control file (each giving an AF profile;
saved as `unstained_samples.csv` for
`run.autospectral( unstained.samples = )`), and keep the warnings of
loading files and of suggestions in a Notes and warnings panel. The
cytometer is chosen at the top of the app.

The app needs the packages shiny, DT, shinyFiles, shinyjs and callr.
AutoSpectral suggests them but does not install them, and the app
installs nothing: if any is missing the call stops and names them.

## Usage

``` r
launch.autospectral.app(dir = getwd(), launch.browser = TRUE, port = NULL)
```

## Arguments

- dir:

  Character, the folder the app starts in. It is the first place offered
  when browsing for files and the "Working directory" the app can save
  to. Default: the current working directory.

- launch.browser:

  Logical, open the app in the default web browser. Default `TRUE`.
  Passed to
  [`shiny::runApp()`](https://rdrr.io/pkg/shiny/man/runApp.html).

- port:

  Optional port for the app. Default `NULL`: chosen by shiny.

## Value

Nothing; the call returns when the app is closed (close the browser tab,
then press Escape or Stop in the R console).

## See also

[`create.control.file()`](https://drcytometer.github.io/AutoSpectral/reference/create.control.file.md),
[`check.control.file()`](https://drcytometer.github.io/AutoSpectral/reference/check.control.file.md),
[`define.sample.table()`](https://drcytometer.github.io/AutoSpectral/reference/define.sample.table.md),
[`set.model.samples()`](https://drcytometer.github.io/AutoSpectral/reference/set.model.samples.md),
[`run.autospectral()`](https://drcytometer.github.io/AutoSpectral/reference/run.autospectral.md)
