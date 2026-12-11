# Correct, Then Unmix

Runs Spectral Correction on the fully stained files of `fcs.dir` and
unmixes them with the corrected spectra: the files are entered in the
model's sample table, given correction groups (`groups`), corrected
([`set.model.corrections()`](https://drcytometer.github.io/AutoSpectral/reference/set.model.corrections.md),
which keeps groups whose inputs are unchanged), and unmixed by
`unmix.folder( pipeline = "noise" )`. The correction tables and figures
are saved in `output.dir` before any file is unmixed.

## Usage

``` r
unmix.corrected(
  fcs.dir,
  model,
  asp,
  control.dir = NULL,
  control.def.file = NULL,
  groups = c("table", "all", "folder"),
  af.assignment = NULL,
  output.dir = NULL,
  correction.args = list(),
  ...
)
```

## Arguments

- fcs.dir:

  Character, the folder of the fully stained files.

- model:

  An `autospectral.model` (see
  [`prepare.unmixing()`](https://drcytometer.github.io/AutoSpectral/reference/prepare.unmixing.md)).

- asp:

  The AutoSpectral parameter list.

- control.dir, control.def.file:

  The single-stained controls (see
  [`set.model.corrections()`](https://drcytometer.github.io/AutoSpectral/reference/set.model.corrections.md)).

- groups:

  `"table"` (default: the sample table's correction groups), `"all"`
  (one group of every cell file without one) or `"folder"` (one group
  per folder).

- af.assignment:

  As in
  [`unmix.folder()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.folder.md).

- output.dir:

  Character, folder of the unmixed files and the correction tables.
  Default `asp$unmixed.fcs.dir`.

- correction.args:

  Named list of further arguments to
  [`set.model.corrections()`](https://drcytometer.github.io/AutoSpectral/reference/set.model.corrections.md).

- ...:

  Further arguments to
  [`unmix.folder()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.folder.md).

## Value

Invisibly, the model with its corrections and sample table.
