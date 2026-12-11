# Run Spectral Correction for the Groups of a Model and Store It

Runs
[`fix.my.unmix()`](https://drcytometer.github.io/AutoSpectral/reference/fix.my.unmix.md)
for each correction group of the model's sample table (or of `groups`),
measures the spillover spread again on the controls under each group's
corrected spectra, and stores the result in the model's `corrections`
part. From then on
[`unmix.fcs()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.fcs.md)
and
[`unmix.folder()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.folder.md)
(`pipeline = "noise"`, `use.corrections = TRUE`) unmix each file of a
group with the group's active corrected rows in place of the base rows.
The base spectra are not changed; untick a row with
[`set.correction.active()`](https://drcytometer.github.io/AutoSpectral/reference/set.correction.active.md).

Bead files take no part. The events are read in the gating the model's
spread was measured in (`gating` of
[`get.spillover.spread()`](https://drcytometer.github.io/AutoSpectral/reference/get.spillover.spread.md)).
A group whose files, unstained sample, settings and model are unchanged
since it was stored is kept unless `refit`.

## Usage

``` r
set.model.corrections(
  model,
  asp,
  control.dir = NULL,
  control.def.file = NULL,
  groups = NULL,
  unstained = NULL,
  max.events = .SC.MAX.EVENTS,
  seed = .SC.SEED,
  smooth.updates = TRUE,
  fixed.fluorophores = NULL,
  settings = list(),
  output.dir = NULL,
  refit = FALSE,
  use.rcpp = TRUE,
  threads = NULL,
  verbose = TRUE
)
```

## Arguments

- model:

  An `autospectral.model` (see
  [`prepare.unmixing()`](https://drcytometer.github.io/AutoSpectral/reference/prepare.unmixing.md))
  whose sample table gives each file's AF profile and correction group.

- asp:

  The AutoSpectral parameter list.

- control.dir, control.def.file:

  The single-stained controls: each control's noise (see
  [`fix.my.unmix()`](https://drcytometer.github.io/AutoSpectral/reference/fix.my.unmix.md))
  and the spread under the corrected spectra. Without them, neither is
  measured.

- groups:

  Optional named list, group name to fully stained files. Default
  `NULL`: the sample table's `correction.group` column (cell files
  only).

- unstained:

  Optional named character vector, group name to unstained FCS file.
  Groups not named take the default of
  [`fix.my.unmix()`](https://drcytometer.github.io/AutoSpectral/reference/fix.my.unmix.md).

- max.events, seed, smooth.updates, fixed.fluorophores, settings:

  As in
  [`fix.my.unmix()`](https://drcytometer.github.io/AutoSpectral/reference/fix.my.unmix.md).

- output.dir:

  Optional folder for each group's tables (corrections, phase one's
  coefficients, the sources) and spectra figure.

- refit:

  Logical, run every group again. Default `FALSE`.

- use.rcpp, threads, verbose:

  As in
  [`fix.my.unmix()`](https://drcytometer.github.io/AutoSpectral/reference/fix.my.unmix.md).

## Value

The model with its `corrections` part set.

## See also

[`fix.my.unmix()`](https://drcytometer.github.io/AutoSpectral/reference/fix.my.unmix.md),
[`set.correction.active()`](https://drcytometer.github.io/AutoSpectral/reference/set.correction.active.md),
[`unmix.corrected()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.corrected.md)
