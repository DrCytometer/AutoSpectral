# Settle the Spillover Spread and Store It in a Model

Runs
[`settle.spillover.spread()`](https://drcytometer.github.io/AutoSpectral/reference/settle.spillover.spread.md)
and stores the result in the model's `settled.spread` part, with any AF
profiles it extracted for the controls' universal negatives added to the
model's AF profiles. From then on,
[`unmix.m2pg()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.m2pg.md)
uses the settled spread for samples with AF, and AF priors and AF shape
bends are fitted under it
([`set.model.af.priors()`](https://drcytometer.github.io/AutoSpectral/reference/set.model.af.priors.md)
and
[`set.model.af.bend()`](https://drcytometer.github.io/AutoSpectral/reference/set.model.af.bend.md)
then fit them again).

A stored settled spread is kept while the noise model, the first-pass
spread, the AF profiles its cell controls were unmixed with and the
control file are unchanged; AF profiles added for samples do not affect
it. When one of them changes, the model stops using it (with a warning)
until this function is run again.

## Usage

``` r
set.model.settled.spread(
  model,
  control.dir,
  control.def.file,
  asp,
  refit = FALSE,
  verbose = TRUE,
  ...
)
```

## Arguments

- model:

  An `autospectral.model` with the spectra, the first-pass spread
  ([`get.spillover.spread()`](https://drcytometer.github.io/AutoSpectral/reference/get.spillover.spread.md)),
  the noise model and AF profiles with envelopes.

- control.dir:

  Character, folder of the control FCS files.

- control.def.file:

  Character, the control definition CSV.

- asp:

  The AutoSpectral parameter list.

- refit:

  Logical, settle again even when the stored spread is current. Default
  `FALSE`.

- verbose:

  Logical. Default `TRUE`.

- ...:

  Further arguments to
  [`settle.spillover.spread()`](https://drcytometer.github.io/AutoSpectral/reference/settle.spillover.spread.md).

## Value

The model with its `settled.spread` part set (and any extracted AF
profiles added). Unchanged, with a warning, when nothing could be
fitted.

## See also

[`settle.spillover.spread()`](https://drcytometer.github.io/AutoSpectral/reference/settle.spillover.spread.md)
