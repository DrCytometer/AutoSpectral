# Learn the Spectral Variant Terms and Store Them in a Model

Runs
[`learn.variant.terms()`](https://drcytometer.github.io/AutoSpectral/reference/learn.variant.terms.md)
and stores the result in the model's `variant.terms` part, for
`unmix.m2pg( use.variants = TRUE )`, with the AF profile it extracted
for the noise model's unstained sample, if any, added to the model's AF
profiles. Stored terms are kept while the noise model, the AF row they
were learnt with and the control file are unchanged; otherwise the model
stops using them (with a warning) until this function is run again.
Terms learnt with another event gating are learnt again.

## Usage

``` r
set.model.variant.terms(
  model,
  control.dir,
  control.def.file,
  asp,
  refit = FALSE,
  gating = "automated",
  singlet.quantiles = .GATING.SINGLET.QUANTILES,
  remove.doublets = TRUE,
  verbose = TRUE,
  ...
)
```

## Arguments

- model:

  An `autospectral.model` with the spectra and the noise model (and AF
  profiles, for the AF row of cell controls).

- control.dir:

  Character, folder of the control FCS files.

- control.def.file:

  Character, the control definition CSV: each fluorophore's control, its
  control type and universal negative.

- asp:

  The AutoSpectral parameter list (`asp$expr.data.max`).

- refit:

  Logical, learn again even when the stored terms are current. Default
  `FALSE`.

- gating:

  Which events of each control, negative and unstained file are read:
  `"automated"` (default), the cleaning
  [`get.spectra.automated()`](https://drcytometer.github.io/AutoSpectral/reference/get.spectra.automated.md)
  applies to the controls (scatter maxima and, with `remove.doublets`,
  the Area/Height singlet gate); a `flow.control` from
  [`define.flow.control()`](https://drcytometer.github.io/AutoSpectral/reference/define.flow.control.md),
  the events inside each control's scatter gate; or `"none"`, every
  event. Use the gating the spectra were isolated with.

- singlet.quantiles, remove.doublets:

  The singlet gate of `gating = "automated"`, as in
  [`get.spectra.automated()`](https://drcytometer.github.io/AutoSpectral/reference/get.spectra.automated.md).
  Defaults `c( 0.85, 0.975 )` and `TRUE`.

- verbose:

  Logical. Default `TRUE`.

- ...:

  Further arguments to
  [`learn.variant.terms()`](https://drcytometer.github.io/AutoSpectral/reference/learn.variant.terms.md).

## Value

The model with its `variant.terms` part set (and any extracted AF
profile added).

## See also

[`learn.variant.terms()`](https://drcytometer.github.io/AutoSpectral/reference/learn.variant.terms.md)
