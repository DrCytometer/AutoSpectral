# Create an AutoSpectral Model

Creates the object that carries everything the noise-model unmixing
needs: the fluorophore spectra, the AF profiles, the spillover spread,
the noise model, and the per-sample choices (which AF profile each file
uses, whether it holds cells or beads, and its correction group). Later
parts (AF shape bend, spectral variant terms, settled spread,
corrections) are added to the same object.

In plain terms: the unmixing needs several pieces measured from the
controls, and each piece is only right for the spectra it was measured
with. The model records, for every piece, a fingerprint of the spectra,
control file and settings it was built from, so a piece built with other
spectra is refused with the name of the step to run again, rather than
used without a word.

Save the model with [`saveRDS()`](https://rdrr.io/r/base/readRDS.html)
and read it back with
[`readRDS()`](https://rdrr.io/r/base/readRDS.html).

## Usage

``` r
autospectral.model(
  spectra,
  asp = NULL,
  af.profiles = NULL,
  spread = NULL,
  noise.model = NULL,
  samples = NULL,
  markers = NULL
)
```

## Arguments

- spectra:

  Numeric matrix, the fluorophore spectra (fluorophores x detectors). An
  `AF` row is dropped.

- asp:

  Optional AutoSpectral parameter list; its `cytometer` is recorded.

- af.profiles:

  Optional named list of AF spectra matrices (from
  [`get.af.spectra()`](https://drcytometer.github.io/AutoSpectral/reference/get.af.spectra.md)),
  one per unstained sample, or a single matrix.

- spread:

  Optional result of
  [`get.spillover.spread()`](https://drcytometer.github.io/AutoSpectral/reference/get.spillover.spread.md).

- noise.model:

  Optional result of
  [`estimate.noise.model()`](https://drcytometer.github.io/AutoSpectral/reference/estimate.noise.model.md).

- samples:

  Optional per-sample table
  ([`define.sample.table()`](https://drcytometer.github.io/AutoSpectral/reference/define.sample.table.md)).

- markers:

  Optional named character vector, the marker of each fluorophore
  (names), written to the unmixed files' `$PnS` keywords.
  [`run.autospectral()`](https://drcytometer.github.io/AutoSpectral/reference/run.autospectral.md)
  and
  [`prepare.unmixing()`](https://drcytometer.github.io/AutoSpectral/reference/prepare.unmixing.md)
  set it from the control file's `marker` column.

## Value

A list of class `autospectral.model`: `spectra`, `detectors`,
`cytometer`, `fingerprint` (of the spectra), `markers`, `created`,
`version` and one element per part (`af.profiles`, `spread`,
`noise.model`, `af.priors` (per-file AF priors, see
[`set.model.af.priors()`](https://drcytometer.github.io/AutoSpectral/reference/set.model.af.priors.md)),
`af.bend`, `variant.terms`, `settled.spread`, `corrections`; `NULL`
until set) and `samples`.

## See also

[`set.model.part()`](https://drcytometer.github.io/AutoSpectral/reference/set.model.part.md),
[`check.autospectral.model()`](https://drcytometer.github.io/AutoSpectral/reference/check.autospectral.model.md),
[`define.sample.table()`](https://drcytometer.github.io/AutoSpectral/reference/define.sample.table.md),
[`set.model.samples()`](https://drcytometer.github.io/AutoSpectral/reference/set.model.samples.md)
