# Prepare an AutoSpectral Model for Noise-Model Unmixing

Builds, in one call, everything
[`unmix.fcs()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.fcs.md)
and
[`unmix.folder()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.folder.md)
need for `pipeline = "noise"`, from the single-stained controls and the
unstained samples, and saves the model after every step. A second call
with the same output folder reuses every step whose inputs have not
changed, so an interrupted preparation carries on where it stopped.

In plain terms, the steps are, in order:

1.  **AF profiles**: the autofluorescence spectra of each unstained cell
    sample (the control file's `AF` row, its unstained cell negatives,
    and any `unstained.samples` given, such as the unstained sample of
    each tissue), each with its negative envelope
    ([`get.af.spectra()`](https://drcytometer.github.io/AutoSpectral/reference/get.af.spectra.md)).

2.  **Spillover spread** and the unmixed positivity thresholds
    ([`get.spillover.spread()`](https://drcytometer.github.io/AutoSpectral/reference/get.spillover.spread.md)).

3.  **Noise model**: how noisy each detector is at each brightness
    ([`estimate.noise.model()`](https://drcytometer.github.io/AutoSpectral/reference/estimate.noise.model.md)).

4.  **Spectral variant terms**: how each dye's spectrum varies from cell
    to cell in bright cells
    ([`set.model.variant.terms()`](https://drcytometer.github.io/AutoSpectral/reference/set.model.variant.terms.md));
    with `variants = TRUE`, the default. The unmixing uses them only
    with `use.variants = TRUE`.

5.  **Settled spread**: the spread measured again on the controls as the
    noise-model unmixing itself unmixes them
    ([`set.model.settled.spread()`](https://drcytometer.github.io/AutoSpectral/reference/set.model.settled.spread.md)).

6.  **AF shape bend** of each AF profile, learnt under the settled
    spread
    ([`set.model.af.bend()`](https://drcytometer.github.io/AutoSpectral/reference/set.model.af.bend.md));
    with `af.shape.bend = TRUE`, the default.

The output folder holds the model (`autospectral_model.rds`), the stage
table (`stages.csv`, see
[`read.run.status()`](https://drcytometer.github.io/AutoSpectral/reference/read.run.status.md)),
and the figures and tables the steps write (AF spectra, spread heatmap,
`spillover_spread.rds`, `noise_model.rds`): every output folder of `asp`
given as a relative path is placed inside `output.dir`.

A step is reused when the stage table has a finished row for it with the
same fingerprint, and the model still holds its result. A fingerprint
covers what the step is built from: the spectra, the control file's
text, the names, sizes and modification times of the control files (and
of the unstained samples), the step's settings, the cytometer's ceiling,
the package version, and the fingerprints of the steps it depends on. So
a changed control file re-runs the spread and everything after it, while
a new unstained sample adds its AF profile and re-runs only the steps
that use AF profiles.

## Usage

``` r
prepare.unmixing(
  control.dir,
  control.def.file,
  asp,
  spectra,
  unstained.samples = NULL,
  variants = TRUE,
  af.shape.bend = TRUE,
  output.dir = "AutoSpectral_model",
  figures = TRUE,
  af.args = list(),
  spread.args = list(),
  noise.args = list(),
  terms.args = list(),
  settle.args = list(),
  refit = FALSE,
  threads = NULL,
  verbose = TRUE
)
```

## Arguments

- control.dir:

  Character, folder of the single-stained control FCS files.

- control.def.file:

  Character, the control definition CSV.

- asp:

  The AutoSpectral parameter list.

- spectra:

  Numeric matrix, the fluorophore spectra (fluorophores x detectors). An
  `AF` row is dropped.

- unstained.samples:

  Optional named character vector of unstained cell FCS files outside
  the control file, one AF profile each, named by profile (for example
  `c( Lung = "AF samples/Lung unstained.fcs" )`), or the path of a CSV
  with columns `af.profile` and `file` (as saved by the AutoSpectral
  app). A file that is also in the control file takes the name given
  here.

- variants:

  Logical, learn the spectral variant terms. Default `TRUE`.

- af.shape.bend:

  Logical, learn the AF shape bends. Default `TRUE`.

- output.dir:

  Character, the folder of the model, the stage table and the steps'
  outputs. Default `"AutoSpectral_model"`.

- figures:

  Logical, draw the steps' figures. Default `TRUE`.

- af.args, spread.args, noise.args, terms.args, settle.args:

  Named lists of further arguments to
  [`get.af.spectra()`](https://drcytometer.github.io/AutoSpectral/reference/get.af.spectra.md),
  [`get.spillover.spread()`](https://drcytometer.github.io/AutoSpectral/reference/get.spillover.spread.md),
  [`estimate.noise.model()`](https://drcytometer.github.io/AutoSpectral/reference/estimate.noise.model.md),
  [`learn.variant.terms()`](https://drcytometer.github.io/AutoSpectral/reference/learn.variant.terms.md)
  and
  [`settle.spillover.spread()`](https://drcytometer.github.io/AutoSpectral/reference/settle.spillover.spread.md).
  They are part of the steps' fingerprints. The spread, variant terms
  and settled spread read the controls in the event gating the spectra
  were isolated with: `gating = "automated"` (the default,
  [`get.spectra.automated()`](https://drcytometer.github.io/AutoSpectral/reference/get.spectra.automated.md)'s
  cleaning, with its `singlet.quantiles` and `remove.doublets`) or a
  `flow.control` from
  [`define.flow.control()`](https://drcytometer.github.io/AutoSpectral/reference/define.flow.control.md),
  given in `spread.args`, `terms.args` and `settle.args`.

- refit:

  `FALSE` (default), `TRUE` (build every step again), or the names of
  steps to build again (`"af.profiles"`, `"spread"`, `"noise.model"`,
  `"variant.terms"`, `"settled.spread"`, `"af.bend"`); the steps after
  the first one named are built again too.

- threads:

  Integer, threads of the steps that use them. Default
  `asp$worker.process.n`.

- verbose:

  Logical. Default `TRUE`.

## Value

The `autospectral.model`, also saved as `autospectral_model.rds` in
`output.dir`. Add the per-sample table with
[`set.model.samples()`](https://drcytometer.github.io/AutoSpectral/reference/set.model.samples.md)
before unmixing samples that need different AF profiles, or use
[`run.autospectral()`](https://drcytometer.github.io/AutoSpectral/reference/run.autospectral.md),
which does both.

## See also

[`run.autospectral()`](https://drcytometer.github.io/AutoSpectral/reference/run.autospectral.md),
[`read.run.status()`](https://drcytometer.github.io/AutoSpectral/reference/read.run.status.md),
[`autospectral.model()`](https://drcytometer.github.io/AutoSpectral/reference/autospectral.model.md)
