# Unmix FCS Data

This function performs spectral unmixing on FCS data using various
methods.

**The noise pipeline** (`method = "AutoSpectral"`, `pipeline = "noise"`)
unmixes with the parts held in an `autospectral.model` (see
[`autospectral.model()`](https://drcytometer.github.io/AutoSpectral/reference/autospectral.model.md)):
each cell's own AF spectrum with the positivity-weighted choice and the
noise-aware AF abundance, then noise-weighted unmixing with the
positivity prior
([`unmix.m2pg()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.m2pg.md)),
with the AF shape bend and, on request, the spectral variant terms. In
plain terms: every detector counts according to how noisy it is expected
to be for that cell, and AF is judged without letting real staining be
taken for AF.

How each file is unmixed is decided as Honeychrome decides it:

- cells or beads: `particle`, else the model's sample table
  ([`set.model.samples()`](https://drcytometer.github.io/AutoSpectral/reference/set.model.samples.md)),
  else the file name (a name containing "bead" and not "cells" is a bead
  sample);

- AF profile: `af.profile` (`NA` for no AF), else the sample table, else
  none for bead samples, else the model's only profile. With several
  profiles and none named, the file is `"auto"` and the call stops,
  naming it: the profile is not chosen automatically;

- AF prior: the model's current prior for the file
  ([`set.model.af.priors()`](https://drcytometer.github.io/AutoSpectral/reference/set.model.af.priors.md)),
  fitted from a random subsample of the file when missing or stale (it
  is not kept;
  [`unmix.folder()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.folder.md)
  keeps them), else the prior of the AF profile's unstained sample;

- samples without AF (bead samples, or `af.profile = NA`): M2pg without
  AF, with the negative variances of the noise fit's unstained cells or
  bead negatives;

- data clamped at zero (detected by
  [`estimate.noise.model()`](https://drcytometer.github.io/AutoSpectral/reference/estimate.noise.model.md)):
  the noise fit's weights for clamped data (`noise.weights = "auto"`).

The unmixed file records the method in `UNMIXINGMETHOD` (Honeychrome's
labels), the pipeline in `AUTOSPECTRALPIPELINE` and, for the noise
pipeline, what decided the values in `UNMIXINGSETTINGS` (particle, AF
profile and prior, weights, settled spread, AF shape bend, variant
terms, spectra fingerprint).

Without `model`, a call left on the default pipeline (`"noise"`) falls
back to `"joint"` with a warning; asking for `pipeline = "noise"`
explicitly without a model stops.

## Usage

``` r
unmix.fcs(
  fcs.file,
  spectra = NULL,
  asp,
  flow.control = NULL,
  method = c("AutoSpectral", "OLS", "WLS", "Poisson", "FastPoisson"),
  weighted = FALSE,
  weights = NULL,
  af.spectra = NULL,
  spectra.variants = NULL,
  output.dir = NULL,
  file.suffix = NULL,
  include.raw = FALSE,
  include.imaging = TRUE,
  use.dist0 = TRUE,
  divergence.threshold = 10000,
  divergence.handling = "Balance",
  balance.weight = 0.5,
  speed = c("fast", "medium", "slow"),
  parallel = TRUE,
  threads = if (parallel) 0 else 1,
  verbose = TRUE,
  n.variants = NULL,
  chunk.size = NULL,
  pipeline = c("noise", "joint", "legacy"),
  n.passes = 1L,
  n.af.passes = 1L,
  cell.weight = if (asp$cytometer == "ID7000") TRUE else FALSE,
  noise.floor = 125,
  alpha = 0.5,
  collinear.threshold = 0.5,
  joint.pair.resolution = TRUE,
  refine.af.quantile = 0.5,
  estimate.time = TRUE,
  estimate.sample.events = 5000,
  model = NULL,
  af.profile = NULL,
  particle = NULL,
  prior.lambda = 1,
  af.shape.bend = TRUE,
  use.variants = FALSE,
  noise.weights = c("auto", "noise.model", "clamped"),
  use.corrections = TRUE,
  ...
)
```

## Arguments

- fcs.file:

  A character string specifying the path to the FCS file.

- spectra:

  A matrix containing the spectral data. Fluorophores in rows, detectors
  in columns. Optional with `pipeline = "noise"`, which takes the
  model's spectra; when given, it must be the model's.

- asp:

  The AutoSpectral parameter list. Prepare using
  `get.autospectral.param`.

- flow.control:

  A list containing flow cytometry control parameters, used to check
  voltages against the controls and to name the markers in the written
  file. Optional; default `NULL` skips the voltage check and, with
  `pipeline = "noise"`, names the markers from the model's `markers`
  (the control file's `marker` column, set by
  [`run.autospectral()`](https://drcytometer.github.io/AutoSpectral/reference/run.autospectral.md)
  and
  [`prepare.unmixing()`](https://drcytometer.github.io/AutoSpectral/reference/prepare.unmixing.md)).

- method:

  A character string specifying the unmixing method to use. The default
  as of version 1.0.0 is now `AutoSpectral` to avoid confusion. To use
  AutoSpectral unmixing, you must provide at least `af.spectra` to
  perform autofluorescence extraction (on a per-cell basis). To also
  optimize fluorophore spectra, provide `spectra.variants`. To perform
  other types of unmixing, select from the options: `OLS`, `WLS`,
  `Poisson` or `FastPoisson`. `FastPoisson` requires installation of
  `AutoSpectralRcpp`.

- weighted:

  Logical, whether to use ordinary or weighted least squares unmixing as
  the base algorithm in AutoSpectral legacy pipeline unmixing. Default
  is `FALSE` and will use OLS.

- weights:

  Optional numeric vector of weights (one per fluorescent detector).
  Default is `NULL`, in which case weighting will be done by channel
  means (Poisson variance). Only used for `WLS`.

- af.spectra:

  Spectral signatures of autofluorescences, normalized between 0 and 1,
  with fluorophores in rows and detectors in columns. Prepare using
  `get.af.spectra`. Required for `AutoSpectral` unmixing. Default is
  `NULL` and will thus provoke failure if no spectra are provided and
  `AutoSpectral` is selected.

- spectra.variants:

  Named list (names are fluorophores) carrying matrices of spectral
  signature variations for each fluorophore. Prepare using
  `get.spectral.variants`. Default is `NULL`. Used for AutoSpectral
  unmixing. Required for per-cell fluorophore optimization.

- output.dir:

  A character string specifying the directory to save the unmixed FCS
  file. Default is `NULL`, which will use `./AutoSpectral_unmixed`.

- file.suffix:

  A character string to append to the output file name. Default is
  `NULL`.

- include.raw:

  A logical value indicating whether to include raw expression data in
  the written FCS file. Default is `FALSE` to provide smaller output
  files.

- include.imaging:

  A logical value indicating whether to include imaging parameters in
  the written FCS file. Default is `TRUE`.

- use.dist0:

  Legacy pipeline argument. Logical, controls whether the selection of
  the optimal AF signature for each cell is determined by the
  minimization of potential AF spillover into the fluorophore channels
  (`use.dist0` = `TRUE`) or by which unmixing minimizes the per-cell
  residual (`use.dist0` = `FALSE`). Default is `TRUE`. Used for legacy
  AutoSpectral unmixing.

- divergence.threshold:

  Numeric. Used for `FastPoisson` only. Threshold to trigger reversion
  towards WLS unmixing when Poisson result diverges for a given point.
  To be deprecated.

- divergence.handling:

  String. How to handle divergent cells from Poisson IRLS. Options are
  `NonNeg` (non-negativity will be enforced), `WLS` (revert to WLS
  initial unmix) or `Balance` (WLS and NonNeg will be averaged). Default
  is `Balance`. To be deprecated.

- balance.weight:

  Numeric. Weighting to average non-convergent cells. Used for `Balance`
  option under `divergence.handling`. Default is `0.5`. To be
  deprecated.

- speed:

  Selector for the precision-speed trade-off in AutoSpectral per-cell
  fluorophore optimization. Options are `fast`, `medium` and `slow`,
  with the default being `fast`. As of version 1.0.0, the backend for
  how this works has changed. Spectral variants and AF signatures are
  now pre-screened per cell to identify likely candidates, so brute
  force testing of all variants is no longer required. So, `speed`
  controls the number of variants to be tested per cell, with `fast`
  testing a single variant, `medium` testing 3 variants, and `slow`
  testing 10 variants. While this is now implemented in pure R in
  `AutoSpectral`, installation of `AutoSpectralRcpp` is strongly
  encouraged for faster processing.

- parallel:

  Logical, default is `TRUE`, which enables parallel processing for
  per-cell unmixing methods.

- threads:

  Numeric, defaults to a single thread for sequential processing
  (`parallel=FALSE`) or all available cores if `parallel=TRUE`.

- verbose:

  Logical, controls messaging. Default is `TRUE`. Set to `FALSE` to have
  it shut up.

- n.variants:

  Numeric, used for legacy AutoSpectral pipeline unmixing. Number of
  variants to test per cell. Allows explicit control over the number
  used, as opposed to `speed`, which selects from pre-defined choices.
  Providing a numeric value to `n.variants` will override `speed`,
  allowing up to `n.variants` (or the max available) variants to be
  tested. The default is `NULL`, in which case `n.variants` will be
  ignored.

- chunk.size:

  Numeric, number of events to use per chunk of unmixing. Used to manage
  memory when processing large FCS files: each chunk is unmixed and
  written to the output file before the next is read, so memory use
  follows the chunk, not the file. Default `NULL`: 250,000 events for
  `pipeline = "noise"` (about 1.3 GB for 47 fluorophores on 64
  detectors), otherwise `2e6`. The result does not depend on the chunk
  size, except for a noise-pipeline cell file without an AF prior, whose
  AF-choice weights come from each chunk.

- pipeline:

  Character, one of `"noise"` (default), `"joint"` or `"legacy"`.
  `"noise"` is the noise-model unmixing described above and needs
  `model`; without one, a call left on the default falls back to
  `"joint"` with a warning. `"joint"` uses the covariance-weighted joint
  per-cell pipeline of AutoSpectral 1.6.0 to 1.9.x; `"legacy"`
  reproduces the behaviour of AutoSpectral prior to version 1.6.0; both
  are passed to `unmix.autospectral.rcpp()`.

- n.passes:

  Integer, default `1L`. Number of joint optimisation passes per cell.
  Only used when `pipeline = "joint"`. Set higher for some improvement
  in unmixing with high spillover datasets.

- n.af.passes:

  Integer, default `1L`. Number of autofluorescence extraction passes
  per cell. Only used when `pipeline = "joint"`. Passed to
  `unmix.autospectral.rcpp()`.

- cell.weight:

  Logical, default `FALSE`. Applies per-cell detector weighting to the
  joint unmixing solve. Only used when `pipeline = "joint"`. Passed to
  `unmix.autospectral.rcpp()`.

- noise.floor:

  Numeric, default `125`. Lower clamp on the denominator of the per-cell
  detector weights when `cell.weight = TRUE` and `pipeline = "joint"`
  (passed to `unmix.autospectral.rcpp()`), and on the IRLS weight
  denominator when `method = "FastPoisson"` (passed to
  [`AutoSpectralRcpp::unmix.poisson.fast()`](https://rdrr.io/pkg/AutoSpectralRcpp/man/unmix.poisson.fast.html)).

- alpha:

  Numeric, default `0.5`. Weighting for balancing residual and
  covariance spillover minimization. Only used when
  `pipeline = "joint"`. Passed to `unmix.autospectral.rcpp()`.

- collinear.threshold:

  Numeric, default `0.5`. Cosine similarity value to trigger conflict
  assessment for collinear fluorophore variants. Only used when
  `pipeline = "joint"`. Passed to `unmix.autospectral.rcpp()`.

- joint.pair.resolution:

  Logical, default `TRUE`. Whether to perform conflict-resolution for
  collinear fluorophore pairs. Only used when `pipeline = "joint"`.
  Passed to `unmix.autospectral.rcpp()`.

- refine.af.quantile:

  Numeric, default `0.5`. Fraction of cells taken forward for additional
  AF passes (see `n.af.passes`). Only used when `pipeline = "joint"`.
  Passed to `unmix.autospectral.rcpp()`.

- estimate.time:

  Logical, default `TRUE`. Before unmixing the first chunk, times a
  small probe drawn from that chunk's already-loaded data and messages a
  rough total-time estimate. Only runs for methods slow enough to
  warrant it (`Poisson`, `FastPoisson`, or `AutoSpectral` with
  `spectra.variants` supplied), and only when the file is bigger than
  `estimate.sample.events`; a no-op otherwise. Requires `verbose = TRUE`
  to have any effect, since the estimate is only printed. See
  [`?estimate.unmix.time`](https://drcytometer.github.io/AutoSpectral/reference/estimate.unmix.time.md)
  for the same check usable standalone, ahead of a run.

- estimate.sample.events:

  Numeric, default `5000`. Number of events used for the `estimate.time`
  probe. Only relevant when `estimate.time = TRUE` and the method
  qualifies; see `estimate.time`.

- model:

  An `autospectral.model` (see
  [`autospectral.model()`](https://drcytometer.github.io/AutoSpectral/reference/autospectral.model.md))
  holding at least the noise model and the spillover spread, and the AF
  profiles for AF. Required by `pipeline = "noise"`; not used otherwise.

- af.profile:

  Character, `pipeline = "noise"` only: the AF profile the file is
  unmixed with, several combined into one library (separated by `";"`),
  or `NA` for no AF. Default `NULL`: from the model (see above).

- particle:

  `"cells"` or `"beads"`, `pipeline = "noise"` only. Default `NULL`:
  from the model's sample table or the file name.

- prior.lambda:

  Numeric, `pipeline = "noise"` only: strength of the positivity prior.
  Default `1`; `0` gives plain noise-weighted least squares.

- af.shape.bend:

  Logical, `pipeline = "noise"` only: use the model's AF shape bend on
  high-AF events. Default `TRUE`; no effect without a bend in the model.

- use.variants:

  Logical, `pipeline = "noise"` only: use the model's spectral variant
  terms
  ([`set.model.variant.terms()`](https://drcytometer.github.io/AutoSpectral/reference/set.model.variant.terms.md)).
  Default `FALSE`. With `TRUE`, they are used for each file the model
  has current terms for and whose AF is fixed before the fluorophores
  are fitted; files without them (no terms learnt, data clamped at zero)
  are unmixed without them, silently. The discrete variants of
  `spectra.variants` are for `"joint"` and `"legacy"`.

- noise.weights:

  `pipeline = "noise"` only: `"auto"` (default) uses the weights for
  clamped data when the noise fit found the data clamped at zero and the
  noise model otherwise; `"noise.model"` or `"clamped"` choose.

- use.corrections:

  Logical, `pipeline = "noise"` only: when the model holds spectral
  corrections
  ([`set.model.corrections()`](https://drcytometer.github.io/AutoSpectral/reference/set.model.corrections.md))
  for the file's correction group, unmix it with the group's active
  corrected rows in place of the base rows. Default `TRUE`.

- ...:

  Ignored. Used to catch deprecated arguments.

## Value

Invisibly, the path of the unmixed FCS file written.
