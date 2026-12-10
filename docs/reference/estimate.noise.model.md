# Estimate Detector Noise Model

Fits the per-detector noise model \$\$Var(y_d) = \sigma\_{0,d}^2 + \mu_d
/ \kappa_d\$\$ used by
[`unmix.gls()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.gls.md)
and
[`unmix.af.gls()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.af.gls.md)
from the single-stained controls, and checks it on held-out events.

Run it after
[`get.spillover.spread()`](https://drcytometer.github.io/AutoSpectral/reference/get.spillover.spread.md)
(or
[`get.spectral.variants()`](https://drcytometer.github.io/AutoSpectral/reference/get.spectral.variants.md)),
which supplies the unmixed positivity thresholds. The steps:

1.  **Event selection.** Every file is read in full and its scatter core
    and singlets kept (`selection = "auto"`): a robust ellipse around
    the densest FSC-A x SSC-A mode, then an FSC-A/FSC-H singlet band.
    Doublets and off-core particles add variance that grows with signal,
    which the fit would otherwise read as shot noise.

2.  **Unstained cells** are split into training and held-out halves;
    their design is the leading right singular vectors of the training
    events. With `unstained.sample = NULL` the control file's `AF` row
    is used; without one, or with `"auto"`, the candidates are every
    unstained cell sample of the control file (the `AF` row, the cell
    controls' universal negatives and `Negative` rows of type `cells`)
    and the one with the lowest mean raw signal (summed over the
    detectors, on its selected events) is used. When the control file
    has no unstained cell sample at all, the model is fitted from the
    bead controls alone: the bead negatives take the unstained cells'
    place, cell controls are left out, and the model has one class
    (`"beads"`), which cells use too.

3.  **Bead negatives** anchor sigma0 on beads: unstained bead samples
    (`Negative` rows of type `beads`), the bead controls' universal
    negatives, else unstained beads found inside the bead controls.

4.  **Single-stain controls** are split 70/30. Positives are unsaturated
    events above the 99.5th percentile of the control's negative in its
    peak detector. Spectral variants are rediscovered on the training
    split only
    ([`get.fluor.variants()`](https://drcytometer.github.io/AutoSpectral/reference/get.fluor.variants.md)),
    so the held-out events stay independent of the design. A control's
    design is its reference spectrum, its mean variant delta, its
    variant basis
    ([`build.variant.basis()`](https://drcytometer.github.io/AutoSpectral/reference/build.variant.basis.md))
    and, for cell controls, the AF rows of its negative; a bead control
    carries its negative's mean as an offset.

5.  **Joint fit.** Each group's events are projected onto its design and
    binned on its own abundance; the binned residual variances of every
    group and detector are fitted together by non-negative least squares
    through the mixing matrix \\(I - H) \circ (I - H)\\, which accounts
    for each detector's residual carrying the variance of the others.
    sigma0 is clamped above at the lowest variance a bin shows and below
    at `floor.frac` of its median; a detector without shot-noise
    information takes the median kappa. Each is flagged.

6.  **Calibration** on the held-out events: observed / predicted
    residual variance per detector and intensity tranche (1 when the
    model is right; the share inside 0.8-1.25 is reported, 80% or more
    is good), and the share of events per source whose GLS chi-square
    has p \< 0.001.

7.  **Clamped data.** When no detector has 1% or more of its negative
    values at or below zero, the data were clamped at zero by the export
    and their noise is truncated there. The model is still fitted;
    `clamped.weights` then holds the weights recommended in its place:
    Poisson weights with a floor of `clamp.floor.pe` photoelectrons
    (`"poisson"`) or flat weights (`"flat"`), scaled to the held-out
    unstained cells.

8.  **Negatives without AF.** The variance of each fluorophore in the
    held-out unstained cells and in the held-out bead negatives, unmixed
    by OLS (squared normalised MAD): the negative's spread for the
    positivity prior of samples unmixed without AF. Up to `n.negatives`
    of those events are kept, so the variances can be read again under
    corrected spectra.

One sigma0 per particle class (cells and beads, kappa shared) is fitted
by default (`sigma0.by.class = TRUE`; a single class when only one is
present). Estimator options, off by default and intended for validation:
`bead.af.rows` (bead negatives and bead controls take AF rows of the
bead negative instead of its mean), `laser.split` (one design row per
laser), `per.control.quadratic` (one `c_g mu^2` per control, absorbing
control-specific spread; used in calibration, not for unmixing) and
`sigma0.fallback = "laser"` (a clamped detector takes the median sigma0
of its laser's unflagged detectors instead of the clamp).

Simplifications: the automatic choice of the unstained cell sample reads
every candidate file; bead negatives are chosen automatically; lasers
come from the cytometer database only, and the laser options are skipped
when any detector's laser is unknown; bead controls without a
universal-negative file rediscover their variants against their internal
negative events; a fit from bead controls alone scales the clamped-data
and flat weights to the held-out events of its largest bead negative.

## Usage

``` r
estimate.noise.model(
  control.dir,
  control.def.file,
  asp,
  spectra,
  spectral.variants = NULL,
  unstained.sample = NULL,
  output.dir = NULL,
  save = TRUE,
  selection = c("auto", "none"),
  unstained.train.frac = 0.5,
  control.train.frac = 0.7,
  max.unstained = 200000L,
  max.test.unstained = 20000L,
  max.control.events = 100000L,
  max.test.control = 5000L,
  max.fit.events = 6000L,
  max.cal.events = 2000L,
  n.af.rows = 4L,
  basis.var.explained = 0.95,
  basis.max.rank = 5L,
  bead.factor = 10,
  n.bins = 20L,
  min.bin.events = 50L,
  fit.quadratic = FALSE,
  n.irls = 2L,
  n.restandardise = 2L,
  floor.frac = 0.01,
  bound.sds = 1,
  bead.af.rows = 0L,
  laser.split = FALSE,
  laser.split.min = 0.01,
  per.control.quadratic = FALSE,
  sigma0.by.class = TRUE,
  sigma0.fallback = c("floor", "laser"),
  clamp.mode = c("auto", "off"),
  clamp.weights = c("poisson", "flat"),
  clamp.floor.pe = 10,
  n.negatives = 5000L,
  n.cells = 10000L,
  som.dim = 5L,
  k.neighbors = 3L,
  sim.threshold = 0.985,
  sim.threshold.floor = 0.9,
  af.collinear.threshold = 0.95,
  seed = asp$bird.seed,
  parallel = TRUE,
  threads = NULL,
  verbose = TRUE,
  return.groups = FALSE,
  extra.groups = NULL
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

  Numeric matrix, reference spectra (fluorophores x detectors). An `AF`
  row is ignored.

- spectral.variants:

  List returned by
  [`get.spillover.spread()`](https://drcytometer.github.io/AutoSpectral/reference/get.spillover.spread.md)
  or
  [`get.spectral.variants()`](https://drcytometer.github.io/AutoSpectral/reference/get.spectral.variants.md);
  its `thresholds` (unmixed positivity thresholds of the unstained
  cells) are used for variant discovery on the cell controls. May be
  `NULL` for a fit from bead controls alone.

- unstained.sample:

  `NULL` (default): the control file's `AF` row, else the automatic
  choice. `"auto"`: the unstained cell sample with the lowest mean raw
  signal among the control file's unstained cell samples. One or more
  file paths: the automatic choice among those.

- output.dir:

  Folder for `noise_model.rds`. Default `asp$variant.dir`.

- save:

  Logical, save the result as `noise_model.rds`. Default `TRUE`.

- selection:

  `"auto"` (default): scatter core and singlets of every file. `"none"`:
  every event.

- unstained.train.frac, control.train.frac:

  Numeric, training share of the unstained cells (default `0.5`) and of
  each control and bead negative (default `0.7`).

- max.unstained, max.test.unstained:

  Integers, unstained events read (default `200000`) and held out at
  most (default `20000`).

- max.control.events, max.test.control:

  Integers, control events read (default `100000`) and held-out
  positives kept (default `5000`).

- max.fit.events, max.cal.events:

  Integers, events per control and bead negative in the fit (default
  `6000`; four times that for the unstained cells) and in the
  calibration (default `2000`; twice for the unstained).

- n.af.rows:

  Integer, AF design rows of a cell negative. Default `4`.

- basis.var.explained, basis.max.rank:

  Variant basis: variance explained (default `0.95`) and maximum rank
  (default `5`).

- bead.factor:

  Numeric, minimum ratio between the positives and an internal bead
  negative. Default `10`.

- n.bins, min.bin.events, fit.quadratic, n.irls, n.restandardise,
  floor.frac, bound.sds:

  Estimator settings: quantile bins per group (default `20`), fewest
  events per bin (`50`), a per-detector `c mu^2` term (`FALSE`), IRLS
  passes (`2`), restandardisation rounds (`2`), lower clamp on sigma0^2
  as a fraction of its median (`0.01`) and sampling SDs added to its
  upper clamp (`1`).

- bead.af.rows:

  Integer, AF rows of a bead negative (`0` = off; `3` when on).

- laser.split:

  Logical, one design row per laser. Default `FALSE`.

- laser.split.min:

  Numeric, the part on a laser and the rest must each reach this
  fraction of the spectrum's peak. Default `0.01`.

- per.control.quadratic:

  Logical option. Default `FALSE`.

- sigma0.by.class:

  Logical, one sigma0 per particle class. Default `TRUE`.

- sigma0.fallback:

  `"floor"` (default) or `"laser"`.

- clamp.mode:

  `"auto"` (default) detects clamped data; `"off"` skips the check.

- clamp.weights:

  `"poisson"` (default) or `"flat"`.

- clamp.floor.pe:

  Numeric, floor of the Poisson weights in photoelectrons. Default `10`.

- n.negatives:

  Integer, held-out negative events kept per class for the variances
  without AF under other spectra. Default `5000`.

- n.cells, som.dim, k.neighbors, sim.threshold, sim.threshold.floor,
  af.collinear.threshold:

  Variant discovery settings passed to
  [`get.fluor.variants()`](https://drcytometer.github.io/AutoSpectral/reference/get.fluor.variants.md).
  Defaults `10000`, `5`, `3`, `0.985`, `0.90`, `0.95`.

- seed:

  Integer seed of the splits and subsamples. Default `asp$bird.seed`.

- parallel, threads:

  Threading of the variant SOMs. Defaults `TRUE`, `NULL`.

- verbose:

  Logical. Default `TRUE`.

- return.groups:

  Logical, default `FALSE`. Used by
  [`estimate.noise.model.multi()`](https://drcytometer.github.io/AutoSpectral/reference/estimate.noise.model.multi.md):
  return this folder's fit and calibration groups (and its bead
  negatives) instead of fitting a model.

- extra.groups:

  `NULL` (default), or the groups of other particle folders, built by
  [`estimate.noise.model.multi()`](https://drcytometer.github.io/AutoSpectral/reference/estimate.noise.model.multi.md),
  to fit jointly with this folder's. Leave `NULL` when calling directly.

## Value

A list. For
[`unmix.gls()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.gls.md)
and
[`unmix.af.gls()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.af.gls.md):

- `read.var`:

  Named numeric vector, sigma0^2 per detector (the cells' sigma0 when
  fitted per class).

- `counts.per.unit`:

  Named numeric vector, kappa per detector.

- `kappa.pooled`:

  Median kappa.

and in addition: `sigma0.sq` and `g` (= 1 / kappa), `c`, `flags` (bit
mask per detector: 1 sigma0 clamped high, 2 raised to the floor, 4 kappa
pooled, 8 sigma0 from the same laser) and `flag.text`, `classes`,
`sigma0.sq.by.class`, `flags.by.class` and `by.class` (a complete
`read.var` / `counts.per.unit` list per class, with `sigma0.by.class`),
`group.c`, `fit.table` (per group, bin and detector: observed and
predicted residual variance), `groups`, `calibration` (from held-out
events: `in.band`, `in.band.controls`, the tranche tables and one row
per source), `clamped`, `negative.share`, `flat.phi`, `clamped.weights`
(`kind`, `floor`, `scale` and a `noise.model` list usable in place of
this one), `selection` (event counts per file), `sources`, `unstained`
(`NA` for a fit from bead controls alone), `unstained.levels` (mean raw
signal of each candidate, when chosen automatically), `beads.only`,
`cell.null.var` and `bead.null.var` (named per fluorophore: the OLS
variance of the held-out unstained cells and bead negatives; the beads'
for both in a fit from bead controls alone; `bead.null.var` is `NULL`
without bead negatives), `cell.negatives` and `bead.negatives` (the kept
held-out events), `null.spectra` (the spectra those variances were read
with), `notes` and `settings`. It carries a `built.from` attribute
(fingerprints of the spectra, control file and settings) for
[`set.model.part()`](https://drcytometer.github.io/AutoSpectral/reference/set.model.part.md).
