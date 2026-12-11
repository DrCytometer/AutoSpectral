# Get Spillover Spread

Measures the spillover spread of every single-stained control and the
unmixed positivity thresholds of the unstained cells, without looking
for spectral variants. These are the first step the noise-model unmixing
needs
([`estimate.noise.model()`](https://drcytometer.github.io/AutoSpectral/reference/estimate.noise.model.md)
reads the thresholds; the spread sets how wide a negative is beside a
bright dye), and they are the same numbers
[`get.spectral.variants()`](https://drcytometer.github.io/AutoSpectral/reference/get.spectral.variants.md)
reports, measured the same way, so the spread no longer depends on
whether variants are wanted.

In plain terms: a bright dye adds noise to the fluorophores whose
spectra overlap it, so their negatives get wider beside it. For each
control the function measures, for every other fluorophore, how much
variance the dye adds per unit of its own brightness. The thresholds are
the 99.5th (and 0.5th) percentiles of each fluorophore in the unstained
cells unmixed with per-cell AF.

The maths (Residual Model, Cai et al. 2026): each control's positive
events are background-corrected by scatter-matched neighbours in their
universal negative, fitted by a low-rank design (AF principal components
and the dye's own row), and the residual is projected through the
panel's unmixing matrix. For each target k the variance of that
projection is fitted as \\a_k + b_k x\\ in the dye's abundance x from
squared normalised MADs over 20 quantile bins (`"binned.mad"`); \\b_k\\
is the spillover spread. Rows from fewer than `spread.min.events` events
are filled from the hotspot matrix when enough trusted rows exist to
calibrate it.

## Usage

``` r
get.spillover.spread(
  control.dir,
  control.def.file,
  asp,
  spectra,
  figures = TRUE,
  output.dir = NULL,
  save = TRUE,
  parallel = TRUE,
  threads = NULL,
  verbose = TRUE,
  n.cells = 10000L,
  k.neighbors = 3L,
  af.collinear.threshold = 0.95,
  spread.min.events = 50L,
  spread.hotspot.fallback = TRUE,
  spread.hotspot.min.pairs = 20,
  spread.estimator = c("binned.mad", "huber.squared"),
  spread.n.bins = 20L,
  spread.min.bin.events = 20L,
  huber.k = 1.345,
  huber.max.iter = 100L,
  use.unmixed = TRUE,
  unstained.sample = NULL,
  gating = "automated",
  singlet.quantiles = .GATING.SINGLET.QUANTILES,
  remove.doublets = TRUE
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

- figures:

  Logical, save the spread heatmap. Default `TRUE`.

- output.dir:

  Folder for `spillover_spread.rds`. Default `asp$variant.dir`.

- save:

  Logical, save the result. Default `TRUE`.

- parallel, threads:

  Threading of the AF extraction and unmixing of the unstained cells.
  Defaults `TRUE`, `NULL`.

- verbose:

  Logical. Default `TRUE`.

- n.cells:

  Integer, the brightest `2 * n.cells` positive events of a control are
  used. Default `10000`.

- k.neighbors:

  Integer, scatter-matched negatives per event. Default `3`.

- af.collinear.threshold:

  Numeric, cosine to an AF principal direction above which a cell
  control is fitted without the AF rows. Default `0.95`.

- spread.min.events, spread.hotspot.fallback, spread.hotspot.min.pairs:

  Trusted rows and the hotspot fallback, as in
  [`get.spectral.variants()`](https://drcytometer.github.io/AutoSpectral/reference/get.spectral.variants.md).

- spread.estimator, spread.n.bins, spread.min.bin.events, huber.k,
  huber.max.iter:

  The Residual Model line, as in
  [`get.fluor.variants()`](https://drcytometer.github.io/AutoSpectral/reference/get.fluor.variants.md).

- use.unmixed:

  Logical, default `TRUE`. With `FALSE` no unmixed thresholds or spread
  are measured (panels of collinear fluorophores).

- unstained.sample:

  Optional path to the unstained cell FCS file, used when the control
  file has no `AF` row.

- gating, singlet.quantiles, remove.doublets:

  Which events of each control, universal negative and unstained file
  are read, as in
  [`learn.variant.terms()`](https://drcytometer.github.io/AutoSpectral/reference/learn.variant.terms.md):
  `"automated"` (default), the cleaning
  [`get.spectra.automated()`](https://drcytometer.github.io/AutoSpectral/reference/get.spectra.automated.md)
  applies to the controls; a `flow.control` from
  [`define.flow.control()`](https://drcytometer.github.io/AutoSpectral/reference/define.flow.control.md);
  or `"none"`, every event. The AF spectra of the unstained cells are
  extracted from the whole file, as
  [`get.af.spectra()`](https://drcytometer.github.io/AutoSpectral/reference/get.af.spectra.md)
  does.

## Value

A list: `thresholds` and `neg.thresholds` (named per fluorophore, as in
[`get.spectral.variants()`](https://drcytometer.github.io/AutoSpectral/reference/get.spectral.variants.md)),
`raw.thresholds` (99.5th percentile of the unstained cells per
detector), `spillover.spread` and `spillover.spread.intercept` (source x
target; see
[`get.spectral.variants()`](https://drcytometer.github.io/AutoSpectral/reference/get.spectral.variants.md)),
`unstained` (the unstained file) and `gating` (a description of the
event gating). It carries a `built.from` attribute (fingerprints of the
spectra, the control file and the settings) so that
[`set.model.part()`](https://drcytometer.github.io/AutoSpectral/reference/set.model.part.md)
can check it belongs with the other parts of an `autospectral.model`.

## References

Cai X et al. (2026). Residual Model for unmixed spread prediction in
spectral flow cytometry. *bioRxiv* 2026.01.27.701929.
