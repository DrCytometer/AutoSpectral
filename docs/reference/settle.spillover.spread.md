# Settle the Spillover Spread on the Controls

Measures the spillover spread again on the single-stained controls as
the noise-model unmixing
([`unmix.m2pg()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.m2pg.md))
unmixes them, and repeats until the measurement stops changing.

In plain terms: the first-pass spread
([`get.spillover.spread()`](https://drcytometer.github.io/AutoSpectral/reference/get.spillover.spread.md))
is measured on a plain least-squares fit of each control, before any
per-cell AF or noise weighting. M2pg unmixes differently: it takes out
each cell's own AF and weighs the detectors by their noise, which leaves
narrower negatives beside most dyes. The spread also feeds back into
M2pg (it sets how wide each negative is for the AF choice and the pull
towards zero), so a spread read from M2pg's output changes that output
when it is used. This function unmixes every control with M2pg, measures
how much each dye widens every other fluorophore, puts that measurement
in use, and measures again, until what is read matches what was used.
The settled spread gives narrower negatives in cell samples, which makes
small unmixing errors easier to see.

The maths. Round n unmixes each control with the spread of round n - 1
(round 1 with the first-pass spread). Each control file is read in the
event gating (`gating`), without saturated events, and at most 80,000 of
its events are kept (the same ones every round). For a control of dye f,
the events bright for f (own abundance above 2% of its 99th percentile,
at most 20,000, picked by a fixed random order) are cut into 20 quantile
bins of that abundance x. Per bin and target fluorophore g, the variance
is the squared normalised MAD; the line v_g = a_g + b_g x is fitted
through the bins by non-negative least squares, each bin weighted by the
inverse of its variance so dim and bright bins count alike. b_g is the
spread of f into g. The rounds stop when the median relative change of
the fitted rows falls below `settled`, or after `max.rounds`. A row that
moves against its previous direction in more than half of its targets
(`half.step = "reversing"`) goes half of the way from then on, which
brings a row swinging between two values to rest in the middle.

Cell controls are unmixed with AF: the AF profile extracted from the
control's universal negative (extracted with
[`get.af.spectra()`](https://drcytometer.github.io/AutoSpectral/reference/get.af.spectra.md)
when the model has none and `extract.af` is `TRUE`), else the model's
only AF profile, each with the control's AF prior fitted once under the
first-pass spread. Bead controls are unmixed without AF, as bead samples
are, with the round's spread as their spread.

## Usage

``` r
settle.spillover.spread(
  model,
  control.dir,
  control.def.file,
  asp,
  max.rounds = .SETTLE.MAX.ROUNDS,
  settled = .SETTLE.CHANGE,
  half.step = c("reversing", "never", "always"),
  extract.af = TRUE,
  prior.lambda = 1,
  max.events = .SETTLE.MAX.EVENTS,
  seed = .SETTLE.SEED,
  use.rcpp = FALSE,
  threads = NULL,
  gating = "automated",
  singlet.quantiles = .GATING.SINGLET.QUANTILES,
  remove.doublets = TRUE,
  verbose = TRUE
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

- max.rounds:

  Integer, most rounds. Default `8`.

- settled:

  Numeric, median relative change of the rows below which the spread
  counts as settled. Default `0.01`.

- half.step:

  `"reversing"` (default), `"never"` or `"always"` (every row goes half
  of the way every round).

- extract.af:

  Logical, extract AF profiles for a cell control's universal negative
  when the model has none. Default `TRUE`.

- prior.lambda:

  Numeric, the positivity prior of
  [`unmix.m2pg()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.m2pg.md).
  Default `1`.

- max.events:

  Integer, bright events per control. Default `20000`; 4 times as many
  events are kept from each file.

- seed:

  Integer, seed of each control's events. Default `0`.

- use.rcpp, threads:

  As in
  [`unmix.m2pg()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.m2pg.md).

- gating, singlet.quantiles, remove.doublets:

  Which events of each control are read, as in
  [`learn.variant.terms()`](https://drcytometer.github.io/AutoSpectral/reference/learn.variant.terms.md).
  Default `"automated"`, the cleaning
  [`get.spectra.automated()`](https://drcytometer.github.io/AutoSpectral/reference/get.spectra.automated.md)
  applies.

- verbose:

  Logical. Default `TRUE`.

## Value

A list of class `autospectral.settled.spread`: `spread` (source x
target), `first.pass` (the matrix the rounds started from), `settled`
(logical), `rounds` (data frame: `round`, `rows`, `half.stepped`,
`change.q50`, `change.q95`, `seconds`), `controls` (data frame:
`fluorophore`, `file`, `particle`, `af.profile`, `rule`, `events`),
`extracted` (named list of AF profiles extracted on the way, to be added
to the model;
[`set.model.settled.spread()`](https://drcytometer.github.io/AutoSpectral/reference/set.model.settled.spread.md)
does this), `gating` (a description of the event gating), `inputs` and
`controls.fingerprint`, with a `built.from` record. `NULL` with a
warning when no control could be fitted.

## See also

[`set.model.settled.spread()`](https://drcytometer.github.io/AutoSpectral/reference/set.model.settled.spread.md),
[`get.spillover.spread()`](https://drcytometer.github.io/AutoSpectral/reference/get.spillover.spread.md),
[`unmix.m2pg()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.m2pg.md)
