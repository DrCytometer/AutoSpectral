# Learn the Spectral Variant Terms of the Noise Model

Learns, for each fluorophore, how its spectrum varies from cell to cell
beyond detector noise, from its single-stained control, so that
`unmix.m2pg( use.variants = TRUE )` can allow for it.

In plain terms: in cells that are bright for a dye, small cell-to-cell
differences in that dye's spectrum are reported as signal in other
fluorophores, so the negatives of those fluorophores get wider beside
the dye. Each dye's term describes how its spectrum varies. M2pg is then
told that, in an event bright for the dye, the dye's spectrum may differ
along the term's shapes by an amount that grows with the event's
brightness, and gives less weight to whatever part of the event's
detector pattern such a difference could explain. No spectrum is changed
and no variant is chosen per cell; only the weighting changes, and only
in events bright for a dye that has a term.

The maths. A dye's abundance a is read by least squares against the
spectra (with the unstained sample's mean AF row for cells); its
positives are the events above the 99.5th percentile of the negatives.

- Cell control: over 6 quantile bins of a, the covariance of the
  positives (the dye's reference spectrum and its linear trend with a
  removed, the 0.1% most extreme events trimmed, the noise model's
  variance taken off) is regressed on the bin's mean a^2; the slope is
  the covariance of the dye's spectrum per unit abundance squared. What
  does not grow with the dye (the cells' own AF differences, a mismatch
  with the negatives) is the intercept and drops out.

- Bead control: the beads have one brightness, so the covariance is the
  positives' excess over the negatives (noise model difference taken
  off) over their mean a^2. With 3 or more bead controls, the part all
  of them share (element-wise median) is removed first: it belongs to
  the beads, not to any dye.

- Replicated across halves: the events are split into two halves;
  directions (eigenvectors) come from the first half's covariance and
  are sized in the second. A direction counts when its second-half size
  is at least half its first-half size and more than 5 times the robust
  spread of all directions' second-half sizes, and when it matters at
  the control's own brightness. The 3 that carry most variance into the
  other fluorophores are the term's shapes.

- The term is kept when rho_q99 \>= 5: the variance it adds to the
  fluorophore it reaches most, at the 99th percentile of the dye's
  positives, over that fluorophore's variance in the negatives.

- In use, a term is ramped in linearly in log abundance between where it
  adds 0.1 and 1 times the negatives' variance, and acts only above the
  dye's threshold: prior variance r^2 a^2 T along its shapes.

- `var.angle` (reported for every dye with a measured covariance,
  whether or not it keeps a term): the size of the dye's spectral
  variation beyond detector noise, as an angle in degrees, atan( sqrt(
  tr( P C P ) ) / \|\|s\|\| ), with C the mean of the two halves'
  covariances per unit abundance squared, s the dye's reference spectrum
  and P the projector orthogonal to s. P C P does not depend on the
  other spectra in the design, so the value is a property of the dye and
  its control, not of the panel. 0 when the noise model accounts for all
  of the variation (tr( P C P ) \<= 0); NA when no covariance was
  measured.

## Usage

``` r
learn.variant.terms(
  model,
  control.dir,
  control.def.file,
  asp,
  max.events = .TERMS.MAX.EVENTS,
  seed = 0L,
  extract.af = TRUE,
  gating = "automated",
  singlet.quantiles = .GATING.SINGLET.QUANTILES,
  remove.doublets = TRUE,
  af.basis = NULL,
  verbose = TRUE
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

- max.events:

  Integer, most events read per control, negative and unstained sample
  (unsaturated, a random subsample of the gated events). Default
  `40000`.

- seed:

  Integer, seed of the event order. Default `0`.

- extract.af:

  Logical. The AF row of cell controls is the mean AF of the noise
  model's unstained cell sample, read from the AF profile extracted from
  that sample. When the model holds no such profile, extract it with
  [`get.af.spectra()`](https://drcytometer.github.io/AutoSpectral/reference/get.af.spectra.md)
  from `control.dir` (`TRUE`, the default); otherwise the model's only
  AF profile is used, and with several profiles the terms are learnt
  without an AF row.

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

- af.basis:

  Optional numeric matrix, detectors x k: directions of AF variation
  (for example the leading right singular vectors of the AF profile)
  removed from each cell control's covariance before its term is chosen,
  C becoming P C P with P the projector orthogonal to them. In cell
  controls, AF that grows with the dye (larger cells carrying more of
  both) is otherwise learnt as the dye's spectral variation. Default
  `NULL`: nothing is removed. Bead controls are not changed.

- verbose:

  Logical. Default `TRUE`.

## Value

A list of class `autospectral.variant.terms`: `dyes` (data frame per
fluorophore: `fluorophore`, `file`, `particle`, `events`, `shapes`,
`dye.q99`, `rho.q99`, `var.angle`, `term`, `reason`), `terms` (named by
fluorophore: `shapes` (L x detectors), `var`, `threshold`, `ramp`),
`shared.removed`, `gating` (a description of the event gating),
`af.removed` (the fingerprint of `af.basis`, `NULL` without), `inputs`,
`controls.fingerprint` and `extracted` (the AF profile extracted on the
way, named, to be added to the model), with a `built.from` record.

## See also

[`set.model.variant.terms()`](https://drcytometer.github.io/AutoSpectral/reference/set.model.variant.terms.md),
[`unmix.m2pg()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.m2pg.md)
