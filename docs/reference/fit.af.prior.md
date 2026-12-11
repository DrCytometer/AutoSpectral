# Fit the AF Prior of a Sample

Fits, once per sample, what the noise-aware AF abundance of
[`unmix.per.cell.af()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.per.cell.af.md)
weighs each cell's own AF reading against.

In plain terms: how much AF a cell has is read from the part of its
spectrum that no dye explains. For most cells that reading is good; for
a cell that is bright for a dye it is mostly that dye's photon noise.
The prior describes the AF cells of a given size (SSC) have in this
sample, so a noisy reading can be pulled towards it while a clean
reading keeps its own value. A second, broad component lets cells with
clearly unusual AF (dead cells, high-AF myeloid cells) keep it.

The maths. For an event with chosen AF variant j:

- k_hat = r_j'y / D_j, not clamped (r_j the variant's out-of-span
  residual, D_j its floored squared norm).

- Its sampling variance s2 = sum_d r_jd^2 V_d(mu) / D_j^2, with V_d the
  noise model of the sample's particle class at mu = max(u, 0) S + k_typ
  a_j (u the AF-free unmix, k_typ the sample's median k_hat).

- s2 is multiplied by the choice shrinkage c: the robust variance of
  k_hat on the chosen variants over that on the library's mean spectrum,
  within 0.05 to 1. Choosing among many variants fits part of each
  event's noise, so its AF reading varies less than a fixed spectrum's
  would; c says how much.

- Prior: a core Normal(m, tau2), m = intercept + slope log SSC, fitted
  by median regression on residuals standardised by sqrt(tau2 + c s2),
  with tau2 set so the median standardised squared residual equals that
  of a normal (0.4549); and a broad Normal(m + delta, tau2_broad) of
  weight pi_broad, fitted by EM. Both truncated at 0.

- The reported AF is the posterior mean: per component, w = v / (v + c
  s2), mu_p = m + w (k_hat - m), sd_p = sqrt(w c s2), and the mean of
  the part above 0; the components weighted by prior weight x N(k_hat;
  m, v + c s2) x their posterior mass above 0. Always above 0, close to
  k_hat where the event's spectrum determines its AF.

The prior is fitted on a seeded random subsample of the file (20,000
events, unsaturated only), read with `readFCS( rows = )`, so it never
depends on which events are unmixed. A sample with too few usable events
should use the prior of the unstained sample its AF profile was
extracted from (`fit.af.prior()` on that file, with the same AF
profile).

Simplifications of this version: the prior mean depends on log SSC only;
a sample unmixed with corrected spectra uses the prior fitted with the
base spectra.

## Usage

``` r
fit.af.prior(
  fcs.file,
  model,
  af.profile = NULL,
  asp,
  particle = NULL,
  n.events = 20000L,
  seed = 7L,
  min.events = 2000L,
  verbose = TRUE
)
```

## Arguments

- fcs.file:

  Path to the sample's FCS file.

- model:

  An `autospectral.model` holding the spectra, the AF profile with its
  envelope, the spillover spread and the noise model.

- af.profile:

  Character, the AF profile the sample is unmixed with, or several
  combined (separated by `";"`). Default: the model's only profile.

- asp:

  The AutoSpectral parameter list (detector ceiling `asp$expr.data.max`,
  scatter parameters).

- particle:

  `"cells"` or `"beads"`, the noise class. Default: from the model's
  sample table when the file is listed there, otherwise from the file
  name.

- n.events:

  Integer, events in the subsample. Default `20000`.

- seed:

  Integer, seed of the subsample. Default `7`.

- min.events:

  Integer, fewest usable events. Default `2000`.

- verbose:

  Logical. Default `TRUE`.

## Value

A list of class `autospectral.af.prior` (`intercept`, `slope`, `tau2`,
`delta`, `tau2.broad`, `pi.broad`, `choice.shrinkage`, `k.typical`,
`log.ssc.median`, `n.events`, `ssc.channel`, `particle`, `af.profile`,
`source`, `file`, `inputs`) with a `built.from` record, or `NULL` with a
warning when the file has fewer than `min.events` usable events.
`inputs` fingerprints what the prior depends on (the file's size and
time, the AF profile and its envelope, the spillover spread, the noise
model of the particle class and the detector ceiling), so a stored prior
can be checked before it is used again
([`set.model.af.priors()`](https://drcytometer.github.io/AutoSpectral/reference/set.model.af.priors.md)).

## See also

[`unmix.per.cell.af()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.per.cell.af.md),
[`set.model.af.priors()`](https://drcytometer.github.io/AutoSpectral/reference/set.model.af.priors.md)
