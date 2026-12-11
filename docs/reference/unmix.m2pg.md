# Noise-Weighted Unmixing With the Positivity Prior (M2pg)

Unmixes events by penalised generalised least squares under the detector
noise model: the unmixing of the `"noise"` pipeline.

In plain terms: ordinary unmixing (OLS) trusts every detector equally.
M2pg lets each detector count according to how noisy it is expected to
be for that cell: a detector reading a bright signal carries a lot of
photon noise and counts less, a dim detector counts more. It also adds a
mild pull towards zero for a fluorophore whose value sits inside the
spread of its negative, the cells that are most likely truly negative,
and reports every fluorophore with its own pull removed again, so
positive cells are not shrunk and negatives are not biased. Each cell
also gets its own AF spectrum, as in
[`unmix.per.cell.af()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.per.cell.af.md).

The maths. For an event y (raw detectors) with fluorophore abundances x
and AF a_j with abundance k:

- Weights W = diag(1 / V(mu)), V_d(mu) = sigma0_d^2 + mu_d / kappa_d +
  c_d mu_d^2 from the noise model of the particle class, at the current
  fitted signal mu = max(x, 0) S + max(k, 0) a_j. A detector at the
  ceiling (`asp$expr.data.max`) gets 1e-6 of the event's median weight.

- Ridge per fluorophore lambda w_g / tau_g^2, w_g = erfc(max(x_g, 0) /
  sqrt(2 tau_g^2)) the positivity weight of the current estimate, and
  tau_g^2 the variance of the negative: with AF, the profile's envelope
  at the mean AF abundance plus the spillover spread at the mean-AF
  position (the settled spread when the model holds a current one, see
  [`set.model.settled.spread()`](https://drcytometer.github.io/AutoSpectral/reference/set.model.settled.spread.md));
  without AF, the noise fit's negative variance without AF plus the
  first-pass spillover spread at the OLS position.

- Solve (S W S' + R) x = S W y (with the AF column when the AF is
  solved), then report x_g / (1 - R_g N_gg), N_gg the g-th diagonal
  element of (S W S' + R)^-1: each fluorophore with its own ridge
  removed (Sherman-Morrison). Events whose AF comes out negative are
  solved without it.

- Two rounds, each with the weights and ridge of the previous one.

The AF is set in one of two ways. With an AF prior (from
[`fit.af.prior()`](https://drcytometer.github.io/AutoSpectral/reference/fit.af.prior.md)),
each event's AF spectrum and its noise-aware abundance come from
[`unmix.per.cell.af()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.per.cell.af.md)
and are kept: the AF signal is taken out of the event and counted in its
signal for the weights, and only the fluorophores are solved, so M2pg
reports the same AF. Without a prior, the AF spectrum is chosen by the
positivity-weighted choice on events, spectra and AF scaled by one
weight per detector for the sample (1 / V of the median raw signal), and
its abundance is solved with the fluorophores.

**Data clamped at zero.** Some exports clamp negative values at zero
(Attune Xenith, Bigfoot), so the detectors' noise is truncated there and
the noise model does not describe it.
[`estimate.noise.model()`](https://drcytometer.github.io/AutoSpectral/reference/estimate.noise.model.md)
detects this and stores weights for such data: Poisson weights with a
floor, or flat weights. With `noise.weights = "clamped"` M2pg uses those
in place of the noise model, with the positivity prior as usual but
without the settled spread, the AF shape bend or the variant terms. The
noise-aware AF abundance still uses the noise model.

Simplifications of this version: one AF profile per call; above 200,000
events the median raw signal of the AF-choice weights comes from a
seeded random subsample drawn with R's generator (Honeychrome draws its
own), so those weights match Honeychrome only below that size.

**AF shape bend.** With the AF fixed (an AF prior given) and a bend
learnt for the profile
([`set.model.af.bend()`](https://drcytometer.github.io/AutoSpectral/reference/set.model.af.bend.md)),
M2pg is told how far each high-AF event's AF spectrum may bend along the
learnt shapes, and gives less weight to whatever part of the event such
a bend could explain, instead of reporting it in the fluorophores that
resemble AF. No bent spectrum is estimated and the AF is unchanged. The
maths: the bend's prior variance T (see
[`learn.af.bend()`](https://drcytometer.github.io/AutoSpectral/reference/learn.af.bend.md))
is integrated out of the detector covariance, V + E' T E, by the
Woodbury identity. Events below the bend's threshold, or with a detector
at the ceiling, are solved as without it.

**Spectral variant terms.** With `use.variants = TRUE` and terms learnt
for the model
([`set.model.variant.terms()`](https://drcytometer.github.io/AutoSpectral/reference/set.model.variant.terms.md)),
M2pg runs a second pass: each event bright for a dye with a term is told
how that dye's spectrum may vary from cell to cell, along the term's
shapes by an amount that grows with the event's first-pass abundance,
and gives less weight to what such a variation could explain. The terms'
prior variances are stacked under the AF shape bend's and integrated out
the same way. They act only with the AF fixed (an AF prior given) or
without AF.

## Usage

``` r
unmix.m2pg(
  raw.data,
  model,
  asp,
  af.profile = NULL,
  af.prior = NULL,
  log.ssc = NULL,
  particle = c("cells", "beads"),
  use.af = TRUE,
  prior.lambda = 1,
  use.rcpp = FALSE,
  threads = NULL,
  chunk.size = 20000L,
  af.shape.bend = TRUE,
  use.variants = FALSE,
  noise.weights = c("noise.model", "clamped")
)
```

## Arguments

- raw.data:

  Numeric matrix of raw events, events x detectors. Columns are matched
  to the model's detectors by name; other columns are ignored, except
  the AF prior's SSC channel, which is read when present.

- model:

  An `autospectral.model` holding the spectra and the noise model, and
  for AF an AF profile; the spillover spread (with AF the settled spread
  when present) and (without AF) the noise fit's negative variances give
  the positivity prior.

- asp:

  The AutoSpectral parameter list; `asp$expr.data.max` is the detector
  ceiling.

- af.profile:

  Character, the AF profile in `model`, or several combined (separated
  by `";"`). Default: the model's only profile.

- af.prior:

  Optional `autospectral.af.prior` from
  [`fit.af.prior()`](https://drcytometer.github.io/AutoSpectral/reference/fit.af.prior.md):
  fixes each event's AF at its noise-aware abundance. Without it the AF
  is chosen and solved by M2pg.

- log.ssc:

  Optional numeric vector, log SSC per event, for the AF prior. Default:
  read from `raw.data` when it holds the prior's SSC channel.

- particle:

  `"cells"` (default) or `"beads"`: which noise class, and without AF
  which negative variances.

- use.af:

  Logical, unmix with AF. Default `TRUE` when the model holds an AF
  profile; `FALSE` for bead samples and samples without AF.

- prior.lambda:

  Numeric, strength of the positivity prior. Default `1`; `0` gives
  plain noise-weighted least squares.

- use.rcpp:

  Logical, run the per-cell AF and the M2pg rounds in AutoSpectralRcpp
  (OpenMP). Default `FALSE`. The results equal the R code to rounding;
  without a version of AutoSpectralRcpp that has them, the R code runs,
  with a warning.

- threads:

  Integer, OpenMP threads for `use.rcpp = TRUE`. Default
  `asp$worker.process.n` when set, otherwise `1`.

- chunk.size:

  Integer, events per block of the R code. Default `20000`.

- af.shape.bend:

  Logical, use the model's AF shape bend for the profile when the AF is
  fixed. Default `TRUE`; no effect when the model holds no bend for the
  profile.

- use.variants:

  Logical, run the second pass with the model's spectral variant terms.
  Default `FALSE`.

- noise.weights:

  `"noise.model"` (default): the noise model of the particle class.
  `"clamped"`: the noise fit's weights for data clamped at zero
  (`noise.model$clamped.weights`).

## Value

Numeric matrix, events x fluorophores, with `"AF"` and `"AF Index"` (the
row of the AF profile) when unmixed with AF.

## See also

[`unmix.per.cell.af()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.per.cell.af.md),
[`fit.af.prior()`](https://drcytometer.github.io/AutoSpectral/reference/fit.af.prior.md),
[`estimate.noise.model()`](https://drcytometer.github.io/AutoSpectral/reference/estimate.noise.model.md)
