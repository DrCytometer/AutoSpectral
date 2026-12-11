# Per-Cell AF Unmixing With the Noise Model

Unmixes each cell with its own autofluorescence (AF) spectrum, chosen
from an AF profile, as the `"noise"` pipeline does before (or instead
of) the noise-weighted fluorophore fit. Three things differ from the
per-cell AF of the `joint` pipeline.

**Positivity-weighted AF choice.** In plain terms: when judging which AF
spectrum fits a cell, the fluorophores the cell is clearly positive for
are left out of the judgement, so real staining is not mistaken for AF
and cancelled. How positive a channel is is judged against how wide its
negative is at the cell's AF level (the profile's envelope, see
[`get.af.spectra()`](https://drcytometer.github.io/AutoSpectral/reference/get.af.spectra.md))
plus the spillover spread from the dyes the cell is bright for. Without
an envelope the choice is the joint L2 score of
[`assign.af.joint.cov.l2()`](https://drcytometer.github.io/AutoSpectral/reference/assign.af.joint.cov.l2.md).

The maths: for each candidate j with abundance k_j (the projection on
the candidate's out-of-span residual, clamped at 0), the score is
log(e_fluor) + log(e_resid). e_resid is the proportional raw-space
residual, as in the joint L2 score. e_fluor is sum_f w_f (1 - p_f)
(u_f - k_j v_jf)^2 / sum_f w_f (1 - p_f) u_f^2, with u the AF-free
unmix, v_j the candidate's in-span projection and w_f the AF library's
covariance weight. p_f = erf(max(x_f, 0) / sqrt(2 var_f)) is how clearly
positive channel f is at x = u - k_m v_m (the mean AF removed), with
var_f = c0 + c1 k_m + c2 k_m^2 (the envelope) + sum_a `SS[a, f]`
max(x_a, 0) (the spillover spread). Ties go to the first candidate.

**Noise-aware AF abundance.** In plain terms: on a cell that is bright
for a dye, the part of its spectrum that no dye explains also carries
that dye's photon noise, so its AF reading is mostly noise. Clamping
negative readings at 0 piles such cells up at exactly 0 (their AF left
in the dye channels) and leaves a tail with too much AF taken out. The
noise-aware abundance weighs each cell's reading against what cells of
the same size (SSC) in the sample have, by how informative the reading
is: a dim cell keeps its own value, a bright cell is pulled towards the
typical AF of cells of its size. The prior is fitted per sample by
[`fit.af.prior()`](https://drcytometer.github.io/AutoSpectral/reference/fit.af.prior.md).
The chosen AF spectrum is the same either way.

The maths: the posterior mean of the AF abundance under the sample's
two-component prior truncated at 0, with the reading's sampling variance
from the noise model (see
[`fit.af.prior()`](https://drcytometer.github.io/AutoSpectral/reference/fit.af.prior.md)).

**Saturated detectors.** Events with a detector at the ceiling
(`asp$expr.data.max`) are refitted on their unsaturated detectors,
grouped by which detectors are saturated, when every fluorophore can
still be told apart without them. Needs an envelope.

**AF shape bend.** With the noise-aware abundance and a bend learnt for
the profile
([`set.model.af.bend()`](https://drcytometer.github.io/AutoSpectral/reference/set.model.af.bend.md)),
the fluorophores of high-AF events are reported with their AF allowed to
bend a little along the learnt shapes (see
[`learn.af.bend()`](https://drcytometer.github.io/AutoSpectral/reference/learn.af.bend.md)).
The AF abundance and AF Index are unchanged.

**Several AF profiles.** A sample can be given several profiles (for
example lymphocytes and monocytes): their spectra are stacked into one
library, each keeping its own envelope. Positivity is judged at the mean
AF spectrum of the profile that best fits the cell's residual, with that
profile's variance of the negative. The prior and the AF shape bend are
those of the combined library.

Simplifications of this version: the prior mean depends on log SSC only;
events refitted on their unsaturated detectors are not bent.

## Usage

``` r
unmix.per.cell.af(
  raw.data,
  model,
  af.profile = NULL,
  asp,
  af.prior = NULL,
  log.ssc = NULL,
  particle = c("cells", "beads"),
  abundance = c("noise.aware", "clamped"),
  positivity = TRUE,
  handle.saturation = TRUE,
  chunk.size = 50000L,
  use.rcpp = FALSE,
  threads = NULL,
  af.shape.bend = TRUE
)
```

## Arguments

- raw.data:

  Numeric matrix of raw events, events x detectors. Columns are matched
  to the model's detectors by name; other columns are ignored, except
  the prior's SSC channel, which is read when present.

- model:

  An `autospectral.model` holding the spectra, the AF profile and (for
  the positivity weighting with spread, and the noise-aware abundance)
  the spillover spread and the noise model. The AF choice uses the
  first-pass spread; the settled spread is for
  [`unmix.m2pg()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.m2pg.md).

- af.profile:

  Character, the name of the AF profile in `model`, or several, as a
  vector or separated by `";"` (combined into one library). Default: the
  model's only profile.

- asp:

  The AutoSpectral parameter list; `asp$expr.data.max` is the detector
  ceiling.

- af.prior:

  Optional `autospectral.af.prior` from
  [`fit.af.prior()`](https://drcytometer.github.io/AutoSpectral/reference/fit.af.prior.md).
  Required for `abundance = "noise.aware"`; without it the abundance is
  clamped, with a warning.

- log.ssc:

  Optional numeric vector, log SSC of each event. Default: read from
  `raw.data` when it holds the prior's SSC channel; otherwise every
  event gets the sample's median.

- particle:

  `"cells"` (default) or `"beads"`: which noise class.

- abundance:

  `"noise.aware"` (default) or `"clamped"`.

- positivity:

  Logical, use the positivity-weighted choice when the profile has an
  envelope. Default `TRUE`; `FALSE` gives the joint L2 score.

- handle.saturation:

  Logical, refit events with saturated detectors. Default `TRUE`.

- chunk.size:

  Integer, events per block of the R code. Default `50000`.

- use.rcpp:

  Logical, run the per-cell work in AutoSpectralRcpp
  (`unmix.per.cell.af.fast()`, OpenMP). Default `FALSE`. The results
  equal the R code to rounding; without a version of AutoSpectralRcpp
  that has it, the R code runs, with a warning.

- threads:

  Integer, OpenMP threads for `use.rcpp = TRUE`. Default
  `asp$worker.process.n` when set, otherwise `1`.

- af.shape.bend:

  Logical, apply the model's AF shape bend for the profile with the
  noise-aware abundance. Default `TRUE`; no effect when the model holds
  no bend for the profile.

## Value

Numeric matrix, events x (fluorophores, `"AF"`, `"AF Index"`), as
[`unmix.autospectral()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.autospectral.md)
returns: AF-corrected OLS abundances, the AF abundance and the row of
the AF profile each event was given.

## See also

[`fit.af.prior()`](https://drcytometer.github.io/AutoSpectral/reference/fit.af.prior.md),
[`get.af.spectra()`](https://drcytometer.github.io/AutoSpectral/reference/get.af.spectra.md),
[`autospectral.model()`](https://drcytometer.github.io/AutoSpectral/reference/autospectral.model.md)
