# 18 Noise Modelling and Weighted Unmixing

Weighted unmixing trusts each detector in proportion to how reliable it
is for that particular cell, so quiet detectors decide the answer and
noisy ones are heard less. The **noise model** is the measurement that
says how noisy each detector is at each brightness. Together they are
the core of the `"noise"` pipeline, the default unmixing of AutoSpectral
2.0.

## The big picture

A spectral cytometer does not measure markers directly. Each cell is
read by many detectors (64 on a five-laser Aurora, 147 on an ID7000),
and every dye spreads its light across them in its own pattern, its
spectrum. Unmixing works backwards: given one cell’s readings, how much
of each dye’s spectrum, plus the cell’s own autofluorescence (AF), best
explains them?

If the readings were exact, any sensible method would give the same
answer. They are not. Every reading carries random error, and that error
passes into the unmixed values: the spreading of negative populations,
and the loss of resolution between dim and negative cells.

Ordinary least squares (OLS) treats all readings as equally trustworthy.
That is right only if every detector is equally noisy, and they are not.
A detector reading a bright PE signal carries far more photon noise than
a detector the cell barely lights up, and some detectors have a higher
electronic floor than others. Under OLS, noise in a detector that two
dyes share can be blamed on either of them. Weighted unmixing replaces
equal trust with trust in proportion to measured precision. That needs a
measurement of the noise, and that is the noise model.

The spectra overlap. PE also lights up the blue-laser detectors, APC the
yellow-green ones, and autofluorescence sits under almost everything.
That overlap is what makes unmixing sensitive to noise: noise in a
detector that two dyes share can be blamed on either of them.

![Spectra of three dyes and the unstained cells' average AF, Leuven
ID7000 40C](figures/Noise/dye_spectra_overlap.png)

Spectra of three dyes and the unstained cells’ average AF, Leuven ID7000
40C

## What the noise model measures

For every detector, the noise model predicts how noisy a reading is from
how bright it is, with two numbers per detector:

- **The noise floor, \sigma_0.** Every detector reads a little noise
  even in the dark: electronics, stray light, background. It does not
  depend on the cell, so it dominates for dim signals.
- **Photon (shot) noise, \mu / \kappa.** Light arrives as photons, and
  counting them is random. The variance grows in step with the signal
  \mu: a reading ten times brighter has ten times the variance (about
  three times the SD). \kappa converts raw units into photon counts.

\mathrm{Var}(y_d) = \sigma\_{0,d}^2 + \frac{\mu_d}{\kappa_d}

The **cross-over**, \sigma_0^2 \kappa, is the brightness at which the
two are equal: below it the floor dominates, above it photon noise. It
differs a lot between instruments: on the ID7000 of the [ID7000
example](https://drcytometer.github.io/AutoSpectral/articles/04_ID7000_WLS_example.md)
it is 66 raw units at the median detector, so almost any real signal is
photon-limited; on the 5-laser Aurora of the 47-colour [complex panel
example](https://drcytometer.github.io/AutoSpectral/articles/02b_Control_File_Complex_Example.md)
it is about 9,000, and on the FACSDiscover S8 of OMIP-102 (Konecny et
al., 2024) about 23,000, so the floor dominates everything dim,
including most AF.

Photons from one cell are split independently across the detectors, so
each detector’s noise is its own: the model is one variance per
detector, not a table of correlations between detectors.

The floor is not one number per instrument. It varies between detectors
(on the Leuven ID7000 from 20 to 112 raw units, 5th to 95th percentile),
and it differs between cells and beads (cells about 0.9 times the beads
on that instrument; SpectraComp beads 1.2 to 1.4 times cells).
AutoSpectral therefore fits one floor per particle class, cells and
beads, with \kappa shared (`sigma0.by.class = TRUE`).

![Noise curves of the PE and APC peak detectors, Leuven ID7000
40C](figures/Noise/noise_curves_ID7000.png)

Noise curves of the PE and APC peak detectors, Leuven ID7000 40C

![Noise floor of every detector, Leuven ID7000
40C](figures/Noise/noise_floor_ID7000.png)

Noise floor of every detector, Leuven ID7000 40C

## How the noise model is measured

[`estimate.noise.model()`](https://drcytometer.github.io/AutoSpectral/reference/estimate.noise.model.md)
learns \sigma_0 and \kappa for every detector from the experiment’s own
single-stained controls and unstained samples. The idea: for each
control we know what an event should look like, so whatever is left over
is noise, and we measure how big that leftover is at each brightness.

1.  **Pick clean events.** Each file is read in full, and its scatter
    core and singlets are kept automatically (`selection = "auto"`),
    ignoring any gates. Doublets add variance that grows with
    brightness, which the fit would otherwise take for photon noise.
2.  **Hold some back.** 70% of each control’s events are used to fit and
    30% are kept to test the result (50/50 for the unstained cells).
3.  **Subtract what each population should contain.** A single-stained
    control is fitted with its dye’s spectrum and its spectral variation
    (plus AF for cell controls); unstained cells with their AF patterns;
    bead negatives with their own background. What remains in each
    detector is the leftover.
4.  **Slice by brightness.** Each population is cut into up to 20
    brightness slices of at least 50 events, and a robust spread of the
    leftover is measured per slice and detector.
5.  **Fit everything at once.** One fit across all populations, slices
    and detectors finds the \sigma_0 and \kappa that best explain every
    measured spread. It allows for the fact that subtracting a fitted
    spectrum moves a little of each detector’s noise into its
    neighbours, trusts slices with more events more, and is repeated a
    few times, each round refining the spreads with the previous answer.
6.  **Guard the edges.** Where no population is dark in a detector,
    \sigma_0 cannot be pinned down. The fit then caps it at what the
    darkest slice allows, or raises it to a minimum (1% of the median
    floor in variance), and **flags** the detector. A detector without
    photon-noise information takes the median \kappa, and is flagged
    too.
7.  **Check on the held-back events.** For each detector and brightness
    tranche, the observed spread is divided by the predicted spread. A
    ratio of 1 means the model is right; 0.8 to 1.25 counts as **in
    band**. The share in band is printed at the end; 80% or more is
    good.
8.  **Measure the negatives without AF.** The width of every fluorophore
    in the held-out unstained cells and bead negatives, unmixed by OLS,
    is kept for samples unmixed without AF (beads), with up to 5,000 of
    those events so it can be measured again under other spectra.

The unstained cell sample is chosen automatically when the control file
has several: the one with the lowest mean signal. Without any unstained
cell sample, the model is fitted from the bead controls alone and used
for cells too.

The run prints a summary such as:

    Noise model: median sigma0 50.4, median kappa 0.0263, 0 flagged detector(s)
    Held-out calibration: 97% of detector x intensity cells in 0.8-1.25 (controls 97%)

That is the ID7000 example: all 147 detectors fitted without a flag, and
97% of the held-out checks in band.

`noise.model$calibration` holds the full tables (per detector and
tranche, and one row per source), and `noise.model$flags` and
`noise.model$flag.text` say which detectors could only be bounded.

**Clamped instruments.** Some exports clip negative values at zero (on
our data, the Attune Xenith and the Bigfoot). The floor cannot be
measured there, because the low half of the noise is cut off. When no
detector has even 1% of its negative values at or below zero, the model
notes the data as clamped and stores weights to use in its place:
Poisson weights with a floor of 10 photoelectrons
(`clamp.weights = "poisson"`, the default) or flat weights. Files are
then unmixed with those weights automatically
(`noise.weights = "auto"`).

![Held-out calibration per source, Leuven ID7000
40C](figures/Noise/calibration_ID7000.png)

Held-out calibration per source, Leuven ID7000 40C

## From noise to weights: M2pg

Each detector’s weight for a given cell is one over its predicted
variance at that cell’s brightness. A detector expected to be twice as
noisy (in variance) counts half as much. The method that does this in
AutoSpectral is **M2pg**
([`unmix.m2pg()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.m2pg.md)),
the same method as Honeychrome’s noise-weighted unmixing:

1.  **Start.** Each cell gets its own AF spectrum and the noise-aware AF
    amount (see the [Per-Cell
    Autofluorescence](https://drcytometer.github.io/AutoSpectral/articles/10_Single_Cell_AutoFluorescence.md)
    page). Its AF is then fixed: it is taken out of the cell’s light and
    counted in the cell’s signal for the weights, and only the
    fluorophores are solved.
2.  **Reweight and refit, twice.** From the current answer, each
    detector’s signal for this cell is predicted, turned into weights,
    and the fluorophores are solved again. A detector at its ceiling is
    given almost no weight.
3.  **Positivity prior.** A gentle pull towards zero is applied only to
    a fluorophore whose estimate looks like it belongs to its negative
    population, judged against how wide that negative is expected to be.
    It stops noise from inventing small positive or negative values.
    Each fluorophore is then reported with **its own** pull removed
    again, so positive cells are not shrunk and the negatives are not
    biased. Its strength is `prior.lambda`, 1 by default; 0 gives plain
    noise-weighted least squares.

In words: find the dye amounts whose spectra best match the cell’s
readings, where a mismatch in a noisy detector costs less than the same
mismatch in a quiet one. OLS is the same sum with every detector
weighted equally.

For a bright PE bead, the PE detectors on the yellow-green and blue
lasers carry so much photon noise that their weight drops 50- to
400-fold, while quiet detectors elsewhere keep theirs. The PE amount is
still well determined, because PE is bright in many detectors; what
changes is that noise in PE’s own detectors is no longer blamed on its
neighbours.

![Weight of each detector for an unstained and a bright PE bead, Leuven
ID7000 40C](figures/Noise/detector_weights_PE_bead.png)

Weight of each detector for an unstained and a bright PE bead, Leuven
ID7000 40C

**Samples without AF** (bead samples, or files with `af.profile = NA`)
are unmixed by M2pg without AF; the width of each negative then comes
from the noise model’s measurement of the negatives without AF.

**AF shape bend and variant terms.** M2pg can be told that, in some
cells, a spectrum may vary in known directions: the AF of high-AF cells
along the AF shape bend (on by default), and a bright dye’s spectrum
along its variant term (off by default; `use.variants = TRUE` turns it
on). It then gives less weight to whatever part of the cell such a
variation could explain, rather than reporting it in other fluorophores.
See the [Per-Cell
Autofluorescence](https://drcytometer.github.io/AutoSpectral/articles/10_Single_Cell_AutoFluorescence.md)
and [Spectral
Variation](https://drcytometer.github.io/AutoSpectral/articles/11_Per_Cell_Optimization.md)
pages.

## How wide is a negative? The settled spread

The positivity prior, and the AF choice before it, need to know how wide
each fluorophore’s negative is in a given cell. Part of that width comes
from AF (the profile’s envelope) and part from the dyes the cell is
bright for: the **spillover spread**, how much variance each dye adds to
every other fluorophore per unit of its own brightness.

The first-pass spread
([`get.spillover.spread()`](https://drcytometer.github.io/AutoSpectral/reference/get.spillover.spread.md))
is measured on a plain least-squares fit of each control, before any
per-cell AF or noise weighting. M2pg unmixes differently: it takes out
each cell’s AF and weighs detectors by their noise, which leaves
narrower negatives beside most dyes. And the spread feeds back into
M2pg, so a spread read from M2pg’s output changes that output once it is
used.

[`settle.spillover.spread()`](https://drcytometer.github.io/AutoSpectral/reference/settle.spillover.spread.md)
resolves this by iteration. It unmixes every control with M2pg, measures
the spread again on each control’s bright events, puts that in use, and
repeats until what is measured matches what was used: until the median
change is below 1%, or after 8 rounds. A row that swings back and forth
goes half of the way from then on, so it comes to rest in the middle.
Cell controls are unmixed with the AF profile of their universal
negative, bead controls without AF.

M2pg uses the settled spread for samples with AF. Samples without AF,
and the AF choice itself, keep the first-pass spread. The settled spread
gives narrower negatives in cell samples, which in turn makes small
unmixing errors easier to see.

![Settled spread against first-pass spread, Leuven ID7000
40C](figures/Noise/settled_spread_ID7000.png)

Settled spread against first-pass spread, Leuven ID7000 40C

![Settling rounds](figures/Noise/settled_spread_rounds_ID7000.png)

Settling rounds

On the Leuven ID7000 controls the spread settled in 4 rounds, at a
median of 0.24 times the first-pass spread: most dyes add about a
quarter as much spread to their neighbours under noise-weighted unmixing
with per-cell AF as under plain least squares. A few rows grow: BUV615,
BV711, BV605, BUV661, BUV563, BV785 and SBB675. For four of them
(BUV615, BV711, BV605 and BUV661) the first pass measured no spread into
most other dyes, and the settled spread does.

## What weighting buys, and what it costs

Weighting mainly shrinks **spillover spreading**, the widening of other
channels caused by a bright stain. It also narrows negatives and raises
stain index, at the cost of a small bias on dim cells positive for two
very similar dyes.

The clearest single example: bright PE beads (about 166,000 units of PE)
spread across about plus or minus 2,400 units of Spark Blue 574 under
OLS, because the photon noise of PE’s own detectors is read as a little
Spark Blue 574 here and a little there. With noise weights the spread
falls to about 820. Across all 39 other channels of that panel, the PE
beads’ spread is narrower in 32, up to 3-fold in PE’s spectral
neighbours. The unstained beads are almost unchanged (median ratio
0.98): with little light, there is little photon noise to reweight.

![PE beads in Spark Blue 574, equal weights and noise
weights](figures/Noise/PE_bead_spread_SB574.png)

PE beads in Spark Blue 574, equal weights and noise weights

![Spread of the PE beads in every other channel, noise weights over
equal weights](figures/Noise/PE_bead_spread_all_channels.png)

Spread of the PE beads in every other channel, noise weights over equal
weights

This illustration is deliberately simplified (fixed bead background, no
positivity prior, no per-cell AF) so that the weighting is the only
difference. These four figures were made with Honeychrome, which shares
this noise model.

On whole experiments, M2pg against per-cell AF with equal weights, on
the same held-out events, as measured in Honeychrome on 22 October 2026,
before the settled spread and the AF shape bend were added (ratios;
below 1 is narrower, above 1 better separated):

| Experiment (cytometer) | Negative width | Single-stain spread | Stain index | Bias on dim double positives |
|----|----|----|----|----|
| Leuven 40C (ID7000) | 0.77 | 0.60 | 1.38 | +6.1% |
| 7C panel (Aurora) | 0.71 | 0.71 | 1.40 | +13.3% |
| UCL IMMPROVE (Aurora) | 0.66 | 0.66 | 1.51 | +13.7% |
| OMIP-102 (FACSDiscover S8) | 0.75 | 0.74 | 1.33 | +13.9% |

- Negatives are 23 to 34% narrower, so dim populations separate from
  negatives more easily.
- Spillover spread from single stains falls by 26 to 40%.
- Stain index rises by a third to a half.
- The price is a bias of 6 to 14% on dim cells positive for two very
  similar dyes. It comes mostly from the positivity prior, which pulls
  the dimmer of two look-alike signals towards zero. `prior.lambda`
  trades this against width: a stronger prior narrows more and biases
  more.

## Caveats

The noise model works well for cells and most bead types on the Aurora,
FACSDiscover A8 and ID7000, and less well in a few situations.

- **Detectors that are never dark.** The floor can only be measured
  where some population gives almost no light. On the ID7000 the
  cross-over is so low that any AF or bead background hides it. Those
  detectors are flagged; a floor set too low gives them too much weight.
  `sigma0.fallback = "laser"` borrows the median floor of the same
  laser’s unflagged detectors instead.
- **BD beads.** Their bright, variable UV and violet background looks
  like noise. `bead.af.rows = 3` treats each bead negative’s background
  as its own pattern, which improves the calibration considerably on the
  ID7000 and less so on the A8.
- **Beads and cells in different folders.** Controls on several particle
  types acquired with the same settings can be fitted together with
  [`estimate.noise.model.multi()`](https://drcytometer.github.io/AutoSpectral/reference/estimate.noise.model.multi.md),
  sharing \kappa and fitting a floor per type.
- **Clamped instruments** get weights with a floor, not a measured noise
  model (above).
- **Accurate weights expose AF shape mismatch.** With well-calibrated
  weights on the violet detectors, the remaining mismatch between a
  cell’s AF and its library spectrum shows up in BV480, BV510 and their
  neighbours. The AF shape bend exists to absorb most of it.

The estimator options (`bead.af.rows`, `laser.split`,
`per.control.quadratic`, `sigma0.fallback = "laser"`, `fit.quadratic`)
are off by default.

## Running it

[`prepare.unmixing()`](https://drcytometer.github.io/AutoSpectral/reference/prepare.unmixing.md),
[`run.autospectral()`](https://drcytometer.github.io/AutoSpectral/reference/run.autospectral.md)
and the app fit the noise model and settle the spread as steps of the
preparation. With your own model, the order is: spread, then noise
model, then settled spread.

``` r

spread <- get.spillover.spread( control.dir, control.file, asp, spectra )

noise.model <- estimate.noise.model( control.dir, control.file, asp, spectra,
                                     spectral.variants = spread )
noise.model$calibration$in.band

model <- autospectral.model( spectra, asp = asp, af.profiles = list( Spleen = spleen.af ),
                             spread = spread, noise.model = noise.model )
model <- set.model.settled.spread( model, control.dir, control.file, asp )
```

Here `spleen.af` is an AF profile from
[`get.af.spectra()`](https://drcytometer.github.io/AutoSpectral/reference/get.af.spectra.md)
(see the [Per-Cell
Autofluorescence](https://drcytometer.github.io/AutoSpectral/articles/10_Single_Cell_AutoFluorescence.md)
page). Parts can also be added or replaced later with
[`set.model.part()`](https://drcytometer.github.io/AutoSpectral/reference/set.model.part.md).

Unmixing then uses all of it:

``` r

unmix.folder( fcs.dir = "./Fully stained", asp = asp, model = model,
              pipeline = "noise", prior.lambda = 1 )
```

`pipeline = "noise"` is the default of
[`unmix.fcs()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.fcs.md)
and
[`unmix.folder()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.folder.md).
A call without a model that leaves `pipeline` at its default falls back
to the 1.x `joint` pipeline with a warning.

Main options:

| Argument | Where | Default | Effect |
|----|----|----|----|
| `selection` | [`estimate.noise.model()`](https://drcytometer.github.io/AutoSpectral/reference/estimate.noise.model.md) | `"auto"` | Scatter core and singlets of every file; `"none"` uses every event. |
| `sigma0.by.class` | [`estimate.noise.model()`](https://drcytometer.github.io/AutoSpectral/reference/estimate.noise.model.md) | `TRUE` | One floor for cells, one for beads. |
| `unstained.sample` | [`estimate.noise.model()`](https://drcytometer.github.io/AutoSpectral/reference/estimate.noise.model.md) | `NULL` | The control file’s `AF` row, else the dimmest unstained cell sample. |
| `clamp.mode`, `clamp.weights` | [`estimate.noise.model()`](https://drcytometer.github.io/AutoSpectral/reference/estimate.noise.model.md) | `"auto"`, `"poisson"` | Detect clamped data and the weights used for it. |
| `max.rounds`, `settled` | [`settle.spillover.spread()`](https://drcytometer.github.io/AutoSpectral/reference/settle.spillover.spread.md) | `8`, `0.01` | Rounds and stopping rule of the settled spread. |
| `prior.lambda` | [`unmix.fcs()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.fcs.md), [`unmix.m2pg()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.m2pg.md) | `1` | Strength of the positivity prior. |
| `noise.weights` | [`unmix.fcs()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.fcs.md), [`unmix.m2pg()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.m2pg.md) | `"auto"` | `"noise.model"`, or `"clamped"` for the clamped-data weights. |
| `use.rcpp` | [`unmix.m2pg()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.m2pg.md) | `FALSE` | Compiled kernel (same results). [`unmix.fcs()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.fcs.md) turns it on when AutoSpectralRcpp 2.0 is installed. |

### The older weighted methods

[`calculate.weights()`](https://drcytometer.github.io/AutoSpectral/reference/calculate.weights.md),
[`unmix.wls()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.wls.md)
and
[`unmix.poisson()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.poisson.md)
remain for the `OLS`, `WLS` and `Poisson` methods of
[`unmix.fcs()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.fcs.md).
WLS there weights each detector by one over its mean signal in the
sample (Poisson variance only, no floor, one set of weights for all
cells); Poisson unmixing updates the weights per cell from the fitted
signal. Both are special cases of the model above with \sigma_0 = 0.
They are described on the [Legacy
pipelines](https://drcytometer.github.io/AutoSpectral/articles/Legacy_Pipelines.html)
page.

## Mathematical formulation

### Notation

| Symbol | Meaning |
|----|----|
| \mathbf{y} | An event’s raw signal, D detectors |
| \mathbf{S} | Fluorophore spectra, F \times D |
| \mathbf{x} | Fluorophore abundances, length F |
| k,\\ \mathbf{a}\_j | AF amount and spectrum of the event |
| \boldsymbol{\mu} | Expected signal per detector |
| \sigma\_{0,d}^2,\\ \kappa_d | Floor variance and photoelectrons per raw unit of detector d |
| \tau_g^2 | Variance of fluorophore g’s negative |
| \lambda | Strength of the positivity prior (`prior.lambda`) |

### The noise model

V_d(\mu_d) = \sigma\_{0,d}^2 +
\frac{\mu_d}{\kappa_d}\\\left(+\\c_d\\\mu_d^2 \text{ with }
\texttt{fit.quadratic}\right), \qquad \mathrm{Cov}(\mathbf{y}) =
\mathrm{diag}\\V(\boldsymbol{\mu}).

\sigma\_{0,d}^2 is fitted per particle class (cells, beads); \kappa_d is
shared. The cross-over is \mu^\times_d = \sigma\_{0,d}^2\\\kappa_d.

### Fitting

For each population p (a control, an unstained sample, a bead negative)
with design \mathbf{X}\_p (spectra, variant basis, AF rows), the
leftover is \mathbf{e} = (\mathbf{I} - \mathbf{H}\_p)\\\mathbf{y},
\mathbf{H}\_p =
\mathbf{X}\_p^\top(\mathbf{X}\_p\mathbf{X}\_p^\top)^{-1}\mathbf{X}\_p.
With independent detector noise,

\mathrm{Var}(e_d) = \sum\_{d'} \left\[(\mathbf{I} -
\mathbf{H}\_p)\circ(\mathbf{I} -
\mathbf{H}\_p)\right\]\_{dd'}\left(\sigma\_{0,d'}^2 +
\frac{\mu\_{d'}}{\kappa\_{d'}}\right),

linear in the unknowns \sigma\_{0,d}^2 and g_d = 1/\kappa_d. Each slice
b of each population gives a robust variance (squared normalised MAD)
per detector at mean signal \bar{\mu}\_b. All slices of all populations
are fitted together by non-negative least squares on the relative error,
weighted by events per slice, with two IRLS passes and two rounds of
restandardisation. \sigma\_{0,d}^2 is clamped above at the lowest
variance a slice shows (plus one sampling SD) and below at 1% of the
median, with a flag.

### Calibration

On held-out events, per detector d and intensity tranche t,

\rho\_{dt} =
\frac{\widehat{\mathrm{SD}}(e_d)\_{\text{observed}}}{\mathrm{SD}(e_d)\_{\text{predicted}}},
\qquad \text{in band} \iff 0.8 \le \rho\_{dt} \le 1.25 .

### M2pg

With the AF fixed at k\\\mathbf{a}\_j (from per-cell AF), let
\tilde{\mathbf{y}} = \mathbf{y} - k\\\mathbf{a}\_j. Each round t sets

\boldsymbol{\mu}^{(t)} = \mathbf{S}^\top\max\\\left(\mathbf{x}^{(t-1)},
0\right) + k\\\mathbf{a}\_j, \qquad \mathbf{W} = \mathrm{diag}\\\left(1
/ V(\boldsymbol{\mu}^{(t)})\right),

with a detector at the ceiling given 10^{-6} of the event’s median
weight, and the positivity ridge

R_g = \frac{\lambda\\\omega_g}{\tau_g^2}, \qquad \omega_g =
\mathrm{erfc}\\\left(\frac{\max(x^{(t-1)}\_g,
0)}{\sqrt{2\\\tau_g^2}}\right),

so \omega_g = 1 at or below zero and falls towards 0 as x_g clears its
negative. The penalised weighted least-squares solution is

\mathbf{x}^{\mathrm{pen}} =
\mathbf{N}\\\mathbf{S}\mathbf{W}\tilde{\mathbf{y}}, \qquad \mathbf{N} =
\left(\mathbf{S}\mathbf{W}\mathbf{S}^\top + \mathbf{R}\right)^{-1},

and each fluorophore is reported with its own ridge removed
(Sherman-Morrison),

x_g = \frac{x^{\mathrm{pen}}\_g}{1 - R_g N\_{gg}},

so the prior acts on fluorophore g only through its effect on the
others. Two rounds are run, the first starting from the per-cell AF
solution. With \lambda = 0 this is weighted least squares with per-cell
weights; with \mathbf{W} = \mathbf{I} and \lambda = 0 it is OLS.

**Width of the negative.** With AF,

\tau_g^2 = \mathrm{var}^{\mathrm{env}}\_g(k_1) + \sum_f
\Sigma^{\mathrm{SS}}\_{fg}\\\max\\\left(x^{(0)}\_f, 0\right),

the profile’s envelope at the mean-AF amount plus the spillover spread
(settled, when current) at the mean-AF position. Without AF, the noise
fit’s OLS variance of the negatives plus the first-pass spread at the
OLS position.

**Without an AF prior,** the AF spectrum is chosen by the
positivity-weighted choice on events, spectra and AF scaled by one
weight per detector for the sample (1 / V of the median raw signal), and
k is solved with \mathbf{x} as an extra column; events whose AF comes
out negative are solved without it.

**Shape allowances.** With an AF shape bend or variant terms, the
event’s detector covariance becomes \mathbf{V}\_{\mathrm{eff}} =
\mathrm{diag}\\V(\boldsymbol{\mu}) + \mathbf{E}^\top\mathbf{T}\mathbf{E}
and \mathbf{W} = \mathbf{V}\_{\mathrm{eff}}^{-1} by the Woodbury
identity,

\mathbf{V}\_{\mathrm{eff}}^{-1} = \mathbf{V}^{-1} -
\mathbf{V}^{-1}\mathbf{E}^\top\left(\mathbf{T}^{-1} +
\mathbf{E}\mathbf{V}^{-1}\mathbf{E}^\top\right)^{-1}\mathbf{E}\mathbf{V}^{-1}.

### Spillover spread and its settling

For a control of dye f, the events bright for f (own abundance above 2%
of its 99th percentile, at most 20,000) are cut into 20 quantile bins of
their abundance x. Per bin and target g, the variance v\_{bg} is the
squared normalised MAD, and

v\_{bg} \approx \alpha_g + \Sigma^{\mathrm{SS}}\_{fg}\\\bar{x}\_b

is fitted by non-negative least squares with weights 1 / v\_{bg}, so dim
and bright bins count alike. In the first pass the controls are unmixed
by a low-rank least-squares fit (the Residual Model, Cai et al., 2026);
in round n of settling, by M2pg with
\boldsymbol{\Sigma}^{\mathrm{SS},(n-1)}. Settling stops when

\mathrm{median}\_{f,g:\\ \Sigma^{(n)}\_{fg} \> 0}\\
\frac{\left\|\Sigma^{\mathrm{SS},(n)}\_{fg} -
\Sigma^{\mathrm{SS},(n-1)}\_{fg}\right\|}{\Sigma^{\mathrm{SS},(n)}\_{fg}}
\< 0.01,

the median over every fitted entry of the element-wise relative change,

or after 8 rounds. A row that moves against its previous direction in
more than half of its targets is updated as \boldsymbol{\Sigma}^{(n)}
\leftarrow \tfrac{1}{2}\left(\boldsymbol{\Sigma}^{(n-1)} +
\boldsymbol{\Sigma}^{(n)}\right) from then on.

### References

- Cai X et al. (2026). Residual Model for unmixed spread prediction in
  spectral flow cytometry. *bioRxiv* 2026.01.27.701929.
- Futamura K, Sekino M, Hata A, Ikebuchi R, Nakanishi Y, Egawa G,
  Kabashima K, Watanabe T, Furuki M, Tomura M (2015). Novel
  full-spectral flow cytometry with multiple spectrally-adjacent
  fluorescent proteins and fluorochromes and visualization of in vivo
  cellular movement. *Cytometry A* 87(9):830-842.
  [doi:10.1002/cyto.a.22725](https://doi.org/10.1002/cyto.a.22725)
- Konecny AJ, Mage PL, Tyznik AJ, Prlic M, Mair F (2024). OMIP-102:
  50-color phenotyping of the human immune system with in-depth
  assessment of T cells and dendritic cells. *Cytometry A*
  105(6):430-436.
  [doi:10.1002/cyto.a.24841](https://doi.org/10.1002/cyto.a.24841)
- Nolan JP, Condello D, Duggan E, Naivar M, Novo D (2013). Visible and
  near infrared fluorescence spectral flow cytometry. *Cytometry A*
  83(3):253-264.
  [doi:10.1002/cyto.a.22241](https://doi.org/10.1002/cyto.a.22241)
- Novo D, Gregori G, Rajwa B (2013). Generalized unmixing model for
  multispectral flow cytometry utilizing nonsquare compensation
  matrices. *Cytometry A* 83(5):508-520.
  [doi:10.1002/cyto.a.22272](https://doi.org/10.1002/cyto.a.22272)
- Mage PL, Konecny AJ, Mair F (2026). Measurement and prediction of
  unmixing-dependent spreading due to collinearity in spectral flow
  cytometry. *Cytometry A* 109(6):436-455.
  [doi:10.1002/cyto.a.70044](https://doi.org/10.1002/cyto.a.70044)
