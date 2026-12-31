# 19 Spectral Correction (Fix My Unmix)

Spectral Correction repairs small errors in the reference spectra using
the fully stained sample itself, on the principle that cells negative
for a marker must read zero for it. It is the same method as
Honeychrome’s Spectral Correction, ported to R: on the same events it
gives Honeychrome’s spillover matrix to within rounding, and the same
accepted rows and gate decisions.

## The problem it solves

Unmixing splits each cell’s light into one value per dye, using a
reference spectrum for every dye. Those references usually come from
single-stained controls, often beads. If a reference is slightly wrong
for the stained sample (a bead does not emit quite like a stained cell,
a tandem has broken down more in the sample than in the control tube, a
control was too dim), part of one dye’s light is credited to another.

On a plot of dye A against dye B, this shows as a skew: cells bright for
A but truly negative for B drift up or down in B as A gets brighter. A
drift below zero is hypernegative spread, and it has no biological
explanation.

![A reference error in dye A skews A-positive cells below zero in dye
B](figures/Correction/skew_from_reference_error.png)

A reference error in dye A skews A-positive cells below zero in dye B

Single-stained controls cannot reveal every such error. A control is
only compared with itself, and an error that is itself a blend of the
other dyes’ spectra (“in the span” of the panel) leaves no trace in the
control’s residual. It still skews the populations of a fully stained
sample. In large panels, most of any reference error lies in that span.

![The panel's span: the part of an error in dye A that dye B can absorb
leaves no residual](figures/Correction/in_span_geometry.png)

The panel’s span: the part of an error in dye A that dye B can absorb
leaves no residual

That skew in the stained sample is where Spectral Correction starts.
Each candidate correction is then tested against further evidence: a
joint fit across all dyes, the share of the dye’s cells that actually
lie on the skew, whether cells would be pushed below zero, how large a
change the control’s own variation makes plausible, and a fresh
measurement of the dye’s spectrum from the raw detector values.

Skew is not the same as the tilt of a negative population. Between two
dyes with similar spectra, the negatives of one spread diagonally around
zero as the other gets brighter. That is unmixing noise, not reference
error, and the method is built not to mistake one for the other.

## How it works, in outline

The method works in two phases. Phase one measures the skew between
every pair of dyes and turns it into a correction, as far as the
evidence supports it. Phase two re-measures the spectrum of each dye
phase one changed, from the raw detector values of the cells it
dominates, and judges it by a set of gates. A spectrum that passes them
is adopted, one that narrowly misses some of them is taken in part, and
the rest are refused. The whole run is repeated in rounds on fresh
halves of the cells, and the spectra move part of the way toward each
round’s result.

1.  **Remove autofluorescence.** Every cell is unmixed with its own AF
    spectrum from its sample’s AF profile (see [Per-Cell
    Autofluorescence](https://drcytometer.github.io/AutoSpectral/articles/10_Single_Cell_AutoFluorescence.md)),
    so cell-to-cell AF is not mistaken for dye error. Any remaining
    trend of each dye with the cells’ AF amount, measured on the
    unstained sample, is taken out too. Every cell sample, and every
    cell unstained sample, needs an AF profile: without one its
    autofluorescence would be read as dye error, so the correction stops
    and names the file. Bead samples are unmixed without AF.

![Synthetic sample: one average AF spectrum against each cell's best AF
spectrum from the
library](figures/Correction/per_cell_af_background.png)

Synthetic sample: one average AF spectrum against each cell’s best AF
spectrum from the library

2.  **Phase one: measure the pairwise skews.** For each dye (the
    source), take the cells clearly positive for it. For every other dye
    (the target), fit a robust line through those of them that are
    negative for the target. The slope of that line is the leftover
    spillover from source into target.
3.  **Weigh each slope.** Each slope earns a trust between 0 and 1 from
    how precise it is, how plausible it is given the controls, how many
    cells carry it, whether a joint fit over all dyes agrees, what share
    of the source’s cells actually lie on it, and whether the correction
    would push cells below zero.
4.  **Take a cautious step and repeat.** The correction applied is slope
    × trust, so doubtful slopes barely move anything, and any change
    larger than the plausibility box allows is held back. Phase one
    repeats, up to 20 times, until the trusted slopes have settled.
5.  **Phase two: re-measure the spectrum.** For each dye phase one
    changed, the spectrum is measured afresh from the raw detector
    values of the cells that dye dominates, fitted jointly with the
    other dyes present on those cells. The new spectrum then has to get
    through the gates below; one that narrowly misses certain gates is
    moved part of the way.
6.  **Average over rounds.** The whole run is repeated in 10 rounds,
    each on a fresh random half of the cells. Each corrected row moves
    part of the way toward each round’s answer, so the noise of one draw
    averages out. From round 6, once the rows the gates accepted have
    settled, phase two’s gates are lifted so that corrections the gates
    held back early can be taken; the plausibility box stays, with a
    graded edge. A dye whose rounds disagree is held nearer its
    single-stained control (see [Agreement between
    rounds](#agreement-between-rounds)).

![Phase two: the dye's spectrum re-measured from the cells it dominates
(synthetic)](figures/Correction/phase_two_remeasure.png)

Phase two: the dye’s spectrum re-measured from the cells it dominates
(synthetic)

The figures on this page use synthetic data (a 40-detector instrument
with Gaussian dye spectra, two AF types and photon noise) unless their
caption says otherwise; they were made with Honeychrome’s implementation
of the same method.

## Measuring each skew

Each skew is measured as the slope of a robust straight line, fitted
only to the cells that carry the evidence and pinned to the centre of
the cells negative for the source.

**Only clearly positive cells set the slope.** A cell counts as clearly
positive for the source dye when it is:

- above the unstained sample’s 95th percentile × 1.3, widened by 3 times
  the noise expected in that cell from the other dyes it carries (from
  each control’s spread, measured both per unit of brightness and per
  unit of brightness squared);
- above the upper edge of the stained sample’s own negative population
  for that dye, so that the tilted negatives of a similar dye cannot
  pose as positives;
- dominated by the source: the source is its brightest dye relative to
  each dye’s range, so a cell that only looks positive through another
  dye’s error is not used.

![Clearly positive cells: above both cut-offs and dominated by the
source (synthetic)](figures/Correction/clearly_positive.png)

Clearly positive cells: above both cut-offs and dominated by the source
(synthetic)

**The negatives fix the starting point, not the angle.** The line is
forced through the centre of the cells negative for the source. Those
cells are far more numerous, but their scatter comes from other dyes and
AF, not from this pair, so letting them into the fit would swamp a small
positive population.

![The bulk fixes the starting point; the positives set the slope
(synthetic)](figures/Correction/anchor_and_positives.png)

The bulk fixes the starting point; the positives set the slope
(synthetic)

**A Huber fit ignores stragglers.** Ordinary least squares lets a
handful of odd cells pull the line. A Huber fit treats cells within
1.345 robust standard deviations of the line normally and gives cells
further out a weight that shrinks with their distance.

![Huber regression down-weights stragglers
(synthetic)](figures/Correction/huber.png)

Huber regression down-weights stragglers (synthetic)

**Target-negative cells are chosen in a band around the current line.**
The first pass uses an upper cut-off only, so a large negative skew can
be found. Later passes keep cells inside a band around the current line,
so the dye’s own cell-to-cell variation is trimmed equally on both
sides. Membership is re-decided up to 3 times. At most 20,000 events are
used per fit.

![An upper cut-off alone steepens the slope; a band around the line does
not (synthetic)](figures/Correction/band_around_line.png)

An upper cut-off alone steepens the slope; a band around the line does
not (synthetic)

**Refused pairs get a second look.** A pair whose slope cannot be
measured, or where fewer than 10% of the source’s bright cells are
negative for the target, would normally be left alone. But a large skew
can itself lift the source’s cells above the target’s cut-off and hide
the evidence. For such a pair, if at least 40% of the source’s cells lie
within 2 noise SDs of one line through zero (with a slope between 0.02
and 0.5), the fit is started from that line.

**A second, binned measurement checks the first.** The positive cells
are split into 10 brightness bins. A line through the 5th percentile of
target-negative cells in each bin (the lower envelope, moved back to the
bin’s centre by its own spread) is compared with a line through each
bin’s median. Co-expression of the target lifts the median but not the
envelope, so a large gap between the two flags biology rather than
spectral error.

![Co-expression lifts the median, not the corrected lower envelope
(synthetic)](figures/Correction/envelope_vs_median.png)

Co-expression lifts the median, not the corrected lower envelope
(synthetic)

## The lasso: a second opinion from all dyes at once

A pairwise slope looks at two dyes at a time. If dye C truly spills into
the target and C is often on the same cells as the source, the
source-to-target slope can borrow C’s spillover. The lasso fits each
target channel against every other dye at once, so each dye is credited
only with what it explains that no other dye does.

40 penalty strengths are tried; the cells are split in two, the model
fitted on one half and scored on the other and vice versa, and the
sparsest model that gives up no more than 5% of the best achievable
improvement is chosen. The dyes it selects are refitted without the
penalty, to remove its shrinkage. The lasso never corrects anything
itself: it cuts the trust of any pairwise slope it does not confirm.

## Trust

Trust starts at 1 and is multiplied by each factor below. A slope that
fails any of the basic requirements (enough cells, a fit possible, at
least 10% of the brightest third of source cells negative for the
target, slope no larger than 0.5, a visible rise, a wide enough
brightness range) gets trust 0.

| Factor | Rule | Guards against |
|----|----|----|
| Precision against expectation | prior ÷ (prior + standard error²); the prior is how much spillover the controls’ own variation could produce in this pair | Noisy slopes in unexpected directions |
| Source evidence | Clearly positive cells beyond the unstained sample’s rate: weight 0 below 200, rising smoothly to 1 at 400 | Rare populations and noise tails posing as a population |
| Envelope against median | If the two binned slopes disagree by more than 0.5, trust × 0.5 ÷ disagreement | Co-expression |
| Lasso agreement | 1 − \|pairwise − lasso\| ÷ (\|pairwise\| + \|lasso\|) | A slope borrowed from a third dye |
| Proportion check | The share of the source’s dominated cells within 2 noise SDs of the skew: trust 0 below 20%, rising to full at 40% | A skew carried by a sub-population (co-expression of the target on some of the source’s cells) rather than by every cell |
| Hypernegative weight | How much the correction would increase the share of the source’s cells more than 2 noise SDs below zero in the target, judged on each cell’s own noise | Corrections that create below-zero cells |

![Spectral error puts every cell on the line; co-expression puts only
some of them there](figures/Correction/line_test.png)

Spectral error puts every cell on the line; co-expression puts only some
of them there

![The hypernegative weight, and the majority line a tandem's cells lie
on in its parent's channel](figures/Correction/hypernegative_weight.png)

The hypernegative weight, and the majority line a tandem’s cells lie on
in its parent’s channel

**The plausibility box.** After every step, any part of a dye’s implied
spectrum change that is larger than the controls make plausible is taken
back out: each detector may change by its own value or 0.3% of the peak,
whichever is larger (a detector may at most double). In phase two, a dye
with more than half of its change outside the box is moved only part of
the way, less the more lies outside. For a tandem, the coefficient into
its parent dye (PE-Cy7 into PE, say) is left free, since tandem
breakdown can genuinely move a lot of signal there.

![The plausibility box around a reference
spectrum](figures/Correction/plausibility_box.png)

The plausibility box around a reference spectrum

Phase one stops when every slope trusted at 0.05 or more has changed by
less than 0.003 twice in a row, when progress stalls, or after 20
iterations.

## Phase two: is the re-measured spectrum accepted?

Only dyes whose phase-one change was meaningful are re-measured; fixed
dyes (for example FlowCode tags) are never changed. The new spectrum is
fitted from the raw detector values of the cells the dye dominates,
binned by abundance, jointly with the other dyes present on those cells
(any dye positive on at least 2% of them). It is judged by these gates:

| Gate | Pass rule | Guards against |
|----|----|----|
| Explained | At the brightest bin, the fit reproduces 80 to 120% of the measured signal | A fit that misses or invents signal |
| Fit | Leftover error at most 3% of the signal | Poor fit or curvature |
| Offset | Fitted baseline at most 3% of the brightest signal, and not pointing opposite the new spectrum | Uncorrected or over-subtracted background |
| Clipping | At most 15% of the fitted spectrum negative and clipped | An unstable fit |
| Angle | New spectrum within 30° of the current one | Wholesale replacement rather than repair |
| Background | Cells with no dominant dye average at most 10% of the brightest signal | Unreliable background subtraction |
| Collinearity | Variance inflation factor at most 500 | A dye other dyes almost duplicate on these cells |
| Peak shift | If the peak detector moves, the new peak has at least 70% of the old peak’s value | A spectrum jumping to another detector |
| Plausibility | The change stays in the plausibility box | A dye taking up AF or a co-expressed dim marker |
| Conditioning | The panel’s condition number rises by no more than 5% | Making the dyes harder to separate |
| Leakage | In the dye’s own cells, the signal in channels they are negative for must fall | Pushing the dye’s light into other dyes |
| Co-expression | Any part of the change that looks like another dye present on these cells (0.3% of the peak or more) is taken out, unless at least 40% of the dye’s cells lie on that dye’s line | A second marker taken into the dye’s spectrum |
| Restricted residual | On the dye’s own cells held out from the fit (5 folds), the residual must fall, judged at 3 standard errors | A change that fits the training cells but not the dye |

![The restricted residual gate on held-out
cells](figures/Correction/restricted_residual_gate.png)

The restricted residual gate on held-out cells

When the re-measured spectrum fails a gate that says nothing against
phase one’s own result (leakage, conditioning, no fit, a fit that was
not joint), phase one’s row is tried instead; for a tandem, its row with
only the parent fraction changed is tried too.

**Four of the gates are graded.** With a hard cut, a dye close to the
cut is corrected in full in one run and not at all in the next. The fit,
offset, plausibility and leakage gates therefore scale the step instead
(`gate.ramp`, default 2):

- **Fit, offset and plausibility:** the whole step up to the cut, none
  at twice the cut, and a smooth fall between. A fit with 4.5% leftover
  error (1.5 times its cut) moves the dye 37% of the way. For
  plausibility the cut is half of the change lying outside the box.
- **Leakage:** the whole step where leakage falls by 10% or more, none
  where it does not fall.

The dye moves the product of the four shares of the way to its new
spectrum. The other gates still pass or refuse. A higher `gate.ramp`
takes more of a spectrum that misses a gate; 0 brings back the hard
cuts.

## Agreement between rounds

Each round measures a dye’s spectrum on its own random half of the
cells. Where the rounds agree, the correction is well measured and is
kept almost whole. Where they scatter, it is mostly noise, and the dye
is held nearer its single-stained control.

The share kept is the shrink trust: the size of the averaged correction
against its uncertainty between rounds (`row.shrink.trust`, default 5).
A trust near 1 keeps the correction and one near 0 keeps the control’s
spectrum. A higher `row.shrink.trust` stays closer to the controls; 0
turns it off. A dye moved in fewer than two rounds has no such measure
and is not held back, nor is a tandem whose breakdown was read from the
line most of its cells lie on. Runs with different seeds agree better
with it on.

## Running it

### With the app or run.autospectral()

Spectral Correction is a stage of the run, between the preparation and
the unmixing. It works on **correction groups**: sets of fully stained
files corrected together, each then unmixed with its group’s corrected
spectra. Bead files and the unstained samples are never in a group.

- **In the app**, set it up on the **Spectral correction** page before
  the run: turn on **Correct the spectra in this run** and tick the
  fully stained samples, corrected as one group or each sample folder on
  its own. Start on the Run page then stops after the correction stage,
  and the Spectral correction page shows each group’s corrected rows,
  the spectra before and after, and an Active tick per row: unticked
  rows keep their base spectrum. Start again unmixes with the corrected
  spectra. See [the app
  guide](https://drcytometer.github.io/AutoSpectral/articles/AutoSpectral_App.md).
- **In R**, `run.autospectral( correction = )` takes `"table"` (the
  default: the sample table’s `correction.group` column; nothing is
  corrected if none is set), `"all"`, `"folder"` or `"none"`, with
  `correction.args` for the settings. The ticks are kept in
  `corrections_active.csv` in the run folder.

``` r

run.autospectral(
  control.dir       = control.dir,
  control.def.file  = control.file,
  fcs.dir           = "./Raw/Samples",
  asp               = asp,
  output.dir        = "AutoSpectral_run",
  unstained.samples = unstained.samples,
  af.assignment     = af.assignment,
  correction        = "all"
)
```

### Step by step

With a prepared model (see the [Scripted
Workflow](https://drcytometer.github.io/AutoSpectral/articles/01_Automated_Spectral_Workflow.md)):

``` r

# correct each correction group of the model's sample table and store it
model <- set.model.corrections( model, asp, control.dir = control.dir,
                                control.def.file = control.file,
                                groups = list( Lung = c( "./Raw/Samples/A2 Lung_Slow.fcs" ) ) )

# leave one corrected row at its base spectrum
model <- set.correction.active( model, group = "Lung", fluorophore = "PE-Cy7", active = FALSE )

# unmix the group's files with its active corrected rows
unmix.folder( fcs.dir = "./Raw/Samples", asp = asp, model = model, use.corrections = TRUE )
```

[`unmix.corrected()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.corrected.md)
does both in one call: it puts the folder’s files in correction groups,
corrects them and unmixes them.
[`fix.my.unmix()`](https://drcytometer.github.io/AutoSpectral/reference/fix.my.unmix.md)
runs the correction itself on given files and returns the corrected
spectra and every log, without storing anything in the model.

The base spectra are never overwritten. The corrections are kept in the
model’s `corrections` part, per group, with an active flag per row and
the spillover spread measured again on the controls under the group’s
corrected spectra. Unmixed files record the group they were corrected
with in their keywords (`UNMIXINGSETTINGS`: `corrections=<group>`).

### Settings worth changing

| Setting | Default | Effect |
|----|----|----|
| `spread.kappa` | 3 | How many noise SDs a cell must clear to count as clearly positive (2 to 4). |
| `unstained.threshold` | 0.95 | The unstained sample’s quantile for the positivity threshold (0.95 to 0.99). |
| `unstained.margin` | 1.3 | Factor on that threshold (1.3 to 2). |
| `plausibility.floor` | 0.003 | Smallest change of a detector always allowed, as a fraction of the peak (0.003 to 0.01). |
| `shared.direction` | `FALSE` | Shrink coefficients that unrelated dyes share (a sign of co-expression). |
| `gate.ramp` | 2 | How far past its cut a graded gate still lets part of the step through (1.5 to 3, 0 for hard cuts). Higher takes more of a spectrum that misses a gate. |
| `row.shrink.trust` | 5 | How strongly a dye the rounds disagree on is held at its control (0 to 16, 0 for off). Higher stays closer to the controls. |
| `smooth.rounds`, `smooth.mode` | 10, `"damped"` | Rounds, and `"consensus"` to keep only the corrections the rounds agree on. |
| `max.events` | 400,000 | Events per group, an equal share from each file. |
| `gating` | `"automated"` | Events used: `"automated"` removes doublets and events at the scatter maxima; `"none"` uses every event; or a `flow.control` for its own gates. Set it in [`fix.my.unmix()`](https://drcytometer.github.io/AutoSpectral/reference/fix.my.unmix.md); a run and [`set.model.corrections()`](https://drcytometer.github.io/AutoSpectral/reference/set.model.corrections.md) use the gating the spillover spread was measured in. |
| `fixed.fluorophores` | none | Dyes never corrected (they still count as targets). |

Pass them as `settings = list( spread.kappa = 4 )` (with
`correction.args = list( settings = ... )` in
[`run.autospectral()`](https://drcytometer.github.io/AutoSpectral/reference/run.autospectral.md)),
or set the main ones on the app’s Spectral correction page. `max.events`
and `fixed.fluorophores` are arguments of their own, not part of
`settings`. Honeychrome’s other Spectral Correction settings are
available under their names with dots, except a few experimental ones
that are off there; see
[`?fix.my.unmix`](https://drcytometer.github.io/AutoSpectral/reference/fix.my.unmix.md).

### What it will not fix

- Dyes with fewer than 200 clearly positive cells beyond the unstained
  sample’s rate are left alone.
- A target expressed on most of a source’s bright cells is
  indistinguishable from spillover, so that pair is not corrected.
- Changes much larger than the plausibility box allows are held back to
  about the size of the box, even if real.
- Pairs with very similar spectra can turn a small slope into a large
  spectrum change; the gates limit this but do not remove it.
- Better controls remain the most reliable fix: cells rather than beads
  where possible, beads designed to match cell spectra, or CD45
  bispecific capture (Zambidis et al., 2026), and careful handling of
  tandems so that the controls and the samples see the same light and
  time.

![OMIP-102 (Konecny et al., 2024) on a FACSDiscover S8: dye pairs before
and after Spectral Correction, with the spectra before and after
(Honeychrome, which shares this
method)](figures/Correction/before_after_OMIP102.png)

OMIP-102 (Konecny et al., 2024) on a FACSDiscover S8: dye pairs before
and after Spectral Correction, with the spectra before and after
(Honeychrome, which shares this method)

### Limits of this version

- The default gating removes doublets and events at the scatter maxima,
  but does not select a cell population such as lymphocytes by scatter.
- In R, a group’s unstained sample follows the group’s AF profiles
  unless you name one; only the app matches it by scatter.
- With corrected spectra, the noise model, settled spread, AF shape
  bends and variant terms are used as they were learnt on the base
  spectra; the AF envelopes and AF priors are measured again.

## Mathematical formulation

### Notation

| Symbol | Meaning |
|----|----|
| \mathbf{a} | An event’s unmixed abundances under the current spectra (per-cell AF removed) |
| \mathbf{M} | Spillover matrix, unit diagonal; \mathbf{u} = \mathbf{a}\mathbf{M}^{-1} the compensated abundances |
| s,\\ t | Source and target dyes |
| \theta_t | Flat positivity threshold of t from the unstained sample |
| \ell\_{st},\\ q\_{st} | Spread of s into t per unit of brightness and per unit squared, from the controls |
| \tau^2_t | Variance of t in the unstained sample |

### Boundaries and noise

The per-event upper boundary for dye t is

T_t = 1.3\\\theta_t + \kappa \sqrt{\sum_s \ell\_{st}\\u_s^+ + \sum_s
q\_{st}\\(u_s^+)^2}, \qquad \kappa = 3,

and the noise SD of an event of source s at brightness x in target t is

\sigma\_{st}(x) = \sqrt{\tau^2_t + \ell\_{st}\\x + q\_{st}\\x^2}.

Before the boundaries are set, each dye’s trend with the events’ AF
amount k, measured on the unstained events, is removed: u_t \leftarrow
u_t - \beta_t\\(k - \tilde{k}).

### Pair slopes

For source s and target t, with P the source’s clearly positive,
dominated events negative for t and c the robust centre of the
source-negative bulk, the slope is the Huber M-estimate

\hat{m}\_{st} = \arg\min_m \sum\_{i \in P}
\rho\_{1.345}\\\left(\frac{(u\_{it} - c_t) - m\\(u\_{is} -
c_s)}{\hat{\sigma}}\right),

with P re-decided as the events within a band around the current line,
up to 3 times. The binned check fits e_b = \tilde{q}\_{0.05}(u_t \mid
\text{bin } b) + \Delta_b, the 5th percentile moved back by the bin’s
spread, and a median line; their disagreement \delta =
\|\hat{m}\_{\mathrm{env}} - \hat{m}\_{\mathrm{med}}\| /
\max(\|\hat{m}\_{\mathrm{env}}\|, \|\hat{m}\_{\mathrm{med}}\|).

### Trust and the step

w\_{st} = \underbrace{\frac{\pi^2\_{st}}{\pi^2\_{st} +
\mathrm{se}^2\_{st}}}\_{\text{precision}} \cdot \underbrace{r(n_s; 200,
400)}\_{\text{evidence}} \cdot \min\\\left(1, \frac{0.5}{\delta}\right)
\cdot \left(1 - \frac{\|\hat{m} -
\hat{m}^{\mathrm{lasso}}\|}{\|\hat{m}\| +
\|\hat{m}^{\mathrm{lasso}}\|}\right) \cdot r(p\_{st}; 0.2, 0.4) \cdot
h\_{st},

with \pi^2\_{st} the spillover the controls’ spectral variation could
produce in the pair, r(\cdot; a, b) a smooth step from 0 at a to 1 at b,
p\_{st} the share of the source’s cells within 2\sigma\_{st} of the line
u_t = \hat{m}\\u_s, and h\_{st} the hypernegative weight: the increase,
in binomial standard errors, of the share of the source’s cells with u_t
/ \sigma\_{st}(u_s) \< -2 after the correction over before, mapped to 1
below 2 and 0 above 5. The step is

\mathbf{M} \leftarrow \mathbf{M} + (\mathbf{W} \circ
\hat{\mathbf{E}})\\\mathbf{M},

rows rescaled to a unit diagonal, and each implied spectrum change
\Delta\mathbf{s}\_f held in the plausibility box \|\Delta s\_{fd}\| \le
\max(s\_{fd}, 0.003).

### Phase two

For dye f, the events it dominates are binned by abundance, and the
background-subtracted raw signal is regressed jointly on the abundances
of the dyes present,

\bar{\mathbf{y}}\_b = \beta_0 + \sum\_{g \in \mathcal{G}}
\bar{x}\_{bg}\\\mathbf{s}\_g + \varepsilon_b,

with \mathbf{s}\_f the re-measured spectrum, peak-normalised. The
restricted residual gate compares, on held-out events of f (5 folds),
the residual of the joint fit with the new and the current
\mathbf{s}\_f, accepting when the decrease is at least 3 standard
errors.

A graded gate with value v and cut c allows the share

g(v) = 1 - t^2\\(3 - 2t), \qquad t = \min\\\left(1, \max\\\left(0,
\frac{\log(v / c)}{\log \gamma}\right)\right), \qquad \gamma = 2,

with c = 0.03 for the fit and the offset and 0.5 for the share of the
change outside the plausibility box. For leakage L before and L' after,
t = (L'/L - 0.9)/0.1, held between 0 and 1. The candidate becomes
\mathbf{s}\_f + G\\(\mathbf{s}\_f^{\mathrm{new}} - \mathbf{s}\_f), with
G the product of the four shares, and is refused where a share is 0.

### Rounds

Round r draws a fresh half of the events, unmixes them with the current
spectra and runs both phases. An accepted row moves

\mathbf{s}\_f \leftarrow \mathbf{s}\_f + \frac{1}{n_f +
1}\left(\mathbf{s}\_f^{(r)} - \mathbf{s}\_f\right),

n_f the steps the row has already taken, so each row is the running mean
of the rounds that accepted it. From round 6 phase two’s gates are
lifted, and the plausibility box is kept with a graded edge.

The spectrum the next round starts from, and the result, is held toward
the control spectrum \mathbf{s}\_f^{(0)}:

\mathbf{s}\_f^{\mathrm{kept}} = \mathbf{s}\_f^{(0)} +
\omega_f\\(\mathbf{s}\_f - \mathbf{s}\_f^{(0)}), \qquad \omega_f =
\frac{\lVert \mathbf{s}\_f - \mathbf{s}\_f^{(0)} \rVert^2}{\lVert
\mathbf{s}\_f - \mathbf{s}\_f^{(0)} \rVert^2 + 5\\E_f},

with E_f the squared standard error of the mean of the rounds’ spectra
\mathbf{s}\_f^{(r)}, summed over the detectors.

### References

- Konecny AJ, Mage PL, Tyznik AJ, Prlic M, Mair F (2024). OMIP-102:
  50-color phenotyping of the human immune system with in-depth
  assessment of T cells and dendritic cells. *Cytometry A*
  105(6):430-436.
  [doi:10.1002/cyto.a.24841](https://doi.org/10.1002/cyto.a.24841)
- Mage PL, Konecny AJ, Mair F (2026). Measurement and prediction of
  unmixing-dependent spreading due to collinearity in spectral flow
  cytometry. *Cytometry A* 109(6):436-455.
  [doi:10.1002/cyto.a.70044](https://doi.org/10.1002/cyto.a.70044)
- Zambidis AE, Siddaramaiah LK, Gray M, Konecny AJ, Prlic M (2026).
  CaptureBody enables accurate unmixing for spectral flow cytometry.
  *Cell Rep Methods* 101571.
  [doi:10.1016/j.crmeth.2026.101571](https://doi.org/10.1016/j.crmeth.2026.101571)
