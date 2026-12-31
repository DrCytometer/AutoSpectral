# Spectral Correction of Reference Spectra From Fully Stained Samples

Corrects reference spectra that are slightly wrong in a way
single-stained controls cannot show, using fully stained samples. A port
of Honeychrome's Spectral Correction; this replaces the 1.x
`fix.my.unmix()`, whose arguments are gone.

**In plain terms.** Cells negative for a marker must read zero in that
marker's channel, whatever else they carry. When a dye's reference
spectrum is a little off (a bead control that does not match the cells,
a tandem that broke down differently in the sample), the dye's bright
cells lean away from zero in other dyes' channels in proportion to their
brightness. Single-stained controls cannot show this, because a control
is only compared with itself. The correction measures those leans,
accepts only those that pass checks built to tell spectral error from a
second marker on the same cells, from autofluorescence and from noise,
and then measures the dyes' spectra again from the stained cells
themselves. With smooth updates (the default) it runs in rounds on fresh
halves of the events, and the spectra move part of the way toward each
round's result, so the noise of one draw is averaged out; from round 6
phase two's gates are lifted so that corrections the gates held back are
taken once the rows they accepted have settled.

**The two phases.** Phase one builds a residual spillover matrix pair by
pair (source dye into target channel): a robust (Huber) line through the
centre of the events negative for the source, fitted on the source's
clearly positive events that are negative for the target. Each slope
earns a trust weight from its standard error, from how many clearly
positive events the source has beyond what the unstained sample gives,
from the agreement of a binned envelope line with a median line
(co-expression), from a joint lasso of the channel over every other dye,
from the share of the source's cells that lie on the lean (proportion
check), and from the share of its cells it would push below zero, judged
on each cell's own noise (hypernegative weight). The step taken is the
trusted part; phase one stops when every trusted coefficient has
settled. Phase two takes each changed dye's spectrum again from the raw
events it dominates
([`extract.raw.signature()`](https://drcytometer.github.io/AutoSpectral/reference/extract.raw.signature.md),
fitted jointly with the dyes present on those events) and adopts it only
when it passes its gates: a plausible size (a detector may at most
double, or gain 0.3% of the peak), no autofluorescence-like change, no
worse conditioning, less leakage into the channels its cells are
negative for, no second marker taken into the row (co-expression gate),
and a lower residual on its own events held out from the fit (restricted
residual gate). Phase one's own row, and for a tandem its row with only
the parent fraction changed, are tried when the re-measured row fails a
gate that says nothing against the row itself. A row that misses some of
the gates by a small margin is moved part of the way instead of being
refused (`gate.ramp`, see Details).

**The maths** (u: compensated abundances; T: per-event boundaries): T =
margin x q(unstained) + kappa sqrt( u+ line + u+^2 square ), with the
line and square terms of each control's spread fitted on the controls
(`fitted.noise`); trust = prior / (prior + se^2) x weights; the step S
\<- S + (trust x E) S, rows rescaled to a unit diagonal and their
back-solved rows held in the plausibility box; the noise SD of an event
in a target channel is sqrt( var_t + line_st x + square_st x^2 ).

The events are read from the files in `gating` (an equal share of
`max.events` from each, seeded), and every event is unmixed by per-cell
AF with its own file's AF profile from the model's sample table (beads
by least squares). A cell file, or a cell unstained sample, without an
AF profile stops the run: autofluorescence left in its events would be
read as spectral error.

## Usage

``` r
fix.my.unmix(
  model,
  fully.stained.sample,
  unstained.sample = NULL,
  asp,
  control.dir = NULL,
  control.def.file = NULL,
  max.events = .SC.MAX.EVENTS,
  seed = .SC.SEED,
  smooth.updates = TRUE,
  fixed.fluorophores = NULL,
  gating = "automated",
  singlet.quantiles = .GATING.SINGLET.QUANTILES,
  remove.doublets = TRUE,
  settings = list(),
  true.spectra = NULL,
  use.rcpp = TRUE,
  threads = NULL,
  verbose = TRUE
)
```

## Arguments

- model:

  An `autospectral.model` with the spectra, the spillover spread and the
  AF profiles of the files (see
  [`prepare.unmixing()`](https://drcytometer.github.io/AutoSpectral/reference/prepare.unmixing.md)).

- fully.stained.sample:

  Character, one or more fully stained FCS files, corrected together.

- unstained.sample:

  Character, the unstained FCS file whose events set the positivity
  thresholds. Default `NULL`: the unstained sample of the AF profile
  most of the events are unmixed with.

- asp:

  The AutoSpectral parameter list.

- control.dir, control.def.file:

  Optional, the single-stained controls. With them (and `fitted.noise`,
  on by default), each control's spread is fitted in two terms, per unit
  of brightness and per unit of brightness squared, to give each event's
  noise; without them the first-pass spread is used alone.

- max.events:

  Integer, the most events read from the unstained sample, and in total
  from the fully stained samples. Default `400000`.

- seed:

  Integer. Default `42`.

- smooth.updates:

  Logical, run in rounds (see above). Default `TRUE`.

- fixed.fluorophores:

  Character, fluorophores never corrected (for example FlowCode tags).
  They still count as target channels.

- gating, singlet.quantiles, remove.doublets:

  Which events of the fully stained samples, the unstained sample and
  the controls are read, as in
  [`get.spillover.spread()`](https://drcytometer.github.io/AutoSpectral/reference/get.spillover.spread.md):
  `"automated"` (default), the cleaning
  [`get.spectra.automated()`](https://drcytometer.github.io/AutoSpectral/reference/get.spectra.automated.md)
  applies (scatter maxima removed and the Area/Height singlet gate), as
  Honeychrome reads its Singlets gate; a `flow.control` from
  [`define.flow.control()`](https://drcytometer.github.io/AutoSpectral/reference/define.flow.control.md);
  or `"none"`, every event.

- settings:

  Named list of further settings (see Details). The ones worth changing:
  `spread.kappa` (2 to 4, default 3), `unstained.threshold` (0.95 to
  0.99, default 0.95), `unstained.margin` (1.3 to 2, default 1.3),
  `plausibility.floor` (0.003 to 0.01, default 0.003),
  `shared.direction` (shrink coefficients unrelated dyes share, default
  `FALSE`), `gate.ramp` (1.5 to 3, default 2, 0 for off; higher takes
  more of a row that misses a gate), `row.shrink.trust` (0 to 16,
  default 5; higher keeps rows nearer their controls), `smooth.rounds`
  (default 10), `smooth.mode` (`"damped"`, or `"consensus"` to keep only
  the corrections the rounds agree on).

- true.spectra:

  Optional known spectra, for testing: the result reports how far each
  row moved toward them.

- use.rcpp:

  Logical, use AutoSpectralRcpp's kernels when installed. Default
  `TRUE`.

- threads:

  Integer, threads. Default `asp$worker.process.n`.

- verbose:

  Logical. Default `TRUE`.

## Value

A list of class `autospectral.fix`: `spectra` (the panel's rows after
correction), `spectra.corrected` (the model's spectra with the accepted
rows), `accepted` (per fluorophore), `table` (one row per fluorophore
phase one changed or phase two accepted: `fluorophore`, `angle` adopted,
`phase.one.angle`, `result`, `accepted`, `n.events`), `spillover`,
`trust`, the logs (`coefficient.log`, `source.log`, `signature.log`,
`convergence.log`, `smooth.log`), `samples`, `events`, `unstained`,
`pair.noise` and `settings`.

## Details

Every setting of Honeychrome's Spectral Correction is available through
`settings`, under its name with dots (for example `max.angle`,
`hypernegative.rule`); the defaults are Honeychrome's.

Four settings, on by default, put a graded answer in the place of a yes
or no, so that a change in the ninth decimal of the starting spectra no
longer changes the result. `stable.draws`: every subsample and split of
the events follows one fixed random order of the events, so a set that
gains or loses an event keeps the rest of its subsample. `glasso.share`:
a pair's agreement with the joint lasso is scaled by the share of the
lasso's fits (on all events and on each half, at the chosen penalty and
its two neighbours) that keep the pair. `eligibility.ramp`: a pair's
coverage, rise and span tests scale its trust along a ramp from
`eligibility.low` (default 0.5) to `eligibility.high` (default 2) times
each cut, where otherwise a pair below a cut is refused.
`hypernegative.graded`: where the hypernegative weight lets only part of
a coefficient through, the coefficient stays whole and its trust is
multiplied by that part.

`plausibility.ramp` (default 2, 0 for off) acts in the later rounds of
smooth updates, where the gates are lifted (`relax.from`). Under the
gates a detector may change by no more than its plausibility bound. With
the ramp, those later rounds keep the bound in a graded form: a change
up to the bound is kept whole, beyond it the change is brought toward
the bound along an S-curve in the logarithm of its size, and from
`plausibility.ramp` times the bound it is the bound. No row is refused
for the share of its change out of bounds. A second marker on a dye's
cells adds signal where the dye had none, which is the change the ramp
holds back, so less of a co-expressed dye is taken into a corrected
spectrum. `plausibility.ramp.parts` names where those rounds apply the
ramp: `"projection"` (phase one's back-solved rows), `"trial"` (phase
two's candidate rows) and `"step"` (the row after its step). The default
is `c( "trial", "step" )`: with the projection the result is not
reproducible from a start changed in its ninth decimal.

`residual.ramp` (default `FALSE`): in those later rounds the held-out
residual of a row's own events, which the gates use as a yes or no,
scales the row's step instead: no step where the residual does not fall
with the candidate row, the whole step from a fall of `restricted.min.z`
standard errors, an S-curve between.

`gate.ramp` (default 2, 0 for off) grades four of phase two's gates in
the rounds that apply them. Without it a row that misses a gate by any
margin is refused, and one that passes them all is moved the whole step
to its candidate, so a row close to a cut is corrected in one run and
not in the next. With it the gates scale the step. The fit
(`max.resid`), the offset (`max.intercept`) and the share of the change
outside the plausibility box (`plausibility.reject`) each allow the
whole step at their cut and none at `gate.ramp` times it, where the row
is refused, with an S-curve in the logarithm between: with t = log(
value / cut ) / log( `gate.ramp` ), share = 1 - t^2 ( 3 - 2 t ). The
leakage gate allows the whole step where the row's leakage falls to 1 +
`leakage.margin` (0.9) of what it was and none where it does not fall.
The row moves the product of the four shares of the way to its
candidate. The remaining gates still refuse, and the candidates tried
after a refusal are judged without the ramp. The columns `gate.share`
and `gate.shares` of `signature.log` hold the share and the gates that
lowered it.

`row.shrink.trust` (default 5, 0 for off) decides how much of a row's
correction is kept from how well the rounds of smooth updates agree on
it. Every round that moves a row measures it on its own draw of the
events, so the spectra the rounds returned show how uncertain their
average is. The row is held at its control spectrum plus a trust times
the averaged correction, trust = size / (size + `row.shrink.trust` x
error), where `size` is the squared length of the averaged correction
and `error` the squared standard error of the rounds' mean, both summed
over the detectors. A correction many times larger than its uncertainty
is kept almost whole, and one the rounds do not agree on stays near the
control. The rounds of one run share events and each starts from the
last, so they understate how far two runs with different seeds differ;
the multiple of 5 makes up for that. A row moved by fewer than two
rounds, or taken whole from a tandem's majority line, is not shrunk. The
trust of each row is in the `shrink.trust` column of `signature.log`.

With `use.rcpp` and AutoSpectralRcpp installed, two further parts of
phase one run in compiled code: the proportion check and hypernegative
weight of every candidate coefficient (`check.kernel`, the same numbers
as in R) and the joint lasso (`lasso.kernel`, the same to about 1e-13).
`glasso.tol` (default 1e-12) is the duality gap the lasso path is solved
to, as a share of the target's sum of squares: solved this tightly the
path has one solution, so R and the compiled code agree.

## See also

[`set.model.corrections()`](https://drcytometer.github.io/AutoSpectral/reference/set.model.corrections.md),
[`unmix.corrected()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.corrected.md)
