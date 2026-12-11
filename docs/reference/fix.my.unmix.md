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
when it passes every gate: a plausible size (a detector may at most
double, or gain 0.3% of the peak), no autofluorescence-like change, no
worse conditioning, less leakage into the channels its cells are
negative for, no second marker taken into the row (co-expression gate),
and a lower residual on its own events held out from the fit (restricted
residual gate). Phase one's own row, and for a tandem its row with only
the parent fraction changed, are tried when the re-measured row fails a
gate that says nothing against the row itself.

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
by least squares).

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
  `FALSE`), `smooth.rounds` (default 10), `smooth.mode` (`"damped"`, or
  `"consensus"` to keep only the corrections the rounds agree on).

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

Four settings, off by default, put a graded answer in the place of a yes
or no. `stable.draws`: every subsample and split of the events follows
one fixed random order of the events, so a set that gains or loses an
event keeps the rest of its subsample. `glasso.share`: a pair's
agreement with the joint lasso is scaled by the share of the lasso's
fits (on all events and on each half, at the chosen penalty and its two
neighbours) that keep the pair. `eligibility.ramp`: a pair's coverage,
rise and span tests scale its trust along a ramp from `eligibility.low`
(default 0.5) to `eligibility.high` (default 2) times each cut, where
otherwise a pair below a cut is refused. `hypernegative.graded`: where
the hypernegative weight lets only part of a coefficient through, the
coefficient stays whole and its trust is multiplied by that part.

## See also

[`set.model.corrections()`](https://drcytometer.github.io/AutoSpectral/reference/set.model.corrections.md),
[`unmix.corrected()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.corrected.md)
