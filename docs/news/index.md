# Changelog

## AutoSpectral 2.0.0

### New features

- Spectral Correction, ported from Honeychrome (frozen at Honeychrome
  `d2d4ae0` with its later changes to `stable_subsample` and
  `glasso_row`, 11 Dec 2026):
  [`fix.my.unmix()`](https://drcytometer.github.io/AutoSpectral/reference/fix.my.unmix.md)
  now corrects reference spectra from fully stained samples exactly as
  Honeychrome’s Spectral Correction does, with its defaults: positivity
  boundaries and per-event noise from each control’s spread in two terms
  (per unit of brightness and per unit squared), the hypernegative check
  as a weight on each event’s own noise, the proportion check, the
  co-expression gate, line starts for refused pairs, the AF trend, the
  plausibility box with a tandem’s parent coefficient free, the joint
  lasso cross-check, phase two’s present dyes, rescue by phase one’s row
  and the tandem parent-fraction row, the restricted held-out residual
  gate, and smooth updates (10 rounds on fresh halves, gates lifted from
  round 6). Every option of Honeychrome’s `FixSettings` is available
  through `settings` (names with dots). Its events are unmixed by
  per-cell AF with each file’s AF profile from the model. On the same
  projected events it gives Honeychrome’s spillover matrix to 2e-16 and
  the same accepted rows and gate decisions over 24 option settings.
  **Breaking:**
  [`fix.my.unmix()`](https://drcytometer.github.io/AutoSpectral/reference/fix.my.unmix.md)
  takes an `autospectral.model` and FCS file paths; the 1.x arguments
  (`flow.control`, `variants`, `bg.mode`, `af.spectra` and the others)
  are gone.
- Spectral Correction has four settings, on by default, that put a
  graded answer in the place of a yes or no (as Honeychrome’s):
  `stable.draws` (every subsample and split of the events follows one
  fixed random order, so a set that gains or loses an event keeps the
  rest of its subsample), `glasso.share` (a pair’s agreement with the
  joint lasso is scaled by the share of the lasso’s fits that keep it),
  `eligibility.ramp` with `eligibility.low` and `eligibility.high` (a
  pair’s coverage, rise and span tests scale its trust along a ramp
  about each cut instead of refusing it), and `hypernegative.graded` (a
  coefficient only partly let through by the hypernegative weight stays
  whole, with its trust scaled by that part). With them a change in the
  ninth decimal of the starting spectra no longer changes the result.
- Spectral Correction follows Honeychrome’s of 15 Dec 2026:
  `plausibility.ramp` (default 2) keeps the plausibility box as a ramp
  in the rounds whose gates are lifted, so less of a co-expressed dye is
  taken into a corrected spectrum (`plausibility.ramp.parts`, default
  phase two’s candidate rows and the row after its step);
  `residual.ramp` (off) scales a row’s step by its held-out residual in
  those rounds; the lasso path is solved to a duality gap (`glasso.tol`,
  default 1e-12). With AutoSpectralRcpp, the candidate coefficients’
  proportion check and hypernegative weight (`check.kernel`) and the
  joint lasso (`lasso.kernel`) run in compiled code, with R’s numbers.
- Spectral Correction holds back a corrected spectrum the rounds of
  smooth updates do not agree on: `row.shrink.trust` (default 5, 0 for
  off, as Honeychrome’s of 21 Dec 2026) keeps each row at its control
  spectrum plus a trust times the averaged correction, the trust read
  from the spread of the spectra the rounds returned (`shrink.trust` in
  `signature.log`). Runs with different seeds agree better. Corrections
  stored in a model or run folder are run again when the default
  settings differ from the ones they were made with.
- Spectral Correction grades four of its gates: `gate.ramp` (default 2,
  0 for off, as Honeychrome’s of 27 Dec 2026) moves a re-measured row
  that misses the fit, offset, plausibility or leakage gate by a small
  margin part of the way to its candidate, where it was refused
  (`gate.share` and `gate.shares` in `signature.log`).
- Spectral Correction stops when a cell file, or a cell unstained
  sample, has no AF profile, and names the files (as Honeychrome does).
  Those files were unmixed without AF before. Beads are not affected.
- [`set.model.corrections()`](https://drcytometer.github.io/AutoSpectral/reference/set.model.corrections.md):
  runs Spectral Correction for each correction group of the model’s
  sample table, measures the spillover spread again on the controls
  under each group’s corrected spectra, and stores it in the model’s
  `corrections` part (the base spectra are not changed). Groups whose
  inputs are unchanged are kept.
  [`set.correction.active()`](https://drcytometer.github.io/AutoSpectral/reference/set.correction.active.md)
  unticks a corrected row.
  [`unmix.corrected()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.corrected.md)
  corrects, then unmixes a folder.
- [`unmix.fcs()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.fcs.md)
  and
  [`unmix.folder()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.folder.md):
  `use.corrections = TRUE` unmixes a file of a correction group with its
  group’s active corrected rows; the AF envelopes are measured again
  from each profile’s stored unstained events, the AF priors fitted
  again, and the noise model, settled spread, AF shape bends and variant
  terms used as learnt (as Honeychrome does). `UNMIXINGSETTINGS` records
  `corrections=<group>`.
- [`run.autospectral()`](https://drcytometer.github.io/AutoSpectral/reference/run.autospectral.md):
  a `correction` stage between the preparation and the unmixing
  (`correction = "table"`, the default, uses the sample table’s
  correction groups; `"all"`, `"folder"`, `"none"`), with
  `correction.args`; the ticks in `corrections_active.csv` decide which
  corrected rows are used. `correction.apply` names the sample folders
  whose fully stained cell files are unmixed with the corrected spectra,
  as Honeychrome’s “Apply the corrections to the samples of”: each takes
  its own group, else its folder’s, else the group of all samples.
- Spectral Correction reads the fully stained samples, the unstained
  sample and the controls in the event gating of the model’s spread (by
  default
  [`get.spectra.automated()`](https://drcytometer.github.io/AutoSpectral/reference/get.spectra.automated.md)’s
  cleaning: scatter maxima and the Area/Height singlet gate), as
  Honeychrome reads its Singlets gate (`gating`, `singlet.quantiles`,
  `remove.doublets` of
  [`fix.my.unmix()`](https://drcytometer.github.io/AutoSpectral/reference/fix.my.unmix.md)).
- The app has a Spectral correction page laid out as Honeychrome’s: the
  fully stained samples, corrected together or one sample folder at a
  time, each group’s unstained sample (Auto: matched by scatter, or
  Match Unstained), events, seed, fluorophores kept fixed and the
  advanced settings. It comes before the Run page and only sets up the
  run’s correction stage (“Correct the spectra in this run”); Start on
  the Run page runs it and, by default (“Stop after spectral correction
  to check it”), stops after that stage unless it has already run with
  the same setup. The page then shows the results per group with Active
  ticks, the spectral change heatmap and base against corrected traces;
  a sample unmixed with the base and with the corrected spectra side by
  side (axis scales shared); whether the run unmixes with the
  corrections and for which sample folders. The Run page and the Samples
  page no longer set correction groups. Tick folder ticks every listed
  sample of a chosen sample folder, keeping the other ticks.
- Several AF profiles per sample, as in Honeychrome: a sample table’s
  `af.profile` can name several profiles separated by `";"` (for example
  lymphocytes and monocytes). Their spectra are stacked into one AF
  library, each keeping its own variance of the negative; positivity is
  judged at the mean AF spectrum of the profile that best fits each
  cell’s residual, the AF prior and AF shape bend are those of the
  combined library (the bend learnt on the first of its profiles’
  unstained samples), and M2pg’s negative variance is the first
  profile’s, all as Honeychrome does. The app’s Samples page sets
  several profiles per file, and its suggestion gives a file every
  profile of the unstained sample it matches (up to three unstained
  samples with “One unstained sample per file” unticked). Needs
  AutoSpectralRcpp 2.0.0 (the per-cell AF kernel takes several mean
  rows).
- The noise pipeline numbers the AF Index across the experiment, as
  Honeychrome does: every AF spectrum of every profile in the model has
  one index, 1 to N, profiles in the model’s order and, within a
  profile, spectra by spectral angle to its mean, closest first. A
  cell’s AF Index then names the same AF spectrum in every file,
  whichever profiles its sample was given. The `AUTOFLUORESCENCE`
  keyword names its rows `AF<index>` in index order, and the AF Index
  channel’s range is N + 1 (`define.keywords( af.index, n.af.index )`).
  Files unmixed before keep their numbering until unmixed again.
- [`learn.variant.terms()`](https://drcytometer.github.io/AutoSpectral/reference/learn.variant.terms.md):
  the `dyes` table has a new column, `var.angle`: each dye’s spectral
  variation beyond detector noise as an angle in degrees, reported
  whether or not the dye keeps a term (0 when the noise model accounts
  for all of it, NA when no covariance was measured). It uses only the
  part of the covariance orthogonal to the dye’s spectrum, so it does
  not depend on the other spectra in the model. Terms and unmixing are
  unchanged.
- [`writeFCS()`](https://drcytometer.github.io/AutoSpectral/reference/writeFCS.md)
  writes the data offsets in full: a data segment ending on a round byte
  count (such as 120000000) was written as `1.2e+08` and the write
  stopped with “FCS header is 59 bytes”.
- [`unmix.fcs()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.fcs.md)
  writes the unmixed file one chunk of events at a time instead of
  holding the whole file in memory (the same file, byte for byte, apart
  from `$LAST_MODIFIED`), and removes a partial file when a run stops.
  `chunk.size` now defaults to `NULL`: 250,000 events for
  `pipeline = "noise"`, 2e6 otherwise.
- Speed:
  [`get.af.spectra()`](https://drcytometer.github.io/AutoSpectral/reference/get.af.spectra.md)
  finds the refinement’s nearest neighbours with
  [`AutoSpectralRcpp::knn.fast()`](https://rdrr.io/pkg/AutoSpectralRcpp/man/knn.fast.html)
  when installed (FNN otherwise); with AutoSpectralRcpp,
  [`unmix.m2pg()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.m2pg.md)
  takes its start and the variance of the negative from the per-cell AF
  kernel instead of unmixing every event again in R.
  [`unmix.fcs()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.fcs.md)
  and
  [`unmix.folder()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.folder.md)
  fingerprint the model’s noise model once per call, not at every check
  of the settled spread and variant terms. Same results to rounding.
- [`get.spillover.spread()`](https://drcytometer.github.io/AutoSpectral/reference/get.spillover.spread.md):
  the spillover spread and the unmixed positivity thresholds on their
  own, without looking for spectral variants. Same numbers as
  [`get.spectral.variants()`](https://drcytometer.github.io/AutoSpectral/reference/get.spectral.variants.md)
  reports (both now share the same code), saved as
  `spillover_spread.rds`.
- [`autospectral.model()`](https://drcytometer.github.io/AutoSpectral/reference/autospectral.model.md):
  one object carrying what the noise-model unmixing needs (spectra, AF
  profiles, spillover spread, noise model, per-sample table), with
  [`set.model.part()`](https://drcytometer.github.io/AutoSpectral/reference/set.model.part.md),
  [`check.autospectral.model()`](https://drcytometer.github.io/AutoSpectral/reference/check.autospectral.model.md),
  [`define.sample.table()`](https://drcytometer.github.io/AutoSpectral/reference/define.sample.table.md)
  and
  [`set.model.samples()`](https://drcytometer.github.io/AutoSpectral/reference/set.model.samples.md).
  Each part records fingerprints of the spectra, control file and
  settings it was built from, and a part built with other spectra is
  refused, naming the step to run again.
- [`estimate.noise.model()`](https://drcytometer.github.io/AutoSpectral/reference/estimate.noise.model.md):
  - fits one sigma0 per particle class (cells, beads) by default
    (`sigma0.by.class = TRUE`).
  - chooses the unstained cell sample automatically
    (`unstained.sample = "auto"`, or `NULL` without an `AF` row): the
    one with the lowest mean raw signal among the control file’s
    unstained cell samples.
  - fits from the bead controls alone when the control file has no
    unstained cell sample.
  - returns the negatives’ variances without AF (`cell.null.var`,
    `bead.null.var`) and keeps up to 5,000 held-out negative events
    (`cell.negatives`, `bead.negatives`) so they can be read again under
    other spectra.
  - accepts the result of
    [`get.spillover.spread()`](https://drcytometer.github.io/AutoSpectral/reference/get.spillover.spread.md)
    in place of
    [`get.spectral.variants()`](https://drcytometer.github.io/AutoSpectral/reference/get.spectral.variants.md).
- `readFCS( rows = )`: reads the given event indices (for example a
  seeded random subsample) in bounded blocks.
- Per-cell AF for the noise-model unmixing:
  - `get.af.spectra( envelope = TRUE )` (the default) attaches the AF
    profile’s negative envelope: how wide each fluorophore’s negative is
    on the unstained cells at a given AF level, with the 5,000 unstained
    events it was measured on. With `save = TRUE` an `.rds` beside the
    CSV keeps it. A model built with other spectra measures it again
    from those events.
  - [`unmix.per.cell.af()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.per.cell.af.md):
    per-cell AF unmixing with the positivity-weighted AF choice
    (fluorophores a cell is clearly positive for, judged against the
    envelope and the spillover spread, count less when choosing its AF),
    the noise-aware AF abundance, and a refit of events with saturated
    detectors on their other detectors. With `use.rcpp = TRUE` the
    per-cell work runs in AutoSpectralRcpp (`unmix.per.cell.af.fast()`,
    OpenMP, `threads`), with the same results; off by default until
    checked on real panels.
  - [`fit.af.prior()`](https://drcytometer.github.io/AutoSpectral/reference/fit.af.prior.md):
    the per-sample prior of the noise-aware AF abundance, fitted on a
    seeded 20,000-event subsample read with `readFCS( rows = )`.
  - [`set.model.af.priors()`](https://drcytometer.github.io/AutoSpectral/reference/set.model.af.priors.md):
    fits the AF priors of a model’s files, or of the files given, and
    holds them in the model’s new `af.priors` part, keyed by file name.
    A stored prior is used again while its file, AF profile, spillover
    spread and noise model are unchanged. A file with too few usable
    events takes the prior of the unstained sample its AF profile was
    extracted from, whose path the envelope now stores.
  - [`add.af.envelope()`](https://drcytometer.github.io/AutoSpectral/reference/add.af.envelope.md):
    adds the envelope to an AF profile extracted without one (for
    example a CSV saved by 1.9.x) from its unstained sample, without
    changing the AF spectra.
- [`unmix.m2pg()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.m2pg.md):
  noise-weighted unmixing with the positivity prior (M2pg), the unmixing
  of the noise-model pipeline. Each detector counts by its expected
  noise at the cell’s signal (the noise model of the particle class),
  with a mild pull towards zero for fluorophores inside their negative’s
  spread, removed again from what is reported; two rounds. The AF is
  fixed at its noise-aware abundance when an AF prior is given,
  otherwise chosen and solved with the fluorophores; samples without AF
  use the noise fit’s negative variances. `use.rcpp = TRUE` runs it in
  AutoSpectralRcpp (`unmix.m2pg.fast()`), with the same results.
- AF shape bend: in high-AF cells the real AF spectrum differs a little
  from every spectrum in the AF profile, which widens the spread of the
  fluorophores whose spectra resemble AF.
  [`learn.af.bend()`](https://drcytometer.github.io/AutoSpectral/reference/learn.af.bend.md)
  learns, on the profile’s unstained sample, a few shapes along which AF
  bends and by how much at each AF level;
  [`set.model.af.bend()`](https://drcytometer.github.io/AutoSpectral/reference/set.model.af.bend.md)
  stores one bend per profile in the model’s `af.bend` part. With the
  noise-aware AF abundance,
  [`unmix.per.cell.af()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.per.cell.af.md)
  reports the fluorophores of cells above the sample’s 70th AF
  percentile with their AF allowed to bend (the bend allowed grows to
  its full size at the 90th percentile; each fluorophore corrected by
  the bend estimated without its own value), and
  [`unmix.m2pg()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.m2pg.md)
  gives less weight to what such a bend could explain. The AF abundance
  and AF Index are unchanged. On by default (`af.shape.bend = TRUE`)
  when the model holds a bend; with `use.rcpp = TRUE` the per-cell bend
  runs in AutoSpectralRcpp (`af.bend.fluorophores.fast()`).
- Settled spread: the first-pass spread is measured on a plain
  least-squares fit of each control, before any per-cell AF or noise
  weighting, so it is wider than what M2pg leaves.
  [`settle.spillover.spread()`](https://drcytometer.github.io/AutoSpectral/reference/settle.spillover.spread.md)
  unmixes the single-stained controls (each file read whole, as
  [`get.spillover.spread()`](https://drcytometer.github.io/AutoSpectral/reference/get.spillover.spread.md)
  reads it) with
  [`unmix.m2pg()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.m2pg.md),
  measures the spread again on the bright events of each control, puts
  it in use and repeats until it changes by less than 1% at the median
  (at most 8 rounds; a row that swings back and forth goes half of the
  way from then on). Cell controls are unmixed with the AF profile of
  their universal negative, extracted when the model has none, or the
  model’s only profile; bead controls without AF.
  [`set.model.settled.spread()`](https://drcytometer.github.io/AutoSpectral/reference/set.model.settled.spread.md)
  stores it in the model’s `settled.spread` part;
  [`unmix.m2pg()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.m2pg.md)
  then uses it for samples with AF, and AF priors and AF shape bends are
  fitted under it. Samples without AF and the AF choice of
  [`unmix.per.cell.af()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.per.cell.af.md)
  keep the first-pass spread.
- Spectral variant terms:
  [`learn.variant.terms()`](https://drcytometer.github.io/AutoSpectral/reference/learn.variant.terms.md)
  learns from each fluorophore’s single-stained control (the file read
  whole, with its universal negative) how its spectrum varies from cell
  to cell beyond detector noise (directions replicated in two halves of
  the control, kept when they add at least 5 times the negatives’
  variance to another fluorophore at the control’s brightness);
  [`set.model.variant.terms()`](https://drcytometer.github.io/AutoSpectral/reference/set.model.variant.terms.md)
  stores them in the model’s `variant.terms` part.
  `unmix.m2pg( use.variants = TRUE )` runs a second pass that gives less
  weight to what such a variation could explain in events bright for a
  dye with a term. Off by default; the terms act with the AF fixed by an
  AF prior, or without AF. The discrete spectral variants of the `joint`
  and `legacy` pipelines are unchanged.
- [`unmix.fcs()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.fcs.md),
  [`unmix.folder()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.folder.md):
  `pipeline = "noise"` unmixes with an `autospectral.model` (`model =`):
  per-cell AF with the positivity-weighted choice and the noise-aware
  abundance, then
  [`unmix.m2pg()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.m2pg.md)
  with the settled spread, the AF shape bend and, with
  `use.variants = TRUE`, the variant terms. Each file is resolved as
  Honeychrome resolves its samples: cells or beads from `particle`, the
  model’s sample table or the file name; its AF profile from
  `af.profile`, the sample table or the model’s only profile (bead
  samples without AF); its AF prior from the model, fitted when missing.
  A file left with AF profile `"auto"` (several profiles, none named)
  stops the call, naming it. Data clamped at zero get the noise fit’s
  weights for clamped data (`noise.weights = "auto"`).
  [`unmix.folder()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.folder.md)
  enters the folder’s files in the model’s sample table (`af.assignment`
  names their AF profiles), fits their AF priors once, and returns the
  model. Asking for `pipeline = "noise"` without a model stops.
  `spectra` and `flow.control` are optional with a model.
- `learn.variant.terms( extract.af = TRUE )`: the AF row of the cell
  controls is the mean AF of the noise model’s unstained cell sample.
  When the model holds no AF profile extracted from that sample, it is
  extracted with
  [`get.af.spectra()`](https://drcytometer.github.io/AutoSpectral/reference/get.af.spectra.md)
  and
  [`set.model.variant.terms()`](https://drcytometer.github.io/AutoSpectral/reference/set.model.variant.terms.md)
  adds it to the model, as Honeychrome uses the AF profile assigned to
  that sample. Before, a model with several AF profiles and none from
  that sample learnt the terms without an AF row (7C with the Spleen and
  Lung profiles: 29 terms, against 33 learnt with the Spleen profile’s
  AF row).
- The settled spread is kept current while the AF profiles its cell
  controls were unmixed with are unchanged; AF profiles added for
  samples (or by the variant terms) no longer make it stale. Settled
  spreads stored before keep working.
- `unmix.m2pg( noise.weights = "clamped" )`: the noise fit’s weights for
  data clamped at zero (Poisson weights with a floor, or flat), with the
  positivity prior, without the settled spread, AF shape bend or variant
  terms.
- [`estimate.unmix.time()`](https://drcytometer.github.io/AutoSpectral/reference/estimate.unmix.time.md)
  times the noise pipeline (skipped when AutoSpectralRcpp 2.0.0 or later
  is installed);
  [`unmix.fcs()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.fcs.md)
  prints the estimate before a noise-pipeline run without it.
- [`define.keywords()`](https://drcytometer.github.io/AutoSpectral/reference/define.keywords.md):
  `pipeline` and `settings` write `AUTOSPECTRALPIPELINE` and
  `UNMIXINGSETTINGS`. Files unmixed by the noise pipeline record
  Honeychrome’s method label in `UNMIXINGMETHOD` and, in
  `UNMIXINGSETTINGS`, the particle class, AF profile and prior, weights,
  settled spread, AF shape bend, variant terms and the spectra’s
  fingerprint.
- [`prepare.unmixing()`](https://drcytometer.github.io/AutoSpectral/reference/prepare.unmixing.md):
  builds the noise-model unmixing’s model in one call (AF profiles of
  every unstained cell sample, spillover spread, noise model, variant
  terms, settled spread, AF shape bends) and saves it after every step.
  Called again with the same output folder, it reuses each step whose
  inputs (spectra, control file and control files, unstained samples,
  settings, earlier steps) are unchanged.
- [`run.autospectral()`](https://drcytometer.github.io/AutoSpectral/reference/run.autospectral.md):
  the whole noise pipeline from the control file to the unmixed files
  (control file check, per-sample table, spectra given or from
  [`get.spectra.automated()`](https://drcytometer.github.io/AutoSpectral/reference/get.spectra.automated.md),
  the preparation, unmixing), with a stage table (`stages.csv`) and a
  table of unmixed files written as it goes. Started again after an
  error, an interruption or a killed R session, it carries on from the
  first stage whose inputs changed and does not unmix finished files
  again. `stop.after` ends a run after a chosen stage. Cell files
  without an AF profile stop the run before any heavy work.
  [`read.run.status()`](https://drcytometer.github.io/AutoSpectral/reference/read.run.status.md)
  reads both tables, also while a run is going on.
- The steps’ figures and tables (AF spectra, spread heatmap, spectra) go
  into the run’s output folder instead of the working directory.
- [`unmix.fcs()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.fcs.md)
  returns, invisibly, the path of the file it wrote.
- [`launch.autospectral.app()`](https://drcytometer.github.io/AutoSpectral/reference/launch.autospectral.app.md):
  the AutoSpectral app (formerly the separate AutoSpectralHelper app)
  now ships with the package, as an optional front end. The cytometer is
  chosen once, at the top. The app stops a few seconds after its last
  browser tab is closed (a reload does not stop it); runs started from
  it carry on.
  - Control file page: builds the table with
    [`create.control.file()`](https://drcytometer.github.io/AutoSpectral/reference/create.control.file.md)
    (so it gains the channel reassignment for instruments missing a
    laser, CytoStellar, the automatic universal negatives and the
    unstained and cells/beads detection) from the FCS files in the
    chosen folder and its subfolders, or opens a saved control file and
    finds the folder holding its controls. The mode (Automated or Legacy
    gating) is a drop-down. AF and negative rows are marked as
    unstained.
  - Samples page: each sample file’s AF profile, cells or beads, and
    correction group, offering the AF profiles a run with the control
    file will extract or those of a saved model; saved as a CSV for
    `run.autospectral( samples = )` and into the model for
    [`unmix.folder()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.folder.md).
    No profile is assigned when files are loaded. “Suggest AF profiles
    from scatter”
    ([`suggest.af.profiles()`](https://drcytometer.github.io/AutoSpectral/reference/suggest.af.profiles.md))
    fills the selected cell files, or all of them, replacing any profile
    already chosen, and Undo puts back the profiles it replaced. Adding
    a folder registers the files named as unstained as additional
    unstained samples (a file that scatters as beads is set to beads
    instead).
  - Both pages take unstained samples outside the control file, as files
    or whole folders (saved as `unstained_samples.csv`), keep load and
    suggestion warnings in a collapsible Notes and warnings panel, and
    have tables that can be made taller or shorter.
  - Run page: starts
    [`run.autospectral()`](https://drcytometer.github.io/AutoSpectral/reference/run.autospectral.md)
    in a separate R process that keeps going when the app is closed (on
    macOS the computer is kept from idle sleep), in a new folder
    `AutoSpectral_run_<date>_<time>` made at Start (the name and parent
    folder can be changed; a non-empty folder is not reused). It follows
    the run’s stages, files and log, and stops or resumes it; each run
    folder gets `run_autospectral.R`, the same call as a script, and
    recent runs are listed. “Learn spectral variant terms” and “Use the
    variant terms when unmixing”: Learn is ticked by default and Use is
    not; unticking Learn unticks and disables Use.
  - Review page: any run folder’s stages, control file issues, samples
    and unmixed files; a Spectral QC table and plot (each spectrum’s
    cosine similarity to the cytometer’s library spectrum,
    PASS/WARNING/FAIL as in
    [`spectral.reference.plot()`](https://drcytometer.github.io/AutoSpectral/reference/spectral.reference.plot.md),
    with its peak detector against the control file’s channel); the
    spillover spread heatmap, drawn from the run’s
    `spillover_spread.rds`; the variant terms (a table per dye and, per
    fluorophore, its spectrum with the detector noise SD and the learnt
    term’s SD at the dye’s brightness, as in Honeychrome); an
    interactive biaxial (file and channels chosen on the page, a logicle
    scale per channel, and dragging an axis changes its scale: near zero
    the width of the linear region, further out the top of the scale;
    axis labels carry the control file’s markers, as “CD4 BV421-A”, and
    clicking one switches its channel; a Gate menu shows every event,
    the events off the scatter maxima, or the singlets, cleaned as the
    controls are); the run’s figures and the model summary. The Spectral
    correction page’s comparison plots work the same way.
  - The app keeps where it was left (cytometer, control folder, file and
    table, sample folders and table, additional unstained samples, run
    folder) in `autospectral_app_state.rds` in its start folder and
    restores it when opened there again; “Start afresh” at the top
    forgets it.
  - The app needs shiny, DT, shinyFiles, shinyjs and callr, which are
    suggested, not installed.
- [`create.control.file()`](https://drcytometer.github.io/AutoSpectral/reference/create.control.file.md)
  finds unstained controls and cells or beads as Honeychrome does.
  Unstained: “unstained” anywhere in the file’s path, or “Unst” /
  “Unstain” as a word of its own in the tube name (“Unstim” does not
  count). Cells or beads: from the file name (“bead” and not “cells”, or
  “cells” and not “bead”), else from forward and side scatter: the log10
  area of the tightest ellipse holding a quarter of the events on log
  scatter, beads below -2.9 (and more than 0.4 below the broadest
  unstained cell sample). A type found from scatter is reported.
  [`match.fluorophores()`](https://drcytometer.github.io/AutoSpectral/reference/match.fluorophores.md)
  and
  [`match.markers()`](https://drcytometer.github.io/AutoSpectral/reference/match.markers.md)
  use the same unstained rule.
- Control-file rows named “negative” in any capitalisation (and
  “Negative beads”) are treated as negatives by the spread, variant and
  noise-model steps, the unstained plan and the control-file check;
  before, a lowercase “negative” was taken for a dye (with a warning)
  and its bead negative was missed by the noise model.
- The spillover spread heatmap
  ([`get.spillover.spread()`](https://drcytometer.github.io/AutoSpectral/reference/get.spillover.spread.md),
  [`get.spectral.variants()`](https://drcytometer.github.io/AutoSpectral/reference/get.spectral.variants.md))
  was drawn all grey: the matrix’s NA diagonal made every row’s length,
  and so the whole normalised matrix, NA. Rows are now scaled over their
  off-diagonal entries; the diagonal stays blank. The normalised CSV
  written beside it is fixed the same way.
- [`run.autospectral()`](https://drcytometer.github.io/AutoSpectral/reference/run.autospectral.md)
  and
  [`prepare.unmixing()`](https://drcytometer.github.io/AutoSpectral/reference/prepare.unmixing.md)
  hold `run.lock` in their output folder while they run: a second run in
  the same folder stops at once, and a lock left by a process that has
  ended is replaced.
- [`suggest.af.profiles()`](https://drcytometer.github.io/AutoSpectral/reference/suggest.af.profiles.md):
  suggests each sample’s AF profile by matching its forward and side
  scatter to the unstained samples the profiles were extracted from (a
  Gaussian mixture per unstained sample in log FSC x log SSC, BIC
  choice), as Honeychrome’s AF auto-assign; samples largely outside
  every reference are flagged.
- [`run.autospectral()`](https://drcytometer.github.io/AutoSpectral/reference/run.autospectral.md)
  includes the FCS files in subfolders of `fcs.dir` and keeps the
  subfolders in its output;
  [`prepare.unmixing()`](https://drcytometer.github.io/AutoSpectral/reference/prepare.unmixing.md)
  and
  [`run.autospectral()`](https://drcytometer.github.io/AutoSpectral/reference/run.autospectral.md)
  take `unstained.samples` as a CSV (columns `af.profile`, `file`).
  [`create.control.file()`](https://drcytometer.github.io/AutoSpectral/reference/create.control.file.md)
  matches fluorophores and markers, and recognises unstained and
  negative controls, on the file name without its folders, so control
  files may list controls in subfolders of `control.dir`.
- [`create.control.file()`](https://drcytometer.github.io/AutoSpectral/reference/create.control.file.md)
  returns the control table invisibly, and with `write = FALSE` only
  returns it.

### Changes

- [`spectral.mismatch.plot()`](https://drcytometer.github.io/AutoSpectral/reference/spectral.mismatch.plot.md)
  compares the reference with several test spectra: `test.spectrum` may
  be a matrix with one spectrum per row, drawn as grouped bars in the
  colours of the traces, with one angle and cosine similarity each.
  Detectors are now labelled once, under the difference panel, which
  sits directly below the traces with the legend underneath;
  `trace.labels = TRUE` gives the previous layout. `panel.heights` sets
  the heights of the two panels.

- [`concatenateFCS()`](https://drcytometer.github.io/AutoSpectral/reference/concatenateFCS.md)
  keeps only the keywords that stay true for the combined file, as
  [`define.keywords()`](https://drcytometer.github.io/AutoSpectral/reference/define.keywords.md)
  does for unmixed files: the standard FCS 3.1 acquisition and sample
  keywords, the vendor sample-identifier keywords, the parameter
  keywords, the spillover matrix and AutoSpectral’s unmixing record,
  each only when every input file gives it the same value (so `$BTIM`,
  `$ETIM` and a marker label that differs between files are dropped).
  `$PnR` is the largest range over the files, `PnDISPLAY` and `PnTYPE`
  are written without `$`, and the file gets `$ORIGINALITY` (`Appended`,
  or `DataModified` when an input was already modified),
  `$LAST_MODIFIED` and `$LAST_MODIFIER`.

- [`check.control.file()`](https://drcytometer.github.io/AutoSpectral/reference/check.control.file.md)
  returns a data frame with no rows when it finds no issues, as
  documented, instead of `TRUE`.

- [`run.autospectral()`](https://drcytometer.github.io/AutoSpectral/reference/run.autospectral.md):
  a sample file without every detector of the model (for example one
  from another cytometer) is marked `"failed"` in `unmixed_files.csv`
  with the detectors it lacks, and the other files are unmixed; the run
  no longer stops at it.

- The settled spread stage is recorded as skipped, with the reason, when
  no control gives enough bright events to fit it; a later call with the
  same inputs keeps the first-pass spread instead of trying again.

- The detector voltage check reads a detector without a voltage (or
  gain) keyword as missing instead of stopping with “subscript out of
  bounds”.

- The R path of the AF shape bend solves the systems in which a shape is
  held at zero without [`solve()`](https://rdrr.io/r/base/solve.html)’s
  conditioning check, as the compiled code does; before, it stopped with
  “system is computationally singular”.

- Fluorophore database: ViaDye Red (Live-or-Dye 615/740).

- [`run.autospectral()`](https://drcytometer.github.io/AutoSpectral/reference/run.autospectral.md):
  an unnamed `af.assignment` (one AF profile for every cell file) is
  applied as documented; before, it was read as a file name.

- `unmix.m2pg( use.rcpp = FALSE )` works on a panel of one fluorophore
  (before: “non-conformable arguments”).

- The settled spread counts as settled at a round that changes nothing
  (for example when the fitted rows are zero, or a one-fluorophore
  panel), instead of running every round and reporting not settled.

- [`estimate.noise.model()`](https://drcytometer.github.io/AutoSpectral/reference/estimate.noise.model.md)
  warns when the fit hit a bound (sigma0 clamped high or raised to the
  floor, or kappa pooled) on more than half the detectors and less than
  half of the held-out calibration cells are in band (data not clamped):
  the controls or unstained cells did not determine the model.

- [`get.spillover.spread()`](https://drcytometer.github.io/AutoSpectral/reference/get.spillover.spread.md),
  [`learn.variant.terms()`](https://drcytometer.github.io/AutoSpectral/reference/learn.variant.terms.md)
  /
  [`set.model.variant.terms()`](https://drcytometer.github.io/AutoSpectral/reference/set.model.variant.terms.md)
  and
  [`settle.spillover.spread()`](https://drcytometer.github.io/AutoSpectral/reference/settle.spillover.spread.md)
  /
  [`set.model.settled.spread()`](https://drcytometer.github.io/AutoSpectral/reference/set.model.settled.spread.md)
  read the controls, universal negatives and unstained cells in the
  event gating the spectra were isolated with (`gating`): `"automated"`
  (the default) applies
  [`get.spectra.automated()`](https://drcytometer.github.io/AutoSpectral/reference/get.spectra.automated.md)‘s
  cleaning
  ([`read.fcs.clean()`](https://drcytometer.github.io/AutoSpectral/reference/read.fcs.clean.md):
  scatter maxima and the Area/Height singlet gate at
  `singlet.quantiles`, with `remove.doublets`); a `flow.control` from
  [`define.flow.control()`](https://drcytometer.github.io/AutoSpectral/reference/define.flow.control.md)
  uses the events inside each control’s scatter gate; `"none"` reads
  every event, as before; Honeychrome reads its base gate.
  [`run.autospectral()`](https://drcytometer.github.io/AutoSpectral/reference/run.autospectral.md)
  passes the `singlet.quantiles` and `remove.doublets` of `spectra.args`
  on to these steps; the stage fingerprints and the models’ stored terms
  and settled spread record the gating, so existing runs build these
  steps again. The spread under a correction group’s corrected spectra
  is measured in the gating of the model’s spread.

- [`get.af.spectra()`](https://drcytometer.github.io/AutoSpectral/reference/get.af.spectra.md):
  the first row (the mean AF spectrum) is scaled to peak 1 like every
  other row, as in Honeychrome. Before, its peak was below 1 (0.875 for
  the 7-colour panel’s liver), so events given that row reported an AF
  abundance too large by the same factor. Extract the AF profiles again;
  AF priors, AF shape bends, variant terms and settled spreads built
  with the old profiles are refused as stale.

- The condition-number warning of
  [`get.fluorophore.spectra()`](https://drcytometer.github.io/AutoSpectral/reference/get.fluorophore.spectra.md),
  [`get.spectra.automated()`](https://drcytometer.github.io/AutoSpectral/reference/get.spectra.automated.md)
  and
  [`unmix.fcs()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.fcs.md)
  is given only above the number of fluorophores or 10, whichever is
  larger, as in Honeychrome, so small panels no longer warn at condition
  numbers that are normal for them.
  [`get.fluorophore.spectra()`](https://drcytometer.github.io/AutoSpectral/reference/get.fluorophore.spectra.md)
  gains `check.condition` (default `TRUE`);
  [`get.spectra.automated()`](https://drcytometer.github.io/AutoSpectral/reference/get.spectra.automated.md)
  turns it off when its legacy fallback re-extracts the controls that
  failed the library check, which warned about the condition number of
  that subset (for example 7.49 for 6 controls and AF of a 40-colour
  panel).

- [`unmix.fcs()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.fcs.md)
  and
  [`unmix.folder()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.folder.md)
  now default to `pipeline = "noise"`. A call without `model` that
  leaves `pipeline` at its default falls back to `pipeline = "joint"`
  with a warning, so 1.x scripts still run; pass `pipeline = "joint"` to
  keep the 1.x unmixing without the warning.

- [`estimate.noise.model()`](https://drcytometer.github.io/AutoSpectral/reference/estimate.noise.model.md):
  `sigma0.by.class` now defaults to `TRUE`. Pass
  `sigma0.by.class = FALSE` for the 1.9.x model.

- [`get.som.codes()`](https://drcytometer.github.io/AutoSpectral/reference/get.som.codes.md):
  without AutoSpectralRcpp, the SOM behind
  [`get.af.spectra()`](https://drcytometer.github.io/AutoSpectral/reference/get.af.spectra.md)
  and
  [`get.fluor.variants()`](https://drcytometer.github.io/AutoSpectral/reference/get.fluor.variants.md)
  now runs the same batch algorithm as `som_train_batch_cpp()` in base
  R, in place of
  [`FlowSOM::SOM()`](https://rdrr.io/pkg/FlowSOM/man/SOM.html). Installs
  with and without AutoSpectralRcpp now give the same codebook for the
  same seed (agreement to about 1e-15 on three unstained Aurora
  samples). AF spectra from installs without AutoSpectralRcpp will
  differ from 1.9.x.

- FlowSOM, CompensAID and flowCore are no longer suggested. The
  CompensAID comparison and AF index imaging figure scripts have moved
  out of `inst/scripts`.

- `use.variants` stays `FALSE` by default in
  [`unmix.fcs()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.fcs.md),
  [`unmix.folder()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.folder.md),
  [`run.autospectral()`](https://drcytometer.github.io/AutoSpectral/reference/run.autospectral.md)
  and
  [`estimate.unmix.time()`](https://drcytometer.github.io/AutoSpectral/reference/estimate.unmix.time.md),
  and “Use the variant terms when unmixing” is now unticked by default
  on the app’s Run page: on a 40-colour panel the terms widened more
  negatives than they narrowed. The terms are still learnt by default.
  With `use.variants = TRUE`, files without terms (no terms learnt, or
  data clamped at zero) are unmixed without them and no longer warn.

- Marker names in unmixed files: the noise pipeline wrote only the
  fluorophore names to `$PnS` (1.x wrote the markers from
  `flow.control`). The model now holds `markers`, set from the control
  file’s `marker` column by
  [`run.autospectral()`](https://drcytometer.github.io/AutoSpectral/reference/run.autospectral.md)
  and
  [`prepare.unmixing()`](https://drcytometer.github.io/AutoSpectral/reference/prepare.unmixing.md),
  and
  [`unmix.fcs()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.fcs.md)
  writes them when no `flow.control` is given.

- [`create.biplot()`](https://drcytometer.github.io/AutoSpectral/reference/create.biplot.md),
  [`compare.unmixed.data()`](https://drcytometer.github.io/AutoSpectral/reference/compare.unmixed.data.md)
  and
  [`compare.unmix()`](https://drcytometer.github.io/AutoSpectral/reference/compare.unmix.md):
  new `markers` argument (such as a model’s `markers`) labels the axes
  with marker and channel, as “CD4 BV421-A”. File names are unchanged.

- Console colours: progress messages are green throughout (177 messages
  that used the console default, which RStudio shows red), warnings that
  do not stop anything are yellow, and error reports are left in the
  default red.

- [`run.autospectral()`](https://drcytometer.github.io/AutoSpectral/reference/run.autospectral.md):
  a change of the control file’s markers unmixes the files again, so the
  new names are written.

- Thermo Fisher Bigfoot: `get.autospectral.param( "bigfoot" )`, with the
  scatter channels (`FSC07-A`, `SSC58-A`), data ceiling (100,000) and
  non-spectral channels Honeychrome uses; its 51 detectors, lasers and
  filters in `cytometer_database.csv` (`Bigfoot`, `Bigfoot_description`,
  `Bigfoot_laser`); peak channels in `fluorophore_database.csv`
  (`channel.bigfoot`, from the Xenith’s peak channel and the Bigfoot
  detector with the nearest filter on the same laser); “Bigfoot” in the
  app’s cytometer menu. There is no Bigfoot spectral reference library,
  so the library check of
  [`get.spectra.automated()`](https://drcytometer.github.io/AutoSpectral/reference/get.spectra.automated.md)
  is skipped and the Spectral QC reports “No Reference Available”.

- [`spectral.reference.plot()`](https://drcytometer.github.io/AutoSpectral/reference/spectral.reference.plot.md)
  and the app’s Spectral QC report “No Reference Available” for a
  cytometer without a reference library instead of stopping.

### Deprecated

- [`unmix.gls()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.gls.md),
  [`unmix.af.gls()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.af.gls.md)
  and
  [`correct.spectra.glasso()`](https://drcytometer.github.io/AutoSpectral/reference/correct.spectra.glasso.md)
  are deprecated and warn when called: the earlier variant-covariance
  model they belong to was dropped in favour of the `"noise"` pipeline
  ([`unmix.fcs()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.fcs.md)
  with a model from
  [`prepare.unmixing()`](https://drcytometer.github.io/AutoSpectral/reference/prepare.unmixing.md),
  [`unmix.per.cell.af()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.per.cell.af.md))
  and Spectral Correction
  ([`fix.my.unmix()`](https://drcytometer.github.io/AutoSpectral/reference/fix.my.unmix.md)).
  They will be removed in a later release.
- `fix.my.unmix.test()` is no longer exported.
- [`correct.unmixing.signatures()`](https://drcytometer.github.io/AutoSpectral/reference/correct.unmixing.signatures.md)
  is deprecated and warns when called; use
  [`fix.my.unmix()`](https://drcytometer.github.io/AutoSpectral/reference/fix.my.unmix.md)
  (Spectral Correction).

## AutoSpectral 1.9.1 (2026-12-01)

### Changes

- added minor log ticks to
  [`create.biplot()`](https://drcytometer.github.io/AutoSpectral/reference/create.biplot.md)

## AutoSpectral 1.9.0 (2026-11-26)

### Changes

- Unmixed FCS files now carry over from the raw file only keywords that
  stay valid for the new file: the standard FCS 3.1 acquisition and
  sample keywords (`$DATE`, `$BTIM`, `$ETIM`, `$CYT`, `$CYTSN`, `$OP`,
  `$SMNO`, `$SRC`, `$PROJ`, `$WELLID`, `$PLATEID`, `$PLATENAME`,
  `$TIMESTEP`, `$TR`, `$VOL` and similar) plus the sample-name keywords
  `TUBE NAME`, `TUBENAME`, `EXPERIMENT NAME` and `GROUPNAME`. Vendor
  keywords describing the original file (e.g. NovoCyte byte offsets to
  filtered events, per-parameter instrument settings) and the raw
  `$SPILLOVER` are no longer copied. NovoExpress refused to open files
  that carried them.
- `PnDISPLAY` and `PnTYPE` are written as custom keywords without the
  `$` prefix, which FCS 3.1 reserves for the keywords it defines. Cytek
  instruments write `PnDISPLAY` the same way.
- [`writeFCS()`](https://drcytometer.github.io/AutoSpectral/reference/writeFCS.md)
  uses the AutoSpectralRcpp writer only from AutoSpectralRcpp 1.3.6,
  which completes the FCS 3.1 keywords; with an older version it falls
  back to the R writer.

### Bug fixes

- [`writeFCS()`](https://drcytometer.github.io/AutoSpectral/reference/writeFCS.md):
  the TEXT delimiter is chosen per file as a character that appears in
  no keyword or value, so nothing needs escaping and
  [`flowCore::read.FCS()`](https://rdrr.io/pkg/flowCore/man/read.FCS.html)
  reads the files with its default `emptyValue = TRUE`. Escaping by
  doubling is kept as a fallback and now covers keyword names too.
- [`writeFCS()`](https://drcytometer.github.io/AutoSpectral/reference/writeFCS.md):
  writes the required `$MODE` keyword, and sets `$PnB` to 32 and `$PnE`
  to `0,0` for every parameter, as FCS 3.1 requires for floating-point
  data.
- `$LAST_MODIFIED` uses English month abbreviations and a `.` decimal
  separator whatever the system locale. On a German system the month was
  previously written in German.

## AutoSpectral 1.8.9 (2026-11-23)

### New Features

- [`spectral.mismatch.plot()`](https://drcytometer.github.io/AutoSpectral/reference/spectral.mismatch.plot.md):
  `show.angle` prints the spectral angle (degrees, as in
  [`assess.mismatch.angle()`](https://drcytometer.github.io/AutoSpectral/reference/assess.mismatch.angle.md))
  in the upper panel, on the same detectors as the cosine similarity,
  with `angle.digits` decimal places; the angle is also returned as
  `attr(x, "spectral.angle")`. `diff.limits` fixes the y-axis limits of
  the difference panel so several figures can share one scale. Both are
  off by default.
- `fluorophore_database.csv` gains `synonym6` to `synonym8`, and
  `marker_database.csv` gains `synonym10` to `synonym12`.
  [`match.markers()`](https://drcytometer.github.io/AutoSpectral/reference/match.markers.md)
  now searches every `synonymN` column present, as
  [`match.fluorophores()`](https://drcytometer.github.io/AutoSpectral/reference/match.fluorophores.md)
  and
  [`convert.flowjo.workspace()`](https://drcytometer.github.io/AutoSpectral/reference/convert.flowjo.workspace.md)
  already do, so further synonym columns can be added without code
  changes.

### Changes

- Updated marker and fluorophore databases: more markers and
  fluorophores, more synonyms, the dye `class` filled in for all
  fluorophores, `2-NDGB` renamed `2-NBDG` (the old name kept as a
  synonym), and corrected peak channels for some fluorophores
  (e.g. 7-AAD on the 5-laser Aurora).

### Bug fixes

- [`readFCS()`](https://drcytometer.github.io/AutoSpectral/reference/readFCS.md)
  and
  [`writeFCS()`](https://drcytometer.github.io/AutoSpectral/reference/writeFCS.md):
  FCS files with padding after the final TEXT delimiter, or with empty
  keyword values (e.g. NovoCyte files), no longer have their
  keyword/value pairs shifted. A doubled delimiter is read as an escaped
  literal inside a value (FCS 3.1), and on writing, keywords with a
  blank name or value are dropped and delimiters inside values are
  escaped.
- Biexponential axis labels on biplots, ribbon plots, spectra plots and
  the AF gating plot now show the minus sign for negative decades.
- [`biexp.transform()`](https://drcytometer.github.io/AutoSpectral/reference/biexp.transform.md):
  the error message for `neg != 0` named the old function.

## AutoSpectral 1.8.8 (2026-10-30)

### New Features

- [`convert.flowjo.workspace()`](https://drcytometer.github.io/AutoSpectral/reference/convert.flowjo.workspace.md):
  rewrites the parameter names in a FlowJo workspace or template
  (`.wsp`/`.wspt`) to match an AutoSpectral-unmixed FCS file, so gating
  templates built on instrument-unmixed files can be applied to
  AutoSpectral output. Fluorophores are matched via
  `fluorophore_database.csv` synonyms, compensated (“Comp-”) references
  follow the FCS file’s `$SPILLOVER`, Table Editor markers are updated
  from `$PnS`, and samples pointing to the original files are removed.
- [`run.bead.cell.comparison()`](https://drcytometer.github.io/AutoSpectral/reference/run.bead.cell.comparison.md)
  (and its internal
  [`finalize.control.file()`](https://drcytometer.github.io/AutoSpectral/reference/finalize.control.file.md))
  moved from `inst/scripts/run_bead_cell_comparison.R` into the package
  and is now exported.
- New exported functions from the bead-vs-cell manuscript analysis:
  [`laser.space.shift()`](https://drcytometer.github.io/AutoSpectral/reference/laser.space.shift.md)
  and
  [`laser.shift.concordance()`](https://drcytometer.github.io/AutoSpectral/reference/laser.shift.concordance.md)
  (per-laser, instrument-independent description of a cell-to-bead
  spectral shift, with a laser-label permutation test across
  cytometers),
  [`spectral.messiness()`](https://drcytometer.github.io/AutoSpectral/reference/spectral.messiness.md)
  (effective number of detectors as a fraction of all detectors; Hill
  numbers of order 2 and infinity) and
  [`suggest.panel.swaps()`](https://drcytometer.github.io/AutoSpectral/reference/suggest.panel.swaps.md)
  (rank replacement fluorophores by condition number).
- `inst/scripts/bead_cell/figure_functions/`: the plotting and
  statistics helpers for the bead-vs-cell manuscript figures (sourced by
  the figure scripts via
  [`system.file()`](https://rdrr.io/r/base/system.file.html)).
- [`get.fluor.variants()`](https://drcytometer.github.io/AutoSpectral/reference/get.fluor.variants.md):
  the Residual Model line fit (projection through the panel and the
  `spread.estimator` choice) is now the internal
  `.residual.model.line()`, with identical output; the bead-vs-cell
  figure functions use it, so their spillover-spread boundaries use the
  same `"binned.mad"` default.
- [`spectral.mismatch.plot()`](https://drcytometer.github.io/AutoSpectral/reference/spectral.mismatch.plot.md):
  new optional arguments for figure panels, all off by default (default
  output unchanged): `normalization` (`"max"`, `"L2"`), `exclude.lasers`
  (display only), `show.cosine`, `cosine.on.plotted`, `cosine.digits`,
  `label.every`, `label.angle`, `trace.labels`, `y.label`, `diff.label`,
  `legend.position`, `legend.title`, `bar.line.width`, `show.laser.key`,
  `base.size`, `axis.text.size` and `save`. The cosine similarity and
  the displayed lasers are returned as attributes. Named numeric vectors
  are now accepted as documented, and `fluorophore.colors` now follows
  reference/test order rather than the alphabetical order of the labels.
- [`fix.my.unmix()`](https://drcytometer.github.io/AutoSpectral/reference/fix.my.unmix.md)
  has a new default pair estimator, `estimator = "anchored"`: the
  source-negative bulk only fixes where the line passes and the source’s
  clearly positive events set the slope, with target negativity a band
  around the current line after a first one-sided pass. Clearly positive
  events are those above both the spread-scaled boundary and the upper
  bound of the stained sample’s own negative population in that channel
  (`negative.tail`, the autogating tail threshold), so the tilted
  negative population of collinear channels no longer sets a slope.
  Requires AutoSpectralRcpp’s `fix_anchored_batch_rcpp()` for speed;
  falls back to R otherwise.
- [`fix.my.unmix()`](https://drcytometer.github.io/AutoSpectral/reference/fix.my.unmix.md):
  a source’s trust now rises smoothly with the number of its clearly
  positive events beyond the rate the unstained sample gives
  (`source.events`, default `c( 50, 250 )`), returned per source in
  `source.log`.
- [`fix.my.unmix()`](https://drcytometer.github.io/AutoSpectral/reference/fix.my.unmix.md):
  `glasso.check` (default `TRUE`) scales each pair coefficient’s trust
  by its agreement with a joint lasso of the channel over every other
  fluorophore.
- [`fix.my.unmix()`](https://drcytometer.github.io/AutoSpectral/reference/fix.my.unmix.md):
  optional `af.gate` drops a row change that looks like an AF spectrum,
  in phase one and phase two.
- [`fix.my.unmix()`](https://drcytometer.github.io/AutoSpectral/reference/fix.my.unmix.md):
  `phase.two.rows = "flagged"` (default) re-measures only the rows phase
  one changed.
- [`get.spectral.variants()`](https://drcytometer.github.io/AutoSpectral/reference/get.spectral.variants.md)
  and
  [`get.fluor.variants()`](https://drcytometer.github.io/AutoSpectral/reference/get.fluor.variants.md):
  new `spread.estimator`. The default, `"binned.mad"`, fits the Residual
  Model line through binned squared MADs; the former Huber line on
  squared projections (`"huber.squared"`) gives about half the variance
  slope.
- [`fix.my.unmix()`](https://drcytometer.github.io/AutoSpectral/reference/fix.my.unmix.md)
  takes several fully stained files (`fully.stained.sample` a vector),
  reading at most `max.events` (default 400,000) in total, split equally
  between them, and at most `max.events` unstained events.
- [`fix.my.unmix()`](https://drcytometer.github.io/AutoSpectral/reference/fix.my.unmix.md):
  smooth updates (`smooth.updates`, default `TRUE`): five rounds
  (`smooth.rounds`), each on a fresh half of the stained events
  (`smooth.fraction`) unmixed again with the current spectra, each
  moving the spectra a step `1 / round` toward its result
  (`smooth.mode = "damped"`), or adopting only the corrections the
  rounds agree on (`"consensus"`). `smooth.log` reports the rounds.
- [`fix.my.unmix()`](https://drcytometer.github.io/AutoSpectral/reference/fix.my.unmix.md):
  a plausibility box (`plausibility.ratio`, `plausibility.floor`,
  `plausibility.reject`, `plausibility.reset`): a detector may change by
  at most its starting value or 0.003 of the peak. Phase one takes the
  out-of-box part of each back-solved row back out of its coefficients;
  phase two resets out-of-box detectors and rejects a row mostly outside
  the box (`"implausible"`).
- [`fix.my.unmix()`](https://drcytometer.github.io/AutoSpectral/reference/fix.my.unmix.md),
  phase two: signatures are fitted jointly with the dyes present in the
  row’s population (`phase.two.active`, `phase.two.present`); phase
  one’s back-solved row is tried when the re-measured row fails a gate
  that says nothing against the row itself (`phase.two.rescue`,
  `rescue.reasons`, `rescue.min.weight`); a tandem whose parent is in
  the panel has its parent-fraction row as a last candidate
  (`tandem.candidate`, `tandem.min.coefficient`); `phase.two.fallback`
  chooses what a row too small for the joint fit is judged on.
  `signature.log` gains `candidate`, `rescued.from`, `tandem.parent`,
  `tandem.coefficient` and `implausible.frac`; `recovery` gains
  `deg.phase1`.
- [`fix.my.unmix()`](https://drcytometer.github.io/AutoSpectral/reference/fix.my.unmix.md),
  phase one: the joint lasso check is fitted after the pair slopes, with
  them removed from its first negativity mask (`glasso.warm`); the
  hypernegative check judges only the events the source dominates
  (`hypernegative.dominant`); the envelope-versus-median disagreement
  uses the envelope moved back to each bin’s centre
  (`disagreement.reference`, `envelope.scale.quantile`); phase one stops
  when every coefficient with at least `stop.trust` trust has settled
  for `stop.confirm` iterations (`stop.rule`), and returns
  `stop.reason`.
- `fluorophore_database.csv` gains `tandem.parent`.
- [`estimate.noise.model()`](https://drcytometer.github.io/AutoSpectral/reference/estimate.noise.model.md)
  is rewritten with a new signature, matching the Honeychrome noise
  model: it reads the single-stained controls itself (`control.dir`,
  `control.def.file`, `asp`, `spectra`, `spectral.variants`) and fits
  sigma0^2 and kappa jointly over the controls’ positives, the unstained
  cells and the bead negatives by non-negative least squares through the
  mixing matrix (I - H) o (I - H), each group projected onto its own
  design (reference spectrum, variant basis rediscovered on a 70%
  training split, AF rows). Events are selected automatically (scatter
  core and FSC-A/FSC-H singlets). The model is checked on held-out
  events (`calibration`), detectors whose sigma0 or kappa could not be
  identified are flagged, and clamped data (no negative value at or
  below zero) are detected, with Poisson weights with a floor returned
  in `clamped.weights`. `read.var`, `counts.per.unit` and `kappa.pooled`
  keep their meaning, so
  [`unmix.gls()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.gls.md)
  and
  [`unmix.af.gls()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.af.gls.md)
  take the result unchanged. Estimator options for validation, all off
  by default: `bead.af.rows`, `laser.split`, `per.control.quadratic`,
  `sigma0.by.class`, `sigma0.fallback`.
- [`get.fluor.variants()`](https://drcytometer.github.io/AutoSpectral/reference/get.fluor.variants.md):
  new `control.data` argument, the control’s events in place of reading
  its file.

### Changes

- [`get.spectral.variants()`](https://drcytometer.github.io/AutoSpectral/reference/get.spectral.variants.md)
  no longer fits a noise model or returns `noise.model` and
  `noise.floor`; run
  [`estimate.noise.model()`](https://drcytometer.github.io/AutoSpectral/reference/estimate.noise.model.md)
  after it. `noise.floor.tail.fraction` and `diagnostics` are
  deprecated.
- [`get.fluor.variants()`](https://drcytometer.github.io/AutoSpectral/reference/get.fluor.variants.md):
  the `"noise.floor"` attribute and `noise.floor.tail.fraction` are
  removed.
- [`fix.my.unmix()`](https://drcytometer.github.io/AutoSpectral/reference/fix.my.unmix.md):
  `spread.kappa` now defaults to `3`.
- [`fix.my.unmix()`](https://drcytometer.github.io/AutoSpectral/reference/fix.my.unmix.md):
  `bg.mode` now defaults to `"per.cell"`, the per-event autofluorescence
  assignment
  [`unmix.autospectral()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.autospectral.md)
  uses. Under it, no library row is dropped and no fluorophore frozen
  for its coupling to the library.
- [`fix.my.unmix()`](https://drcytometer.github.io/AutoSpectral/reference/fix.my.unmix.md)
  defaults: `unstained.threshold` `0.95` for the upper boundary only,
  with the lower boundary at the new `lower.unstained.threshold`
  (`0.99`); `source.events` `c( 200, 400 )`; `max.angle` `30`;
  `convergence.threshold` `0.003`; `convergence.quantile` `1`;
  `coefficient.decay` `0`; `leakage.channels = "negative"`.
- [`fix.my.unmix()`](https://drcytometer.github.io/AutoSpectral/reference/fix.my.unmix.md):
  `gate.on.bias` and `min.impact.ratio` are removed; the gate had no
  input left.

### Bug fixes

- [`fix.my.unmix()`](https://drcytometer.github.io/AutoSpectral/reference/fix.my.unmix.md):
  a coefficient without a standard error got full trust; it now gets
  none.

## AutoSpectral 1.8.7 (2026-10-09)

### New Features

- [`get.af.spectra()`](https://drcytometer.github.io/AutoSpectral/reference/get.af.spectra.md)
  now returns the AF spectra ranked by spectral angle to the mean AF
  spectrum (smallest angle first, row 1 is the mean), with rows renamed
  `AF1`, `AF2`, … in that order, so the AF index is roughly continuous.
- Detector axis labels are now coloured by excitation laser in
  [`spectral.trace()`](https://drcytometer.github.io/AutoSpectral/reference/spectral.trace.md),
  [`spectral.heatmap()`](https://drcytometer.github.io/AutoSpectral/reference/spectral.heatmap.md),
  [`spectral.mismatch.plot()`](https://drcytometer.github.io/AutoSpectral/reference/spectral.mismatch.plot.md),
  [`spectral.reference.plot()`](https://drcytometer.github.io/AutoSpectral/reference/spectral.reference.plot.md),
  [`spectral.ribbon.plot()`](https://drcytometer.github.io/AutoSpectral/reference/spectral.ribbon.plot.md),
  [`spectral.variant.plot()`](https://drcytometer.github.io/AutoSpectral/reference/spectral.variant.plot.md)
  and
  [`spectral.variant.plot.dens()`](https://drcytometer.github.io/AutoSpectral/reference/spectral.variant.plot.dens.md)
  (new argument `color.by.laser`, default `TRUE`). Lasers come from
  `cytometer_database.csv`, using the cytometer in `asp` or, for
  functions without `asp` (now an optional argument there), the database
  column matching all detector names. Labels fall back to black if the
  detectors do not all map to the instrument’s detectors.

### Bug fixes

- In
  [`create.biplot()`](https://drcytometer.github.io/AutoSpectral/reference/create.biplot.md),
  spillover-spread boundary curves now stop where they reach the axis
  limits instead of continuing along the plot edge.
- In
  [`create.biplot()`](https://drcytometer.github.io/AutoSpectral/reference/create.biplot.md),
  the x-direction spillover-spread boundaries are drawn in data order
  (`geom_path()`); `geom_line()` sorted them by x, interleaving the
  positive- and negative-y branches into a zigzag.

## AutoSpectral 1.8.6 (2026-09-30)

### New Features

- [`read.fcs.clean()`](https://drcytometer.github.io/AutoSpectral/reference/read.fcs.clean.md)
  is now exported. This is the FCS reader used by
  [`get.spectra.automated()`](https://drcytometer.github.io/AutoSpectral/reference/get.spectra.automated.md)
  (saturation removal, scatter-maximum removal and two-pass Area/Height
  singlet gating), made available so that related samples can be cleaned
  identically elsewhere (e.g., `FlowCodeUnmix::unmix.backbone()`).

### Bug fixes

- [`estimate.residual.spillover()`](https://drcytometer.github.io/AutoSpectral/reference/estimate.residual.spillover.md)
  now accepts `negative.mask` as a vector (one value per event, applied
  to every target), as documented. Previously a vector only set the
  first target column, leaving every other target with no negative
  events.
- [`apply.gate()`](https://drcytometer.github.io/AutoSpectral/reference/apply.gate.md)
  now always returns a matrix (or data frame), including when the gate
  retains a single event.

## AutoSpectral 1.8.4 (2026-09-23)

### Bug fixes

- In
  [`tune.gate()`](https://drcytometer.github.io/AutoSpectral/reference/tune.gate.md)
  and
  [`define.gate.landmarks()`](https://drcytometer.github.io/AutoSpectral/reference/define.gate.landmarks.md),
  the regex string used to identify unstained (or AF) controls wasn’t
  anchored properly.
- Negative or unstained samples are more systematically identified for
  [`clean.controls()`](https://drcytometer.github.io/AutoSpectral/reference/clean.controls.md)
  to avoid running AF removal on these.
- In
  [`refine.fluorophore.spectra()`](https://drcytometer.github.io/AutoSpectral/reference/refine.fluorophore.spectra.md),
  AF will now be processed alongside other fluorophores if it is present
  in `spectra`. This failed previously.
- Updates to the default values in
  [`get.af.spectra()`](https://drcytometer.github.io/AutoSpectral/reference/get.af.spectra.md)
  affecting deduplication and refinement.
- The `refine` section of
  [`get.af.spectra()`](https://drcytometer.github.io/AutoSpectral/reference/get.af.spectra.md)
  should now run faster: kNN searching was being repeated per problem
  group, and the SOM dimensions on the problematic cells were being
  allowed to go very high.

## AutoSpectral 1.8.3 (2026-09-22)

### New Features

- Unmixing calculation time is now estimated on a small sample of events
  when calling the slower unmixing methods (`AutoSpectral` with
  `spectral.variants` or the Poisson functions). This takes a small
  amount of time, so set `estimate.time` to `FALSE` if you want the
  fastest output.
- CSV files are now saved for similarity, hotspot and spillover spread
  matrices.
- Functions to replicate the workflow and figures in the manuscript have
  been added to `inst/scripts`. These may be generally useful for people
  wishing to perform comparisons between unmixing methods. See
  `compare_compensaid_folders.R`, `compare_unmix_folders.R`,
  `run_compensaid_comparison_example.R`,
  `run_unmix_comparison_specSymp.R` and `run_bead_cell_comparison.R`.

### Improvements

- The
  [`flowWorkspace::flowjo_biexp()`](https://rdrr.io/pkg/flowWorkspace/man/flowjo_biexp.html)
  has been replaced with an in-house logicle (biexponential) transform.
  This is essentially identical to
  [`flowCore::logicleTransform()`](https://rdrr.io/pkg/flowCore/man/logicleTransform.html)
  and allows a wider range of width basis values to be used, more
  fitting for spectral flow data.
- The Residual Model by [Cai et
  al.](https://doi.org/10.64898/2026.01.27.701929) is now used to
  calculate spillover spread robustly.
- FlowSOM is now moved to `Suggests` to eliminate heavy dependencies.
  Users who do not install `AutoSpectralRcpp` will need `FlowSOM` in
  order to assess `af.spectra` and `spectral.variants`.
- The `patchwork` has been replaced by `cowplot`.
- The
  [`sp::point.in.polygon()`](https://edzer.github.io/sp/reference/point.in.polygon.html)
  dependency has been replaced by an in-house version of the function.

### Bug fixes

- A previous change to reduce memory usage when calling
  [`unmix.folder()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.folder.md)
  left the FCS writing without access to the marker (antigen) labels.
  This is now fixed.
- FCS files that come with unmixed channels already present
  (FACSDiscover, A5SE, Xenith) should now have the original unmixed data
  channels removed properly, and imaging, scatter and time channels
  should be retained properly. Sorry, this took a while.

## AutoSpectral 1.8.2 (2026-09-12)

### New Features

- A `scripts` folder has been added. At the moment this contains
  primarily items related to producing figures for the manuscript, but
  example workflows may go in later.
- You can now pass `control.files` (a vector of files/file paths) to
  [`create.control.file()`](https://drcytometer.github.io/AutoSpectral/reference/create.control.file.md)
  in order to specify which files among all the control you wish to use,
  or where they are if they are not all in the same place.
- The `large.gate` option will now be filled automatically when creating
  the control file. This is done by referring to the
  `marker_database.csv` in inst/extdata, where markers have been tagged
  as `large.gate = TRUE` if they are expected to be expressed on larger
  (e.g., myeloid) cells.
- A new `refine` loop has been added to
  [`get.fluorophore.spectra()`](https://drcytometer.github.io/AutoSpectral/reference/get.fluorophore.spectra.md).
  This works by unmixing each single-stained control and performing
  robust linear regression to check the accuracy of the spectrum used
  for the unmixing on all events in the control. The aim is to provide a
  check and correction if the pre-processing in
  [`define.flow.control()`](https://drcytometer.github.io/AutoSpectral/reference/define.flow.control.md),
  [`clean.controls()`](https://drcytometer.github.io/AutoSpectral/reference/clean.controls.md)
  and/or
  [`get.spectra.automated()`](https://drcytometer.github.io/AutoSpectral/reference/get.spectra.automated.md)
  has inadvertently excluded some of the key data. This has not been
  tested yet and is off by default.

### Improvements

- The Frisch-Waugh-Lovell theorem is now employed to speed up
  autofluorescence unmixing per cell in the R code.
- Better messaging in a few places. When calling
  [`unmix.fcs()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.fcs.md),
  for example, the active unmixing method is now printed to the console,
  whereas before this was only happening for the AutoSpectral methods.
- A `gate.boundary` can now be passed to
  [`unmixed.nxn.plot()`](https://drcytometer.github.io/AutoSpectral/reference/unmixed.nxn.plot.md)
  or
  [`unmixed.mxn.plot()`](https://drcytometer.github.io/AutoSpectral/reference/unmixed.mxn.plot.md)
  to apply a scatter gate on the data prior to plotting. Use
  [`define.gate.density()`](https://drcytometer.github.io/AutoSpectral/reference/define.gate.density.md)
  or
  [`define.gate.landmarks()`](https://drcytometer.github.io/AutoSpectral/reference/define.gate.landmarks.md)
  to construct the gate. Scatter coordinates must be passed as part of
  the input data matrix. For example:

``` r
unmixed.nxn.plot(
unmixed.data = cbind(my.unmixed.data, original.fsc.ssc.data),
asp,
channels = colnames(my.unmixed.data),
gate.boundary = my.gate
scatter.param = colnames(original.fsc.ssc.data)
)
```

- You can compare two sets of pre-calculated unmixed data (e.g., OLS vs
  WLS) using
  [`compare.unmixed.data()`](https://drcytometer.github.io/AutoSpectral/reference/compare.unmixed.data.md).
  See also
  [`compare.unmix()`](https://drcytometer.github.io/AutoSpectral/reference/compare.unmix.md).

### Bug fixes

- File names on the key output plots and CSV files from
  [`get.fluorophore.spectra()`](https://drcytometer.github.io/AutoSpectral/reference/get.fluorophore.spectra.md)
  and
  [`get.af.spectra()`](https://drcytometer.github.io/AutoSpectral/reference/get.af.spectra.md)
  will now be unique through the use of timestamping. In the case of
  [`get.af.spectra()`](https://drcytometer.github.io/AutoSpectral/reference/get.af.spectra.md),
  the FCS filename or `title` will be included.
- If gating fails for any control in
  [`define.flow.control()`](https://drcytometer.github.io/AutoSpectral/reference/define.flow.control.md),
  all events will be taken as a fallback.

## AutoSpectral 1.8.1 (2026-09-03)

### New Features

- New metrics for comparing spectral profiles (e.g., beads vs. cells).
- Dynamic scatter scaling for gating plots.
- Plotting and comparison workflow functions used for the manuscript are
  included.
- Spillover spread boundaries can be included on
  [`create.biplot()`](https://drcytometer.github.io/AutoSpectral/reference/create.biplot.md)
  if you supply `spectral.variants`, which now calculates those as part
  of its workflow.
- Spectral correction functions are now included as they have reached a
  useful stage of development.

### Improvements

- Unmixing for AF extraction should be faster by default now due to
  switching off the `refine` option in
  [`get.af.spectra()`](https://drcytometer.github.io/AutoSpectral/reference/get.af.spectra.md),
  which does not help appreciably for low AF samples such as PBMCs and
  mouse splenocytes.
- The unstained samples will now be matched to “Negative” or “AF” when
  calling
  [`create.control.file()`](https://drcytometer.github.io/AutoSpectral/reference/create.control.file.md),
  reducing the “No match” output messaging.
- More fluorophore synonyms for automated matching.

### Bug fixes

- Gates with negative coordinates or otherwise slightly out of bounds
  due to rounding of the contour should now work without errors.
- The Spectral Reference QC plots are now produced in the specified
  `plot.dir` correctly.
- If unnamed channels are passed to
  [`unmixed.mxn.plot()`](https://drcytometer.github.io/AutoSpectral/reference/unmixed.mxn.plot.md)
  or
  [`unmixed.nxn.plot()`](https://drcytometer.github.io/AutoSpectral/reference/unmixed.nxn.plot.md),
  they are now dropped with a warning.

## AutoSpectral 1.8.0 (2026-08-26)

### New Features

- Multiple controls can now be processed for a given fluorophore. This
  means you can extract the spectrum of a single fluorophore from two or
  more controls (e.g., comparing beads and cells for APC) in order to
  decide which to use. The duplicate(s) must be removed prior to
  unmixing, and there are now some checks to assist with removing
  duplicates and preventing bad mixing matrices being passed through to
  unmixing.
- An unstained cell-based control is no longer obligatory for the
  spectral extraction pipelines, either
  [`get.spectra.automated()`](https://drcytometer.github.io/AutoSpectral/reference/get.spectra.automated.md)
  or
  [`define.flow.control()`](https://drcytometer.github.io/AutoSpectral/reference/define.flow.control.md)
  plus
  [`clean.controls()`](https://drcytometer.github.io/AutoSpectral/reference/clean.controls.md)
  plus
  [`get.fluorophore.spectra()`](https://drcytometer.github.io/AutoSpectral/reference/get.fluorophore.spectra.md).
  You will still need an unstained cell control or controls for
  autofluorescence extraction via
  [`get.af.spectra()`](https://drcytometer.github.io/AutoSpectral/reference/get.af.spectra.md)
  and also in
  [`get.spectral.variants()`](https://drcytometer.github.io/AutoSpectral/reference/get.spectral.variants.md),
  but that only applies if you are using the AutoSpectral unmixing
  functions as opposed to OLS or WLS.
- When calling
  [`create.control.file()`](https://drcytometer.github.io/AutoSpectral/reference/create.control.file.md),
  you can now specify the location where the CSV file will be written
  using `output.dir`.

### Improvements

- Faster FCS reading and unmixing thanks to improvements to the
  AutoSpectralRcpp backend suggested by Paul Heisig.
- Better memory handling throughout using restricted reading of only the
  needed parts of FCS files, removing redundant reads.
- Faster plotting by reducing redundant density/contour calculations.
- Faster plotting by side-stepping `ggsave` and using `fast` in `ragg`.

### Bug fixes

- Many small things.
- Handling of edge cases with weighting (WLS) using a noise floor cutoff
  to prevent approaching infinity.

## AutoSpectral 1.7.1 (2026-07-30)

### New Features

- Support for the ChallenBio CytoStellar cytometer. Call `cytostellar`
  or any unique string, e.g., `cyt` (see below), when calling
  [`get.autospectral.param()`](https://drcytometer.github.io/AutoSpectral/reference/get.autospectral.param.md).

### Improvements

- Replaced `get.autospectral.param.a8` and `s8` individual functions
  with a new generic one for “FACSDiscover” cytometers. This is designed
  to be future-proof for the new FACSDiscover A7 and any variants
  thereof. Should be backwards compatible. You may now call `discover`
  for any of these, although `a8` and `s8` will still work.
- Cytometer calling in
  [`get.autospectral.param()`](https://drcytometer.github.io/AutoSpectral/reference/get.autospectral.param.md)
  is now case-insensitive.
- Variant extraction via
  [`get.spectral.variants()`](https://drcytometer.github.io/AutoSpectral/reference/get.spectral.variants.md)
  is now parallelized at the level of the SOM rather than via a
  memory-intensive `parLapply` loop. Should be faster.
- SOM mapping is now available via an in-house port of EmbedSOM’s
  batched SOM if you install `AutoSpectralRcpp`.
- When calling
  [`get.spectra.automated()`](https://drcytometer.github.io/AutoSpectral/reference/get.spectra.automated.md),
  you may elect not to gate on the singlets by setting
  `remove.doublets = FALSE`. Default behavior is unchanged.

### Bug fixes

- Some patches and improvements to
  [`test.af.accuracy()`](https://drcytometer.github.io/AutoSpectral/reference/test.af.accuracy.md)
  and `sim.flow.data`, the testing functions for unmixing algorithm
  accuracy and development.
- Patch for issue causing a crash when reading or writing large FCS
  files

## AutoSpectral 1.7.0 (2026-07-25)

### Improvements

- Set “joint” pipeline as the default for AutoSpectral unmixing in
  [`unmix.fcs()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.fcs.md)
  and
  [`unmix.folder()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.folder.md).

## AutoSpectral 1.6.4 (2026-07-20)

### Improvements

- Reduced default number of variants produced by
  [`get.spectral.variants()`](https://drcytometer.github.io/AutoSpectral/reference/get.spectral.variants.md)
  by dropping `som.dim` from `10` to `5`, which speeds up the unmixing
  1.5 - 3x. Profiling suggests the impact on unmixing quality is
  minimal.
- More markers.

### Bug fixes

- `get.bd.spectra()` was looking for a `SPILL` keyword, but the newer
  FCS files from the A8 and S8 use `$SPILL`. Fixed.

## AutoSpectral 1.6.3 (2026-07-19)

### Improvements

- Installation should now be simplified by setting remote install sites.
- More fluorophores
- More markers
- More spectral references for the Aurora

### Bug fixes

- Add missing documentation for internal functions.

## AutoSpectral 1.6.2 (2026-07-13)

### Improvements

- Voltage consistency checks are now applied when reading in the
  single-stained control files to ensure all samples have been recorded
  on the same settings. Similarly, the voltages/gains read from the
  single-stained controls are kept for checking sample FCS files when
  performing unmixing, to ensure that the samples were acquired on the
  same settings. Inconsistencies in this regard will prompt a warning,
  since AutoSpectral does not have the ability to access individual
  instrument linearity or QC information, which would be required to
  accurately adjust the unmixing for different acquisition settings.
- When loading in the data via
  [`define.flow.control()`](https://drcytometer.github.io/AutoSpectral/reference/define.flow.control.md),
  there are now checks for low event counts after applying the gates. If
  any contrl sample has below `asp$min.cell.warning.n` (default is 500)
  events left, a fallback approach is triggered, defining a new gate
  using
  [`define.gate.landmarks()`](https://drcytometer.github.io/AutoSpectral/reference/define.gate.landmarks.md)
  for that control sample. This is designed to catch situations where
  users haven’t understood how to use the gating and have not defined
  gating groups in the control file or provided pre-determined gates.

## AutoSpectral 1.6.1 (2026-07-12)

### Improvements

- Better peak channel assignment handling for the various versions of
  the Aurora. When an instrument lacks particular channels that would be
  assigned as the peak, the spectral reference library is used to infer
  the next best peak, either by looking at the reference for the
  fluorophore, if available, or by looking at the mean signature for
  other fluorophores with the same peak emission.

### Bug fixes

- 7-AAD peak channel had a typo for the Aurora.

## AutoSpectral 1.6.0 (2026-07-01)

### New Features

- Automated spectral profile extraction using approaches developed by
  Nathan Laniewski in `flowState`. This simplifies the workflow
  considerably, and eliminates the need for gating, which was a key
  cause of stress. The new automated approach employs projection
  orthogonalization to determine the peak channel (which way is the
  control going that isn’t like the autofluorescence?), and uses cosine
  filtering (which events are least contaminated by AF?) to find the
  clean spectral signatures.
- New joint unmixing pipeline
  ([`unmix.autospectral.joint()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.autospectral.joint.md)),
  implemented in C++, using covariance-weighted spillover and residual
  alignment to solve autofluorescence and fluorophore assignment
  together rather than sequentially. Structurally collinear fluorophore
  pairs (e.g., APC/BUV661) are handled via joint-pair conflict
  resolution so genuine double-positive signal isn’t suppressed. Seven
  new tuning parameters (`n.af.passes`, `cell.weight`, `noise.floor`,
  `alpha`, `collinear.threshold`, `joint.pair.resolution`,
  `refine.af.quantile`) are now wired through both
  [`unmix.fcs()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.fcs.md)
  and
  [`unmix.folder()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.folder.md).
- [`calculate.optimize.necessity()`](https://drcytometer.github.io/AutoSpectral/reference/calculate.optimize.necessity.md)
  to determine which cells actually require per-cell fluorophore
  optimization, avoiding unnecessary computation.
- Multipass autofluorescence refinement using a matching-pursuit
  approach, with fixed pass-1 baseline denominators to prevent noise
  from dominating the highest-abundance cells in later passes.
- `simulate.flow.data()` generates synthetic ground-truth data by
  summing single-stained controls, providing a benchmark for
  false-negative rates on double-positive populations.
- New AF autofluorescence comparison and benchmarking functions for
  evaluating accuracy against ground truth.
- A merging of the approaches for per-cell autofluorescence assignment
  using the covariance structure:
  [`assign.af.joint.cov()`](https://drcytometer.github.io/AutoSpectral/reference/assign.af.joint.cov.md)
  to assess how autofluorescence variation impacts fluorophore values,
  with joint scoring of residuals. This improves on the existing
  residual- and projection-based AF assignment methods.
- Extension of the variance-covariance error propagation plus residuals
  scoring metric to per-cell fluorophore optimization. This avoids the
  previous need to optimize in the reduced space of only positive
  fluorophores in each cell, which was responsible for discontinuities
  appearing in several data sets around zero.
- Legacy mode support. All pre-existing workflows remain intact, but
  some must be accessed via a `legacy` argument in the function calls.
- AutoSpectral landing page. Type
  [`?AutoSpectral`](https://drcytometer.github.io/AutoSpectral/reference/AutoSpectral.md)
  in your IDE to open a workflow overview with links to key functions
  and articles.
- FCS 3.1 compliance. Modified FCS files now carry the `$ORIGINALITY`,
  `$LAST_MODIFIER`, and `$LAST_MODIFIED` keywords per the FCS 3.1
  standard.

### Improvements

- C++ accelerated FCS reading and writing via `AutoSpectralRcpp`.
  Adapted from work by Samuel Granjeaud.
- Much faster plotting throughout, using a combination of point
  downsampling, raster rendering (`ragg`/`scattermore`), and C++
  acceleration when `AutoSpectralRcpp` is available.
- Faster variant and AF spectra determination via `EmbedSOM` when
  `AutoSpectralRcpp` is installed.
- `viridis` added as a dependency for improved colour scaling in density
  plots.
- Support for `patchwork` to allow manual faceting and combination of
  plots.
- Spectral reference library updated with additional entries.
- Scatter-matching via k-nearest neighbours for higher precision.
- Cosine filtering of unstained samples against the fluorophore spectral
  profiles to reduce potential errors when the “unstained” isn’t
  actually completely unstained.
- Cosine filtering and kNN background matching for
  `get.spectra.variants()` to reduce undesireable influence of
  autofluorescence.
- Non-negative clamping of spectral profiles to prevent artefactual
  negative spectral values propagating into unmixing.
- Type-checking and validation added at function entry (e.g.,
  [`get.spectral.variants()`](https://drcytometer.github.io/AutoSpectral/reference/get.spectral.variants.md))
  to guard against deprecated positional arguments silently corrupting
  subsequent parameters, with explicit error messages.
- Cell weighting is now enabled by default for the ID7000, and detection
  thresholds have been relaxed for this platform.
- `NAMESPACE` injection for optional dependencies (`AutoSpectralRcpp`,
  `EmbedSOM`) replaced with
  [`requireNamespace()`](https://rdrr.io/r/base/ns-load.html) calls for
  a safer, more portable pattern.
- Removed the `cairo` and `methods` package dependencies.
- Defensive `tryCatch` wrapping around plotting calls, and guards
  against unintended matrix-to-vector dropping.
- Guards added for low cell count edge cases to prevent dimension
  errors.
- General function and code cleanup throughout.

### Bug fixes

- Keywords issue causing files from BD instruments to occasionally emit
  scrambled data should now be fixed. Only whitelisted channels are
  preserved from the input raw FCS files.
- Fixed handling of negative autofluorescence spectra in normalization
  and plotting.
- Fixed hexbin rendering in N x N plots.
- Fixed a typo (`apply` should have been `lapply`).
- Various fixes to get
  [`unmix.fcs()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.fcs.md)
  passing its test suite again.

## AutoSpectral 1.5.6 (2026-04-21)

### Improvements

- M x N and N x N plotting of unmixed data using
  [`unmixed.mxn.plot()`](https://drcytometer.github.io/AutoSpectral/reference/unmixed.mxn.plot.md)
  and
  [`unmixed.nxn.plot()`](https://drcytometer.github.io/AutoSpectral/reference/unmixed.nxn.plot.md)
- Calculate the secondary stain index per “Evaluating the performance of
  Slingshot SpectraComp particles as universal single stain controls in
  flow cytometry” by Oliveira et al. The index is defined in [Morgado
  (2020)](https://wi.mit.edu/sites/default/files/2021-05/20200504_Post-it_Secondary_Stain_Index_Final.pdf).
  Call
  [`calculate.ssi()`](https://drcytometer.github.io/AutoSpectral/reference/calculate.ssi.md).
- Plot the mismatch between two spectral profiles (e.g., beads
  vs. cells) as in the paper by [Mage, Konecny and Mair
  (2026)](https://doi.org/10.1002/cyto.a.70044) (previously a pre-print)
  on unmixing-dependent spread. Call `ppectral.mismatch.plot()`.
- Compare unmixing of the same data side-by-side with two different
  spectral mixing matrices. Call
  [`compare.unmix()`](https://drcytometer.github.io/AutoSpectral/reference/compare.unmix.md).
- Multiple file formats when creating plots: pdf, tiff, png, jpg, etc.

### Bug fixes

- Now passing random seed from `asp$downsample.seed` throughout.
- Fixed an issue where
  [`spectral.variant.plot()`](https://drcytometer.github.io/AutoSpectral/reference/spectral.variant.plot.md)
  would not push the plot to the viewer.

## AutoSpectral 1.5.5 (2026-04-18)

### Improvements

- More fluorophores.
- More A5SE spectral signatures.

### Bug fixes

- Spectral normalization to the peak channel (L-inf) when reading
  spectral profiles from BD S8/A8 FCS files.

## AutoSpectral 1.5.4 (2026-04-13)

### Improvements

- More fluorophores.
- More markers.

### Bug fixes

- A change to
  [`validate.control.file()`](https://drcytometer.github.io/AutoSpectral/reference/validate.control.file.md)
  to permit duplication of the unstained samples in the control file.
  Necessary for integration with the new `AutoSpectralHelper` app.

## AutoSpectral 1.5.3 (2026-03-31)

### Improvements

- Change to only create output folders on an as-needed basis.
- Improve fluorophore matching to take the longest fluorophore name
  found.
- Fix Xenith transformation settings.
- Add spectral references for the Xenith.

### Bug fixes

- A patch to allow per-cell fluorophore optimization when only a single
  fluorophore is present in the data. This was being blocked by checks
  on the structure of the spectral variants being passed.

## AutoSpectral 1.5.2 (2026-03-26)

### Bug fixes

- A patch for
  [`get.af.spectra()`](https://drcytometer.github.io/AutoSpectral/reference/get.af.spectra.md)
  to better handle situations where a given AF spectrum is essentially
  inverted, with the greatest magnitude signal being negative. This
  occurs occasionally on the FACSDiscover S8 and A8 cytometers. The
  spectra will now be kept as negative, since this provides better
  unmixing, empirically. For the plotting, any negative spectra will be
  inverted to avoid issues with scaling.
- A patch for
  [`get.af.spectra()`](https://drcytometer.github.io/AutoSpectral/reference/get.af.spectra.md)
  to exclude plotting of the unmixed data on biplots when only a single
  fluorophore is being unmixed (so only one axis can be drawn).
- Exclusion of a problematic keyword from BD FACSDiscover files. This
  affects
  [`define.keywords()`](https://drcytometer.github.io/AutoSpectral/reference/define.keywords.md),
  which updates the keywords after unmixing. Files were being produced,
  but the keyword headers were corrupted.
- Patch for some annoying keywords issues affecting writing of
  FACSymphony A5SE files.
- Patch to remove extra raw channels from unmixed Xenith files by
  default.
- Rearrange the arguments for
  [`tune.gate()`](https://drcytometer.github.io/AutoSpectral/reference/tune.gate.md),
  [`define.gate.landmarks()`](https://drcytometer.github.io/AutoSpectral/reference/define.gate.landmarks.md)
  and also
  [`define.gate.density()`](https://drcytometer.github.io/AutoSpectral/reference/define.gate.density.md)
  to put the `gate.name` argument earlier. The default value for
  `gate.name` has been removed because the user should be providing
  this.
- Patch to restore the functionality of `include.raw` (include the raw
  spectral data in the unmixed FCS file) in
  [`unmix.fcs()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.fcs.md).

## AutoSpectral 1.5.1 (2026-03-26)

### Bug fixes

- A patch for
  [`get.spectral.variants()`](https://drcytometer.github.io/AutoSpectral/reference/get.spectral.variants.md)
  to resolve an issue that occurred when only a single fluorophore was
  being assessed.

## AutoSpectral 1.5.0 (2026-03-25)

### Improvements

- New gating approach adapted from `flowstate`. This uses cellular
  landmarks to identify the position of key populations on forward and
  side-scatter. Essentially, we backgate. This means that you can use
  well-expressed markers on known cell populations (think CD3, CD19,
  CD14) to define the location of your cells. This is fast, appears to
  be pretty robust, and should be easy for you, the user, to change how
  it works. Control over this is provided via the CSV control file
  spreadsheet using two new columns: “gate.name” to define which
  controls should share the same gate, and “gate.define” (TRUE/FALSE) to
  specify which samples should be used to define the gate boundaries
  (e.g., we might use CD4 but not TIM-3 or IL-4).
- To assist with the new gating, there is a
  [`tune.gate()`](https://drcytometer.github.io/AutoSpectral/reference/tune.gate.md)
  function that allows you to put in a range of parameters to quickly
  see the impact on the gate boundary prior to running
  [`define.flow.control()`](https://drcytometer.github.io/AutoSpectral/reference/define.flow.control.md).
- Native, faster FCS read/write functionality adapted from `flowstate`.
- FCS file concatenation via
  [`concatenateFCS()`](https://drcytometer.github.io/AutoSpectral/reference/concatenateFCS.md).
- Faster gating by reducing
  [`MASS::kde2d`](https://rdrr.io/pkg/MASS/man/kde2d.html) calls and
  allowing C++ kernel density estimation if `AutoSpectralRcpp` is
  installed.
- Faster plotting along the same lines.
- Hopefully graceful error handling during
  [`clean.controls()`](https://drcytometer.github.io/AutoSpectral/reference/clean.controls.md).
- Hopefully graceful error handling with diagnostic plotting during gate
  definition, both with the gate.define functions and directly in
  [`define.flow.control()`](https://drcytometer.github.io/AutoSpectral/reference/define.flow.control.md).
- Success/failure reporting from
  [`clean.controls()`](https://drcytometer.github.io/AutoSpectral/reference/clean.controls.md).
- Reduced memory usage when unmixing.
- Chunking of files when unmixing to support unmixing of any size of
  file.
- Spectral signature QC when running
  [`get.fluorophore.spectra()`](https://drcytometer.github.io/AutoSpectral/reference/get.fluorophore.spectra.md).
- Autofluorescence profile QC when running
  [`get.af.spectra()`](https://drcytometer.github.io/AutoSpectral/reference/get.af.spectra.md).
- Faster processing in
  [`get.af.spectra()`](https://drcytometer.github.io/AutoSpectral/reference/get.af.spectra.md)
  through integration of `AutoSpectralRcpp`, when available.
- Additional checks on FCS files when setting up and unmixing:
  consistency in the spectral channels used for unmixing, both in the
  names and the voltages/gains.

## AutoSpectral 1.0.0 (2026-02-10)

### Improvements

- Version 1.0.0 brings a revamp to how AutoSpectral identifies the best
  spectra on a per-cell basis. The theory behind it remains the same–we
  are still trying to identify the variation in the autofluorescence and
  fluorophores that best reduces the residual on a per-cell basis. Now,
  however, we do not need to do that using brute force. Instead, we can
  search only through variants (or autofluorescences) that align with a
  given cell’s residual. Thus we can pre-screen the variants to a select
  few and then test just those. This means we can figure out the
  solution in way less time. It also means that a native R
  implementation of the algorithm is possible in R in a somewhat
  reasonable time frame. So, that may help for anyone struggling to use
  the fast C++ version in `AutoSpectralRcpp`. Specifics on this will be
  detailed in an article on GitHub and Colibri Cytometry.
- Since we can now quickly identify which variants are useful for a
  given cell, we can test more variants, allowing a finer-grained view
  of the variation, which may improve unmixing quality.
- Autofluorescence extraction and fluorophore variation extraction are
  now modified to allow searching for more variation, focusing on
  “problematic” cells that remain far from where they should be when the
  first batch of variation is applied. This is most helpful for
  extracting autofluorescence in complex tissue samples, where
  AutoSpectral previously struggled to deal with the last few messy
  cells. To enable this, set `refine=TRUE`.
- Speed in unmixing should be the biggest change, particularly if you
  run using `AutoSpectralRcpp`.
- When extracting autofluorescence using
  [`get.af.spectra()`](https://drcytometer.github.io/AutoSpectral/reference/get.af.spectra.md),
  you can now get a set of plots showing you the unmixed data for the
  channels most affected by the autofluorescence (“worst channels”). The
  same channels will be plotted after a single round of autofluorescence
  extraction per cell (as in AutoSpectral v0.9.2 and earlier) as well as
  after the second round, using data from more difficult cells. To see
  this, run with `refine = TRUE`.
- Autofluorescence is now assigned to each cell using a shortcut to
  “project” where the AF will impact on fluorophore or residual space.
  This is especially fast for residual-based assignment.
- Perhaps most importantly, discontinuities that sometimes appeared in
  the data after unmixing using per-cell-fluorophore optimization,
  particularly with the “fast” approximation, should now be gone or at
  least greatly diminished.

### Bug fixes

- Deprecation warnings in 0.9.1 were not done properly, causing errors
  when the deprecated arguments were specified. That should now be
  fixed.

## AutoSpectral 0.9.1 (2026-01-15)

### Improvements

- Faster OLS and WLS unmixing for per-cell optimization in R in
  [`unmix.autospectral()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.autospectral.md).
  Perhaps this should be classified as a bug fix. The use of singular
  value decomposition rolled out in 0.9.0 will remain for matrix
  unmixing, but for per-cell optimization loops where the unmixing
  matrix is recalculated multiple times, a faster version is needed.
  [`unmix.ols.fast()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.ols.fast.md)
  and
  [`unmix.wls.fast()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.wls.fast.md)
  use [`solve()`](https://rdrr.io/r/base/solve.html) for this and have
  been benchmarked as the best among variously tested options for base R
  unmixing.

### Lifecycle warnings

- The `calculate.error` option for calculation of root mean squared
  error (RMSE) has been deprecated as it slows down the unmixing and
  does not meaningfully measure the unmixing improvement.
- The `time.clean` option for
  [`clean.controls()`](https://drcytometer.github.io/AutoSpectral/reference/clean.controls.md)
  will be deprecated. This uses PeacoQC for time-based cleaning of
  single-stained control files. I’ve yet to see this have an impact.
- The `trim` option for
  [`clean.controls()`](https://drcytometer.github.io/AutoSpectral/reference/clean.controls.md)
  will be deprecated.

### Bug fixes

- Switch to FlowSOM for `SOM()` support.
  [`EmbedSOM::SOM()`](https://rdrr.io/pkg/EmbedSOM/man/SOM.html) appears
  to have a compilation error for Mac and has been removed from CRAN.
  Note that FlowSOM must be installed separately using BiocManager.
- Patch to writing of “-A” in the channel names of FCS files. This was
  implemented in 0.9.0 but was incorrectly applied to all channels
  rather than just the fluorescence parameters.

### Notes

- Dependencies have been slimmed down. `tidyr`, `dplyr` and `rlang` have
  all been removed in favor of base R. Base R packages `stats`, `utils`
  and `grDevices` are called via `::` rather than imported into the
  NAMESPACE.

## AutoSpectral 0.9.0 (2025-12-23)

### New features

- Unmixing matrix can be saved via save.unmixing.matrix()
- Weights can be calculated via calculate.weights()
- Plotting of unmixing matrix in get.fluorophore.spectra

### Improvements

- More stable, faster parallel backend allowing mclapply in Mac when
  appropriate.
- Changes to get.spectral.variants, including permanent fixing of
  previously user-modifiable parameters and low-level denoising of
  spectra.
- More checks in check.control.file.
- Faster AutoSpectral unmixing in base R.
- Adjustments to reduce any discontinuities produced during unmixing.
- See also updates in AutoSpectralRcpp, including a large speed up and
  general improvement to the Poisson IRLS unmixing.
- Calculation of the unmixing matrix (Moore-Penrose pseudoinverse) will
  now be done using singular value decomposition
  [`svd()`](https://rdrr.io/r/base/svd.html) for numerical stability for
  all approaches. Up to now, it has been done with normal equations via
  [`solve()`](https://rdrr.io/r/base/solve.html). This should be better
  in edge cases. In most cases, the only difference will be floating
  point error. Calculation time is equivalent because almost all of the
  computational effort is on projecting the raw data into the unmixed
  space via the unmixing matrix, not calculating the unmixing matrix.
- FCS files will now be written with “-A” in the channel names, e.g.,
  “PE-A” rather than just “PE”.

### Bug fixes

- Bug patch for situations with beads using internal negatives in
  get.fluor.variants
- Patch to
  [`reload.flow.control()`](https://drcytometer.github.io/AutoSpectral/reference/reload.flow.control.md)
  bug affecting ID7000 samples.
- Patch to
  [`define.flow.control()`](https://drcytometer.github.io/AutoSpectral/reference/define.flow.control.md)
  affecting universal negative definitions and impacting on
  [`clean.controls()`](https://drcytometer.github.io/AutoSpectral/reference/clean.controls.md).
- Patch to
  [`check.control.file()`](https://drcytometer.github.io/AutoSpectral/reference/check.control.file.md)
  affecting Opteon samples.

------------------------------------------------------------------------

## AutoSpectral 0.8.7 (2025-12-01)

### New features

- Support for Symphony A5 SE
- Support for Cytek Northern Lights
- Shiny app for control file setup via AutoSpectralHelper
- Marker names will now be added to the control file based on matches in
  the FCS file names, where possible.
- The Hotspot(TM) matrix will be calculated and plotted as per [Mage,
  Konecny and Mair (2026)](https://doi.org/10.1002/cyto.a.70044)
  (previously a pre-print).

### Improvements

- More improvements to plotting.
