# Run the AutoSpectral Pipeline from Controls to Unmixed Files

Runs the whole noise-model pipeline in one call, writing a stage table
as it goes so that a run that stops (an error, an interruption, a
computer that went to sleep) can be started again with the same call and
carries on from where it stopped: finished stages whose inputs are
unchanged are kept, and files already unmixed are not unmixed again.

The stages, in order:

1.  `control.file`:
    [`check.control.file()`](https://drcytometer.github.io/AutoSpectral/reference/check.control.file.md).
    Errors (missing or unreadable files, mixed cytometers or parameters)
    stop the run; warnings are recorded.

2.  `samples`: the per-sample table of the FCS files in `fcs.dir`: which
    AF profile each cell file is unmixed with, beads or cells. A cell
    file without an AF profile stops the run here, before any heavy
    work, naming the files (see `af.assignment` and `samples`).

3.  `spectra`: the fluorophore spectra, given in `spectra`, or extracted
    from the controls with
    [`get.spectra.automated()`](https://drcytometer.github.io/AutoSpectral/reference/get.spectra.automated.md).

4.  The preparation of
    [`prepare.unmixing()`](https://drcytometer.github.io/AutoSpectral/reference/prepare.unmixing.md):
    one `af.profile: <name>` stage per unstained sample, then `spread`,
    `noise.model`, `variant.terms`, `settled.spread` and `af.bend`.

5.  `correction`: Spectral Correction
    ([`set.model.corrections()`](https://drcytometer.github.io/AutoSpectral/reference/set.model.corrections.md))
    of each correction group of the sample table (see `correction`), its
    tables and figures in `spectral_correction/`. Skipped when no file
    has a group. A group whose inputs are unchanged is kept. The
    corrected rows each group's files are unmixed with can be unticked
    in `corrections_active.csv` (columns `group`, `fluorophore`,
    `active`; the app's Review page writes it); a changed tick unmixes
    that group's files again.

6.  `unmix`: each sample file unmixed with
    `unmix.fcs( pipeline = "noise" )` into `unmixed/<folder>/` of the
    output folder, a file of a correction group with its group's active
    corrected rows. Each file is recorded in `unmixed_files.csv` once
    written; a file is unmixed again only when its inputs (the model,
    its corrections, its row of the sample table, the unmixing settings,
    the file itself) changed or its output is missing. A file without
    every detector of the model (for example one from another cytometer)
    is marked `"failed"`, with the missing detectors in its messages,
    and the other files are unmixed.

The run stops on missing or unreadable inputs and on an error raised by
a step. The steps' own quality checks (a noise calibration out of band,
a spread that did not settle, a control with few positives) only warn;
their warnings are recorded in the stage's `messages` and the run
carries on. One run at a time can use an output folder: the run holds
`run.lock` in it while it goes on, and a second run there stops at once
(a lock left by a process that has ended is replaced). A stage that
fails leaves the stage table, the model as it stood after the last
finished stage, and all finished stages' outputs on disk. Read the
progress, also from another R session while the run goes on, with
[`read.run.status()`](https://drcytometer.github.io/AutoSpectral/reference/read.run.status.md).

## Usage

``` r
run.autospectral(
  control.dir,
  control.def.file,
  fcs.dir,
  asp,
  output.dir = "AutoSpectral_run",
  spectra = NULL,
  unstained.samples = NULL,
  af.assignment = NULL,
  samples = NULL,
  variants = TRUE,
  af.shape.bend = TRUE,
  correction = c("table", "all", "folder", "none"),
  use.variants = FALSE,
  prior.lambda = 1,
  stop.after = NULL,
  figures = TRUE,
  spectra.args = list(),
  af.args = list(),
  spread.args = list(),
  noise.args = list(),
  terms.args = list(),
  settle.args = list(),
  correction.args = list(),
  correction.apply = NULL,
  unmix.args = list(),
  refit = FALSE,
  threads = NULL,
  verbose = TRUE
)
```

## Arguments

- control.dir:

  Character, folder of the single-stained control FCS files.

- control.def.file:

  Character, the control definition CSV.

- fcs.dir:

  Character, one or more folders of sample FCS files to unmix. FCS files
  in their subfolders are included; the unmixed files keep the
  subfolders under `unmixed/<folder>/`. File names must be unique across
  all of them.

- asp:

  The AutoSpectral parameter list.

- output.dir:

  Character, the run's folder: model, stage tables, figures and the
  unmixed files. Default `"AutoSpectral_run"`.

- spectra:

  Optional spectra: a matrix (fluorophores x detectors) or the path of a
  spectra CSV as saved by AutoSpectral. Default `NULL`: extracted with
  [`get.spectra.automated()`](https://drcytometer.github.io/AutoSpectral/reference/get.spectra.automated.md).

- unstained.samples:

  Optional named character vector of unstained cell FCS files outside
  the control file, one AF profile each, named by profile, or the path
  of a CSV with columns `af.profile` and `file` (see
  [`prepare.unmixing()`](https://drcytometer.github.io/AutoSpectral/reference/prepare.unmixing.md)).

- af.assignment:

  Optional AF profile of each sample file: one profile name for every
  cell file, or a vector named by file name. Needed when the run has
  more than one AF profile.

- samples:

  Optional per-sample table (a data frame or the path of a CSV) with
  columns `file`, `particle`, `af.profile` and optionally
  `correction.group`, as made by
  [`define.sample.table()`](https://drcytometer.github.io/AutoSpectral/reference/define.sample.table.md).
  Files are matched on their names; `af.assignment` is applied on top.

- variants, af.shape.bend:

  Logical, learn the spectral variant terms and the AF shape bends (see
  [`prepare.unmixing()`](https://drcytometer.github.io/AutoSpectral/reference/prepare.unmixing.md)).
  Defaults `TRUE`.

- correction:

  Spectral Correction groups: `"table"` (default) the sample table's
  `correction.group` column (none set: no correction); `"all"` one group
  of every cell sample file without one; `"folder"` one group per sample
  folder for files without one; `"none"` no correction. Bead files and
  the run's unstained samples are never in a group. A cell file in a
  group needs an AF profile.

- use.variants, prior.lambda:

  Unmixing settings, as in
  [`unmix.fcs()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.fcs.md).
  Defaults `FALSE` and `1`.

- stop.after:

  Optional stage name: end the run after that stage (`"control.file"`,
  `"samples"`, `"spectra"`, `"af.profiles"`, `"spread"`,
  `"noise.model"`, `"variant.terms"`, `"settled.spread"`, `"af.bend"`,
  `"correction"`). For example `"af.bend"` prepares the model without
  correcting or unmixing.

- figures:

  Logical, draw the steps' figures. Default `TRUE`.

- spectra.args:

  Named list of further arguments to
  [`get.spectra.automated()`](https://drcytometer.github.io/AutoSpectral/reference/get.spectra.automated.md).
  Its `singlet.quantiles` and `remove.doublets` also set the event
  gating of the spread, variant terms and settled spread, unless their
  own argument lists set them.

- af.args, spread.args, noise.args, terms.args, settle.args:

  As in
  [`prepare.unmixing()`](https://drcytometer.github.io/AutoSpectral/reference/prepare.unmixing.md).

- correction.args:

  Named list of further arguments to
  [`set.model.corrections()`](https://drcytometer.github.io/AutoSpectral/reference/set.model.corrections.md)
  (for example `max.events`, `smooth.updates`, `fixed.fluorophores`,
  `unstained`, `settings`).

- correction.apply:

  Optional character, the sample folders (as the run's file table names
  them: the sample folder's name, then any subfolder) whose files are
  unmixed with the corrected spectra, as Honeychrome's "Apply the
  corrections to the samples of": each cell file there that is not an
  unstained sample takes its own correction group, else the group of its
  folder, else the group of all samples; files of other folders keep the
  base spectra. `character( 0 )` keeps the corrections without using
  them. Default `NULL`: the files of the correction groups, each with
  its own group.

- unmix.args:

  Named list of further arguments to
  [`unmix.fcs()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.fcs.md).

- refit:

  As in
  [`prepare.unmixing()`](https://drcytometer.github.io/AutoSpectral/reference/prepare.unmixing.md).

- threads:

  Integer, threads. Default `asp$worker.process.n`.

- verbose:

  Logical. Default `TRUE`.

## Value

Invisibly, the run's status
([`read.run.status()`](https://drcytometer.github.io/AutoSpectral/reference/read.run.status.md)):
the stage table, the table of unmixed files and the model's path.

## See also

[`prepare.unmixing()`](https://drcytometer.github.io/AutoSpectral/reference/prepare.unmixing.md),
[`read.run.status()`](https://drcytometer.github.io/AutoSpectral/reference/read.run.status.md),
[`unmix.fcs()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.fcs.md)
