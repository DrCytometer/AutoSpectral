# 02 Creating the Control File

> **AutoSpectral v1.5.0+** uses an automated spectral extraction
> pipeline. If you are using
> [`get.spectra.automated()`](https://drcytometer.github.io/AutoSpectral/reference/get.spectra.automated.md)
> — which is the recommended approach for most users — this article
> describes everything you need. The legacy pipeline
> ([`define.flow.control()`](https://drcytometer.github.io/AutoSpectral/reference/define.flow.control.md)
> →
> [`clean.controls()`](https://drcytometer.github.io/AutoSpectral/reference/clean.controls.md)
> →
> [`get.fluorophore.spectra()`](https://drcytometer.github.io/AutoSpectral/reference/get.fluorophore.spectra.md))
> is still available; for gating-specific columns (`gate.name`,
> `gate.define`, `large.gate`, `is.viability`) used only by that
> pipeline, see the [Full
> Workflow](https://drcytometer.github.io/AutoSpectral/articles/01_Full_AutoSpectral_Workflow.html)
> and
> [Gating](https://drcytometer.github.io/AutoSpectral/articles/06_Gating.html)
> articles.

> **The AutoSpectral app:** from version 2.0 the app that builds the
> control file ships with AutoSpectral (it replaces the separate
> AutoSpectralHelper). Its Control file page runs
> [`create.control.file()`](https://drcytometer.github.io/AutoSpectral/reference/create.control.file.md)
> on the folder you choose, shows the table for editing and checks it.
> See [The AutoSpectral
> App](https://drcytometer.github.io/AutoSpectral/articles/AutoSpectral_App.html).
> This article explains what each column means, whichever way you build
> the file.

In this article we cover how to create a control file, which is an
essential first step in running AutoSpectral. The control file is a
specifically formatted CSV spreadsheet that tells AutoSpectral what each
of your single-stained control FCS files contains. AutoSpectral can fill
in much of the information automatically from the file names; you then
review and complete it before running the extraction.

``` r

library(AutoSpectral)
#> AutoSpectralRcpp detected: using Rcpp-accelerated readFCS and writeFCS.
```

## Setting up

To start, load the parameters for your cytometer. In this example we use
the Cytek Aurora with the example dataset from [Mendeley
Data](https://data.mendeley.com/datasets/xzt3h3gnx9/1).

``` r

asp <- get.autospectral.param(cytometer = "aurora")
```

Point AutoSpectral to the folder that contains **only** your
single-stained control FCS files.

``` r

control.dir <- "~/AutoSpectral_data/Aurora_example/Aurora_controls"
```

## Creating the draft control file

``` r

create.control.file(control.dir, asp)
```

This creates a CSV file (`fcs_control_file.csv` by default) that lists
every FCS file found in `control.dir`. Running
[`create.control.file()`](https://drcytometer.github.io/AutoSpectral/reference/create.control.file.md)
again will produce a numbered copy (`fcs_control_file_1.csv`, etc.)
rather than overwriting your edited file. It also returns the table
invisibly; with `write = FALSE` it only returns it.

From version 2.0,
[`create.control.file()`](https://drcytometer.github.io/AutoSpectral/reference/create.control.file.md)
fills in more for you:

- **Unstained controls**: a file is taken as unstained when “unstained”
  appears anywhere in its path, or “Unst” or “Unstain” is a word of its
  own in its name (“Unstim” does not count). An unstained cell control
  becomes `AF`, an unstained bead control `Negative`. A file with
  “negative” in its name also becomes `Negative`.
- **Cells or beads** (`control.type`): from the file name (“bead”
  without “cells”, or “cells” without “bead”), otherwise from forward
  and side scatter, for every cytometer. A type found from scatter is
  reported in a message, so check those rows.
- **Universal negatives**: each stained control is given the one
  unstained or `Negative` control of the same type. If there are several
  of that type, the cell is left blank for you to choose.
- **Missing lasers**: if your instrument lacks a laser the database
  expects (for example a 4-laser Aurora), fluorophores whose usual peak
  channel is absent are reassigned to their peak among the detectors you
  have, with a message for each.

Fluorophores and markers are matched on the file name without its
folders, so a control file can also list controls kept in subfolders of
`control.dir` (the app finds them for you).

The initial file looks like this:

![Control file example](figures/initial_control_file.jpg)

Control file example

## Completing the control file

Open the CSV in a spreadsheet program (Excel, LibreOffice Calc, etc.)
and work through each column.

### `filename`

One row per FCS file in `control.dir`. If this column is empty, you have
probably typed the directory path incorrectly.

### `fluorophore`

AutoSpectral searches the [fluorophore
database](https://docs.google.com/spreadsheets/d/14j4lAQ6dkjDBKMborDv_MkSptyNBqZiBsq5jNNSCoiQ/edit?usp=sharing)
for a match based on the FCS file name. If it finds one, the canonical
name is filled in. If it cannot find a match you will see `No Match`,
which **must** be replaced — it is an error that will prevent the
pipeline from running.

Whatever you write here becomes the parameter name in the unmixed FCS
file and in all plots, so choose the name you actually want.

The unstained cell control should have `AF` in this column. AutoSpectral
fills this in automatically for unstained cell controls (see above). Do
not change `AF` to anything else.

If you have an unstained bead control, its fluorophore should be
`Negative`.

Duplicate fluorophore names are an error — each row must have a unique
name. If you have both a bead and a cell control for the same
fluorophore, give them distinct names (e.g., `PE` and `PE beads`) and
decide which spectrum to use for unmixing. See [article
02b](https://drcytometer.github.io/AutoSpectral/articles/02b_Control_File_Complex_Example.html)
for guidance on mixed bead/cell setups.

### `marker`

The biological target of the antibody (e.g., `CD4`, `CD8`, `CD45`).
AutoSpectral will attempt to fill this in from the FCS file names using
the [marker
database](https://docs.google.com/spreadsheets/d/16FAinR_Nfnl00mpHvmQFJT_uJJY3VUWk29yAaQ7HHn8/edit?usp=sharing).
The `AF` and `Negative` rows do not require a marker entry.

### `channel`

The peak detection channel for the fluorophore (e.g., `V8-A`, `B4-A`).
AutoSpectral fills this in from the database when the fluorophore is
recognised.

In the **automated pipeline**
([`get.spectra.automated()`](https://drcytometer.github.io/AutoSpectral/reference/get.spectra.automated.md)),
the `channel` column is used as the expected peak during QC — if the
empirically derived peak channel differs, the QC step will flag it and
optionally refine the spectrum using RLM. If you leave `channel` blank
for a recognised fluorophore,
[`check.control.file()`](https://drcytometer.github.io/AutoSpectral/reference/check.control.file.md)
will issue a **warning** (not an error) and the automated pipeline will
derive the peak empirically. You can still proceed, but providing the
correct channel gives better QC feedback.

If your fluorophore is not in the database, look up the peak channel in
a spectral viewer such as [Cytek Cloud](https://cloud.cytekbio.com/) or
[BD Spectrum
Viewer](https://www.bdbiosciences.com/en-us/resources/bd-spectrum-viewer),
then confirm the exact channel name against the [cytometer
database](https://docs.google.com/spreadsheets/d/1wj7QPkgpsuPNeVKyt-WWdBu5R48aZTgEbH8-_bpKeBY/edit?usp=sharing).
The `AF` and `Negative` rows do not require a channel entry.

### `control.type`

Enter either `cells` or `beads` (lower case) for each row. AutoSpectral
fills this in from the file name, or failing that from the scatter, on
every cytometer; check the rows it reports as found from scatter, and
fill in any it leaves blank.

- The `AF` (unstained cell) row must be `cells`. This is validated by
  [`check.control.file()`](https://drcytometer.github.io/AutoSpectral/reference/check.control.file.md).
- Bead and cell controls are handled differently during spectral
  extraction: beads do not undergo autofluorescence-based filtering,
  while cells do. Getting this wrong will degrade your spectra.

### `universal.negative`

Copy and paste the **filename** of the matching unstained sample for
each row. The unstained sample paired with a cell control must itself be
a cell control (`control.type = cells`), and vice versa for beads. A
mismatch is flagged as an error by
[`check.control.file()`](https://drcytometer.github.io/AutoSpectral/reference/check.control.file.md).

The `AF` and `Negative` rows themselves can be left blank in this
column.

Using a universal negative is strongly recommended. It allows
AutoSpectral to perform scatter-matched background subtraction: for each
positive event in a single-stained control, the nearest matching events
in the unstained sample are subtracted, removing the autofluorescent
background specific to that cell type. Omitting this column is only a
warning, not an error, but spectra quality will be lower.

![Universal negative
example](figures/universal_negative_control_file.jpg)

Universal negative example

### Gating columns (`large.gate`, `gate.name`, `gate.define`, `is.viability`)

These columns are **only used by the legacy pipeline**
([`define.flow.control()`](https://drcytometer.github.io/AutoSpectral/reference/define.flow.control.md)).
If you are using
[`get.spectra.automated()`](https://drcytometer.github.io/AutoSpectral/reference/get.spectra.automated.md),
you can leave them blank — they are present in the CSV because
[`create.control.file()`](https://drcytometer.github.io/AutoSpectral/reference/create.control.file.md)
always generates them, but
[`check.control.file()`](https://drcytometer.github.io/AutoSpectral/reference/check.control.file.md)
will not raise errors about them in automated mode (`legacy = FALSE`,
which is the default). See the [Full
Workflow](https://drcytometer.github.io/AutoSpectral/articles/01_Full_AutoSpectral_Workflow.html)
and
[Gating](https://drcytometer.github.io/AutoSpectral/articles/06_Gating.html)
articles if you need to use the legacy pipeline.

## Checking the control file

Once you have filled in the mandatory columns, run:

``` r

control.file <- "fcs_control_file.csv"
check.control.file(control.dir, control.file, asp)
```

This reads every FCS file in `control.dir` and cross-checks the metadata
in the CSV against the actual file headers. It returns a dataframe of
issues, categorised as either **errors** (must be fixed before
proceeding) or **warnings** (worth reviewing, but will not stop the
pipeline).

Common errors include:

- `No Match` still present in the `fluorophore` column
- Duplicate fluorophore names
- Missing or invalid `control.type`
- Universal negative not found in the `filename` column, or
  `control.type` mismatch between a sample and its universal negative
- Fewer than 1,000 events in any file (hard error); fewer than 5,000
  (warning)

A missing `AF` control is a warning, not an error: spectra can be
extracted from bead controls alone, but per-cell autofluorescence then
needs unstained cell samples supplied separately (`unstained.samples` in
[`run.autospectral()`](https://drcytometer.github.io/AutoSpectral/reference/run.autospectral.md),
or the app’s Samples page).

If
[`check.control.file()`](https://drcytometer.github.io/AutoSpectral/reference/check.control.file.md)
returns an empty dataframe and prints a green confirmation message, your
control file is ready to use.

``` r

# The check is called internally by get.spectra.automated(), but it is good
# practice to run it explicitly first so that errors are easy to interpret.
issues <- check.control.file(control.dir, control.file, asp)
```

When the check passes, proceed to spectral extraction:

``` r

spectra <- get.spectra.automated(
  control.dir      = control.dir,
  control.def.file = control.file,
  asp              = asp
)
```

For a full walkthrough of what happens next, see the [Scripted
Workflow](https://drcytometer.github.io/AutoSpectral/articles/01_Automated_Spectral_Workflow.html)
article, which also runs the whole 2.0 pipeline with
[`run.autospectral()`](https://drcytometer.github.io/AutoSpectral/reference/run.autospectral.md).

For panels that mix bead and cell controls, use multiple universal
negatives, or contain fluorophores not in the database, see the next
article: [02b: Control File — Complex
Panels](https://drcytometer.github.io/AutoSpectral/articles/02b_Control_File_Complex_Example.html).
