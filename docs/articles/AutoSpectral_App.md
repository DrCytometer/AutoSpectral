# The AutoSpectral App

The AutoSpectral app is the easiest way to run AutoSpectral. It walks
you through the three things you need to set up (the control file, the
samples and the run), starts the run in the background, and lets you
look at the results when it is done. Everything the app does is a call
to the package’s own functions, and every run writes the R script it
ran, so you can move to scripts whenever you want (see the [Scripted
Workflow](https://drcytometer.github.io/AutoSpectral/articles/01_Automated_Spectral_Workflow.md)).

In this tutorial we unmix the AutoSpectral demo experiment: a 7-colour
panel on a 5-laser Cytek Aurora, with stained and unstained samples from
mouse spleen, lung and liver. Three tissues with very different
autofluorescence (AF) make it a good first example, and it runs in a
couple of minutes.

## Installation

If you need to install AutoSpectral, run this first:

``` r

# You'll need pak to install from GitHub.
install.packages( "pak" )
pak::pak( "DrCytometer/AutoSpectral" )
```

For much faster processing, install the companion C++ package too. It is
optional, but it makes the noise-model unmixing several times faster. On
Windows, install
[Rtools](https://cran.r-project.org/bin/windows/Rtools/) first.

``` r

pak::pak( "DrCytometer/AutoSpectralRcpp" )
```

The app needs a few more packages, which are suggested rather than
installed with AutoSpectral:

``` r

install.packages( c( "shiny", "DT", "shinyFiles", "shinyjs", "callr" ) )
```

## Get the data

Download the demo data from [Mendeley
Data](https://data.mendeley.com/datasets/ch5dnspd79/1) and unzip it
somewhere convenient. You should have:

- `Raw/Set1/Reference Group`: the single-stained controls. Six cell
  controls (BUV395, BUV805, BV421, PE, PE-Cy7 and the viability dye
  eFluor 780), one bead control (APC), unstained cells and unstained
  BioLegend beads.
- `Raw/Set1/Stained`: the stained spleen, lung and liver samples.
- `Raw/Set1/Unstained`: an unstained sample of each tissue.
- `Unmixed/Set1`: the same files unmixed in SpectroFlo, for comparison.

## Starting the app

``` r

library( AutoSpectral )
setwd( "~/Documents/AutoSpectral demo" )
launch.autospectral.app()
```

The app opens in your web browser. It remembers where you left it (the
cytometer, the folders and tables you had open, the run folder) in a
small file, `autospectral_app_state.rds`, in the folder you started it
from, so start it from the experiment’s folder. “Start afresh” at the
top forgets it all.

The app stops a few seconds after you close its last browser tab.
Reloading the page does not stop it, and nor does closing it during a
run: runs carry on by themselves (below).

**Choose the cytometer first**, at the top of the page. For the demo,
that is the Aurora. Everything else depends on it: the detector names,
the fluorophore and marker matching, the scatter channels.

## 1. Control file

The control file tells AutoSpectral what each single-stained control is:
which fluorophore, which marker, which detector it peaks in, cells or
beads, and which unstained sample is its negative. The [Control
File](https://drcytometer.github.io/AutoSpectral/articles/02_Control_File_example.md)
article explains every column.

1.  **Browse** to the controls folder (`Raw/Set1/Reference Group`) and
    press **Load controls**. The app builds the table from the FCS files
    in the folder and its subfolders, with
    [`create.control.file()`](https://drcytometer.github.io/AutoSpectral/reference/create.control.file.md).
    It fills in what it can:
    - the fluorophore and marker, matched from the file names against
      AutoSpectral’s databases;
    - the peak channel of each fluorophore on this cytometer;
    - **unstained controls**, found from the file name (“Unstained” in
      the name, or “Unst” as a word of its own; “Unstim” does not
      count), marked as unstained;
    - **cells or beads**, from the file name (“beads” or “cells”), or
      else from forward and side scatter;
    - the **universal negative** of each control: the unstained cells
      for cell controls, the unstained beads for bead controls.
2.  **Check every row.** Anything the app could not match is blank or
    “No match”. The free-text cells (`fluorophore`, `marker`,
    `gate.name`) are edited by double-clicking them. For the rest,
    select a row (or several), set its fields in the editor below the
    table and press **Apply to selected row(s)**. The tool buttons fill
    empty `control.type` and `universal.negative` fields for all rows at
    once.
3.  **Choose the mode.** Automated (the default) extracts the spectra
    with
    [`get.spectra.automated()`](https://drcytometer.github.io/AutoSpectral/reference/get.spectra.automated.md)
    and needs no gates. Legacy (gating) uses the gating columns of the
    older workflow.
4.  **Save the control file**, to the working directory or the controls
    folder.

For the demo, the app gets most of the table right on its own: the
unstained cells (A1) become the `AF` row, every cell control gets A1 as
its universal negative, and both bead files are recognised as beads. Two
things are left for you. The BioLegend positive beads (A2) are the
unstained beads for the APC bead control, but their name does not say
so, so they come up as “No match”: double-click the row’s `fluorophore`
cell, type `Negative`, and tick the row as unstained in the editor. Then
give the APC bead control (B7) A2 as its universal negative, which
**Fill universal.neg.** can do for you.

If you already have a control file, **Open a saved control file**
instead: the app finds the folder holding its controls.

The app warns about anything it finds wrong in the table (missing files,
unknown fluorophores, channels that do not exist on this cytometer).
Warnings are kept in the collapsible “Notes and warnings” panel.

## 2. Samples

The Samples page says, for each sample file, which AF profile it is
unmixed with and whether it holds cells or beads.

An **AF profile** is the library of AF spectra extracted from one
unstained sample (see [Per-Cell
Autofluorescence](https://drcytometer.github.io/AutoSpectral/articles/10_Single_Cell_AutoFluorescence.md)).
Each tissue should be unmixed with the profile of an unstained sample of
the same tissue: lung AF is not spleen AF.

1.  **AF profiles from: Control file.** Choose the control file you
    saved and its folder. The profiles on offer are those a run with
    this control file will extract: one for the `AF` row and one for
    each unstained cell negative. (With a model saved by an earlier run,
    choose **Saved model (.rds)** to use its profiles.)
2.  **Add folder** twice: `Raw/Set1/Stained` and `Raw/Set1/Unstained`.
    (Files in subfolders are included, but `Raw/Set1` itself would also
    bring in the controls.)
3.  **The unstained tissue samples become AF profiles.** D1, D2 and D3
    (the unstained spleen, lung and liver) sit in a folder called
    `Unstained`, so they are registered as additional unstained samples
    as soon as the folder is added, each giving a profile named after
    its file. Any file with “unstained” in its path, or “Unst” as a word
    of its own in its name, is registered this way. For an unstained
    sample whose name does not say so, select it, tick **Use as
    unstained sample** and apply.
4.  **Give each sample its profile.** Select D4 Spleen and set its
    profile to `D1 Spleen_Set1`; D5 Lung to `D2 Lung_Set1`; D6 Liver to
    `D3 Liver_Set1`. The unstained samples take their own profiles.
5.  **Save sample list.** It is written as `samples.csv`, with
    `unstained_samples.csv` listing the extra unstained samples.

**Suggest AF profiles from scatter** fills in the profiles for you, for
the selected files or all of them, by matching each sample’s forward and
side scatter to the unstained samples the profiles come from
([`suggest.af.profiles()`](https://drcytometer.github.io/AutoSpectral/reference/suggest.af.profiles.md)).
It is a suggestion: tissues can scatter alike, so check it. **Undo
suggestion** puts back what was there.

Bead samples need no profile; they are unmixed without AF. A cell file
left without a profile stops the run at the start, before any heavy
work, naming the file.

## 3. Run

The Run page starts the whole pipeline,
[`run.autospectral()`](https://drcytometer.github.io/AutoSpectral/reference/run.autospectral.md),
from the control file and the sample list as they stand when you press
Start.

- **Run folder.** Each new run gets its own folder,
  `AutoSpectral_run_<date>_<time>`, made when you press Start. You can
  rename it and choose where new runs go. A folder that already holds
  something is not reused for a new run.
- **Spectra.** Extract them from the controls (the default), or use a
  spectra CSV saved by AutoSpectral.
- **Preparation.**
  - *Learn spectral variant terms* and *Use the variant terms when
    unmixing*: how each dye’s spectrum varies from cell to cell (see
    [Spectral
    Variation](https://drcytometer.github.io/AutoSpectral/articles/11_Per_Cell_Optimization.md)).
    Both ticked by default; unticking Learn unticks and disables Use.
  - *Learn AF shape bends*: lets the AF of high-AF cells change shape
    slightly (see [Per-Cell
    Autofluorescence](https://drcytometer.github.io/AutoSpectral/articles/10_Single_Cell_AutoFluorescence.md)).
    Ticked by default.
- **Advanced.** The strength of the positivity prior (1; see [Noise
  Modelling](https://drcytometer.github.io/AutoSpectral/articles/18_Weighted_Least_Squares.md)),
  whether to draw the figures, the number of threads (empty: all but one
  core), and “Stop after”, which ends the run after a chosen stage, for
  example to prepare the model without unmixing.

“What Start will use” lists the control file, the samples and the
settings, so check it before you press **Start or resume the run**.

The run goes on in its own R process. The page follows it: the stages as
they finish, the files as they are unmixed, and the last lines of the
log. **Closing the app or the browser does not stop the run**; open the
run folder again (or pick it from “Recent runs”) to follow it. On a Mac,
the computer is kept from idle sleep while the run goes on (closing the
lid still puts it to sleep). **Stop the run** stops it.

A run that stopped, for any reason (an error, Stop, a computer that went
to sleep), carries on where it stopped when you press Start again on the
same folder: finished stages whose inputs are unchanged are kept, and
files already unmixed are not unmixed again.

The demo takes about a minute (59 seconds on a MacBook Air with
AutoSpectralRcpp). The stages, in order:

| Stage | What it does |
|----|----|
| `control.file` | Checks the control file. |
| `samples` | Builds the per-sample table. |
| `spectra` | Extracts the fluorophore spectra from the controls ([`get.spectra.automated()`](https://drcytometer.github.io/AutoSpectral/reference/get.spectra.automated.md)). |
| `af.profile: <name>` | Extracts the AF profile of each unstained sample. |
| `spread` | Measures the spillover spread and the positivity thresholds. |
| `noise.model` | Fits the detector noise model. |
| `variant.terms` | Learns the spectral variant terms. |
| `settled.spread` | Measures the spread again as the noise-model unmixing unmixes the controls. |
| `af.bend` | Learns the AF shape bend of each profile. |
| `unmix` | Unmixes every sample file. |

## 4. Review

The Review page shows any run folder: choose one, or pick it from
“Recent runs”.

- **Stages** and **Samples**: what ran, how long it took, any warnings,
  and which profile each sample was unmixed with.
- **Unmixed files**: where each file was written.
- **Spectral QC**: each fluorophore’s spectrum against the cytometer’s
  library spectrum for that dye, with its cosine similarity and a PASS,
  WARNING or FAIL as in
  [`spectral.reference.plot()`](https://drcytometer.github.io/AutoSpectral/reference/spectral.reference.plot.md),
  and its peak detector against the control file’s channel. A FAIL
  usually means the wrong control file row, a contaminated control or a
  dye that differs from the library’s version.
- **Spillover spread**: the spread heatmap from the run’s
  `spillover_spread.rds`.
- **Variant terms**: a table per dye and, for each fluorophore, its
  spectrum with the detector noise and the learnt term’s spread at the
  dye’s brightness.
- **Biaxial plot**: any unmixed file and any two channels. Each axis has
  its own logicle scale; drag an axis to change it (near zero, the width
  of the linear region; further out, the top of the scale).
- **Figures**: every figure the run saved, by the step that saved it.
  PDFs open in a new tab.
- **Model**: a summary of the run’s model.

For the demo, look at the lung sample, D5, in BUV395 (CD45) against
BV421 (CD4): the lung AF that sits in both channels without per-cell AF
is gone, and the CD4 T cells stand clear of the negatives.

## What a run leaves behind

Everything is in the run folder:

| File or folder | Contents |
|----|----|
| `unmixed/` | The unmixed FCS files, keeping the subfolders of the sample folders, named `<sample> AutoSpectral.fcs`. |
| `autospectral_model.rds` | The model: spectra, AF profiles, spread, noise model, variant terms, AF shape bends, per-sample table and AF priors. |
| `spectra.csv` | The fluorophore spectra. |
| `stages.csv`, `unmixed_files.csv` | The stage table and the table of unmixed files ([`read.run.status()`](https://drcytometer.github.io/AutoSpectral/reference/read.run.status.md)). |
| `run_log.txt` | Everything the run printed. |
| `run_autospectral.R` | The same run as an R script. |
| `run_inputs/` | The sample list and unstained samples the run used. |
| `figure_*`, `table_spectra/` | The figures and tables of each step. |

The unmixed files carry two extra parameters, `AF` (each cell’s AF
amount) and `AF Index` (which spectrum of the profile it was given), and
record how they were unmixed in their keywords (`UNMIXINGSETTINGS`: the
profile, the AF prior, the weights, the settled spread, the bend and the
terms).

`run_autospectral.R` is worth a look. It is the whole run as one call:

``` r

library( AutoSpectral )

asp <- get.autospectral.param( "aurora" )

run.autospectral(
  asp = asp,
  control.dir = "~/Documents/AutoSpectral demo/Raw/Set1/Reference Group",
  control.def.file = "~/Documents/AutoSpectral demo/fcs_control_file.csv",
  fcs.dir = c( "~/Documents/AutoSpectral demo/Raw/Set1/Stained",
               "~/Documents/AutoSpectral demo/Raw/Set1/Unstained" ),
  output.dir = "~/Documents/AutoSpectral demo/AutoSpectral_run_20261209_120847",
  variants = TRUE,
  af.shape.bend = TRUE,
  use.variants = TRUE,
  prior.lambda = 1,
  figures = TRUE,
  samples = "~/Documents/AutoSpectral demo/AutoSpectral_run_20261209_120847/run_inputs/samples.csv",
  unstained.samples = "~/Documents/AutoSpectral demo/AutoSpectral_run_20261209_120847/run_inputs/unstained_samples.csv"
)
```

Run it with [`source()`](https://rdrr.io/r/base/source.html) or from a
terminal with `Rscript run_autospectral.R`. It carries on from where the
run stopped, so it is also the way to finish a run without the app. The
[Scripted
Workflow](https://drcytometer.github.io/AutoSpectral/articles/01_Automated_Spectral_Workflow.md)
explains each argument.

## Next steps

- Gate the unmixed files in your usual software. To reuse a FlowJo
  template built on files unmixed elsewhere,
  [`convert.flowjo.workspace()`](https://drcytometer.github.io/AutoSpectral/reference/convert.flowjo.workspace.md)
  renames its parameters to match.
- If a population looks wrong, check the Spectral QC and the control
  file first: most unmixing problems are control problems (see
  [Preparing
  Controls](https://drcytometer.github.io/AutoSpectral/articles/05_Preparing_Controls.md)).
- Unmixing more samples with the same controls: add them to the sample
  list and press Start on the same run folder. Only the new files are
  unmixed.
