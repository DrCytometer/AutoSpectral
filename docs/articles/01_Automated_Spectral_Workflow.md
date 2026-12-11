# 01 Scripted Workflow

This article runs AutoSpectral from R scripts. It does what [the
AutoSpectral
app](https://drcytometer.github.io/AutoSpectral/articles/AutoSpectral_App.md)
does, in two ways: the whole pipeline in one call,
[`run.autospectral()`](https://drcytometer.github.io/AutoSpectral/reference/run.autospectral.md),
and the same steps one at a time, for when you want to look at or change
a step. Both use the noise-model unmixing of AutoSpectral 2.0: per-cell
autofluorescence (AF), noise-weighted unmixing and the AF shape bend,
with the spectral variant terms on request.

## Installation

If you need to install AutoSpectral, run this bit first:

``` r

# You'll need pak to install from GitHub.
install.packages("pak")
pak::pak("DrCytometer/AutoSpectral")
```

For significantly faster processing, we also recommend installing the
companion C++ acceleration package. This is optional but has a
meaningful effect on runtime, particularly for the automated spectral
extraction and per-cell autofluorescence steps. On Windows, install
[Rtools](https://cran.r-project.org/bin/windows/Rtools/) first.

``` r

pak::pak("DrCytometer/AutoSpectralRcpp")
```

Once installed, `AutoSpectralRcpp` is used automatically wherever it
helps — no further action is needed.

## Get the data

Download the data for today’s example from [Mendeley
Data](https://data.mendeley.com/datasets/ch5dnspd79/1).

These data are a 7-colour panel run on a 5-laser Cytek Aurora. The
samples are from spleen, lung and liver. This is a pretty simple
experiment, which is nice since it will run quickly. The different
tissues allow us to look at how to handle diverse autofluorescence
profiles. I’ll point out that this panel has been deliberately designed
to accommodate autofluorescence peaks, so we can expect autofluorescence
removal to work pretty well with any method.

## Start-up

Now we can load AutoSpectral.

``` r

library(AutoSpectral)
```

## The control file

Since the default cytometer is the Aurora, we can actually just call
this without any arguments. Otherwise you need to specify the cytometer
you’re using.

``` r

asp <- get.autospectral.param(
  cytometer = "aurora",
  figures = TRUE # plot figures throughout to show what's going on
)
```

Where are the controls? This must be typed correctly.

``` r

control.dir <- "./Raw/Set1/Reference Group"
```

Create the control file. If you prefer a table you can click through,
the app’s Control file page does the same job (see [the AutoSpectral
app](https://drcytometer.github.io/AutoSpectral/articles/AutoSpectral_App.md)).
You will need to manually edit your control file, telling AutoSpectral
what’s going on. It will try to fill in some stuff for you, but you
should check this. See the article on this on
[GitHub](https://drcytometer.github.io/AutoSpectral/articles/02_Control_File_example.html)
or [Colibri
Cytometry](https://www.colibri-cytometry.com/post/autospectral-creating-the-control-file).

``` r

create.control.file(control.dir, asp)
```

We get warnings because I’ve got both bead and cell controls, and
AutoSpectral would like me to pick one per fluorophore. It’s better to
have only one control per fluorophore because we’ll use the spectral
profiles matrix for unmixing, and if you have two instances of the same
thing, that will create a big mess.

Here’s what the control file looks like as first generated: ![Initial
Control File](figures/Automated_workflow/Initial_control_file.png)

Fill in or verify the `marker`, `fluorophore`, `control.type`, and
`universal.negative` columns as appropriate. For more detail, see the
[Control File
article](https://drcytometer.github.io/AutoSpectral/articles/02_Control_File_example.html).

In the automated workflow you do **not** need to fill in `gate.name` or
`gate.define`. Those columns are only used by the legacy gating
pipeline. The `channel` column for the peak emission channel (or one
that receives a lot of signal) is also optional in the automated
pipeline. The peak channel will be automatically determined from the
data.

Here’s what a completed control file should look like for this workflow:
![Fixed Control File](figures/Automated_workflow/Final_control_file.png)

Once you’ve got it the way you want, write in the name of the control
file and run the error checking function.

``` r

control.file <- "fcs_control_file.csv"
check.control.file(control.dir, control.file, asp)
```

This will either tell you it didn’t find any issues, or, more likely,
provide you with a table of potential issues to consider fixing. Items
listed as warnings will not prevent the pipeline from running, but may
reduce the accuracy of the spectra generated and are things for you to
check. For instance, AutoSpectral will check how many events you have in
each of your control files and will raise a flag if you don’t have at
least 5000 events. See the help using
[`?check.control.file`](https://drcytometer.github.io/AutoSpectral/reference/check.control.file.md).

## The whole pipeline in one call

With a checked control file, one call does everything: it extracts the
fluorophore spectra, an AF profile for each unstained sample, the
spillover spread, the noise model, the variant terms, the settled spread
and the AF shape bends, and then unmixes every sample.

Each tissue should be unmixed with AF from an unstained sample of the
same tissue. The unstained spleen, lung and liver samples are not in the
control file, so we name them in `unstained.samples`; each gives an AF
profile with the name we give it. `af.assignment` then says which
profile each stained sample uses.

``` r

unstained.samples <- c(
  Spleen = "./Raw/Set1/Unstained/D1 Spleen_Set1.fcs",
  Lung   = "./Raw/Set1/Unstained/D2 Lung_Set1.fcs",
  Liver  = "./Raw/Set1/Unstained/D3 Liver_Set1.fcs"
)

af.assignment <- c(
  "D4 Spleen_Set1.fcs" = "Spleen",
  "D5 Lung_Set1.fcs"   = "Lung",
  "D6 Liver_Set1.fcs"  = "Liver"
)

run.autospectral(
  control.dir       = control.dir,
  control.def.file  = control.file,
  fcs.dir           = "./Raw/Set1/Stained",
  asp               = asp,
  output.dir        = "AutoSpectral_run",
  unstained.samples = unstained.samples,
  af.assignment     = af.assignment
)
```

The run prints what it is doing and writes everything into
`AutoSpectral_run`: the unmixed files in `unmixed/`, the model in
`autospectral_model.rds`, the figures and tables of every step, and two
tables that follow the run, `stages.csv` and `unmixed_files.csv`. With
AutoSpectralRcpp installed, the demo takes about a minute (61 seconds on
a MacBook Air).

[`read.run.status()`](https://drcytometer.github.io/AutoSpectral/reference/read.run.status.md)
reads those tables, also from another R session while the run is going
on:

``` r

status <- read.run.status( "AutoSpectral_run" )
status$stages
status$files
```

For the demo, the stages and how long each took:

| Stage                                   | Seconds |
|-----------------------------------------|---------|
| `control.file`                          | 0.1     |
| `samples`                               | 0.0     |
| `spectra`                               | 5.7     |
| `af.profile: A1 Unstained (Cells)_Set1` | 1.6     |
| `af.profile: Spleen`                    | 6.6     |
| `af.profile: Lung`                      | 8.1     |
| `af.profile: Liver`                     | 10.1    |
| `spread`                                | 2.0     |
| `noise.model`                           | 4.9     |
| `variant.terms`                         | 2.4     |
| `settled.spread`                        | 6.0     |
| `af.bend`                               | 5.7     |
| `unmix`                                 | 7.5     |

The `AF` row of the control file (the unstained cells, A1) gives a
fourth AF profile, named after its file. Here it is not used for any
sample, but the cell controls are unmixed with it when the spread is
settled.

Run the same call again and every stage is `reused`: the second call on
the demo took 0.05 seconds.

**Stopping and carrying on.** If the run stops for any reason (an error,
you pressed Escape, the computer went to sleep), run the same call
again. Finished stages whose inputs have not changed are kept, and files
already unmixed are not unmixed again. The same goes for changes: edit
the control file and run the call again, and only the steps that depend
on the control file run again; add a sample to the folder and only that
sample is unmixed.

**Stopping early.** `stop.after` ends the run after a chosen stage, for
example `stop.after = "spectra"` to check the spectra before going
further, or `stop.after = "af.bend"` to prepare the model without
unmixing.

**Options.** The main settings of the noise pipeline are arguments of
[`run.autospectral()`](https://drcytometer.github.io/AutoSpectral/reference/run.autospectral.md):

| Argument | Default | Effect |
|----|----|----|
| `spectra` | `NULL` | Spectra to use (a matrix or a spectra CSV) instead of extracting them from the controls. |
| `variants` | `TRUE` | Learn the spectral variant terms (see [Spectral Variation](https://drcytometer.github.io/AutoSpectral/articles/11_Per_Cell_Optimization.md)). |
| `use.variants` | `FALSE` | Use the variant terms when unmixing (where the model has them). |
| `af.shape.bend` | `TRUE` | Learn and use the AF shape bend (see [Per-Cell Autofluorescence](https://drcytometer.github.io/AutoSpectral/articles/10_Single_Cell_AutoFluorescence.md)). |
| `prior.lambda` | `1` | Strength of the positivity prior (see [Noise Modelling](https://drcytometer.github.io/AutoSpectral/articles/18_Weighted_Least_Squares.md)). |
| `samples` | `NULL` | A per-sample table (CSV or data frame: `file`, `particle`, `af.profile`), such as the app’s `samples.csv`, instead of `af.assignment`. |
| `figures` | `TRUE` | Draw each step’s figures. |
| `threads` | `asp$worker.process.n` | Threads for the compiled code. |

Anything else goes to the step itself through `spectra.args`, `af.args`,
`spread.args`, `noise.args`, `terms.args`, `settle.args` and
`unmix.args`, each a named list of arguments, for example
`spectra.args = list( cosine.threshold = 0.85 )`.

A cell file without an AF profile stops the run before any heavy work,
naming the file. With only one AF profile, every cell file uses it and
`af.assignment` is not needed. Bead samples are unmixed without AF.

## Step by step

The same pipeline, one step at a time. You get the same result; the
difference is that you can look at each step before the next, and swap
in your own.

### Fluorophore spectra

The automated workflow replaces the three-step legacy pipeline
(`define.flow.control` → `clean.controls` → `get.fluorophore.spectra`)
with a single call:

``` r

spectra <- get.spectra.automated(
  control.dir     = control.dir,
  control.def.file = control.file,
  asp             = asp
)
```

Under the hood,
[`get.spectra.automated()`](https://drcytometer.github.io/AutoSpectral/reference/get.spectra.automated.md)
performs several in-place cleaning steps automatically, without
requiring you to define or tune any gates:

1.  **Saturation removal** — detector-saturated events are excluded
    before any per-fluorophore processing begins.
2.  **Singlet gating** — doublets are automatically excluded.
3.  **AF orthogonalisation** — for each single-stained control, the
    autofluorescence vector (from the paired `universal.negative`
    specified in your control file, or estimated internally from the
    lower quartile of the control itself) is projected out to identify
    events whose signal is genuinely driven by the fluorophore rather
    than background.
4.  **Cosine-similarity filtering** — top-expressing candidate events
    are ranked by their cosine similarity to the AF vector. Events that
    are too AF-like are excluded, retaining only the most
    fluorophore-rich subset.
5.  **KNN scatter-matched AF subtraction** — for each retained event,
    the nearest-neighbour unstained events in scatter space are averaged
    and subtracted, giving a per-event background-corrected spectral
    signature.
6.  **Automated QC with legacy pipeline fallback** — the resulting
    spectrum is compared against the spectral reference library (via
    cosine similarity). If the similarity is below the default
    threshold, the function automatically re-runs that particular
    control using the original AutoSpectral pipeline with control
    cleaning and robust linear modelling along the expected peak channel
    rather than reporting a failure. If the legacy approach produces a
    spectrum more like the reference spectrum, that one is kept. In the
    event of a fallback check, both versions of the spectrum are saved
    for you to inspect.

Selecting the brightest events and matching the autofluorescence
background of the negative follows Roederer (2002) and Ferrer-Font et
al. (2021). The legacy fallback pipeline is adapted from AutoSpill (Roca
et al., 2021).

The default settings work well across a wide range of panels, but the
key parameters can be adjusted if needed:

``` r

spectra <- get.spectra.automated(
  control.dir           = control.dir,
  control.def.file      = control.file,
  asp                   = asp,
  n.candidates          = 1000L,   # candidate events selected per fluorophore
  n.spectral            = 200L,    # events retained after cosine filtering
  k.neighbors           = 2L,      # scatter neighbours for AF subtraction
  cosine.threshold      = 0.9,     # min cosine vs reference library
  peak.signal.threshold = 0.5      # min normalised signal in expected peak channel
)
```

#### Outputs

When `figures = TRUE` (the default),
[`get.spectra.automated()`](https://drcytometer.github.io/AutoSpectral/reference/get.spectra.automated.md)
produces several diagnostic outputs:

**Spectral traces and heatmap** (`figure_spectra/`) — the same standard
outputs as the legacy pipeline. Check these against the expected
profiles for your cytometer in online viewers such as [Cytek
Cloud](https://cloud.cytekbio.com/) or in the QC plots.

![Spectral Signature
Traces](figures/Automated_workflow/Automated_autospectral_spectra.jpg)

Spectral Signature Traces

![Spectral Signature
Heatmap](figures/Automated_workflow/Automated_spectral_heatmap.jpg)

Spectral Signature Heatmap

**Cosine similarity heatmap** (`figure_similarity_heatmap/`) — shows
pairwise similarity between all fluorophore spectra.

![Cosine Similarity
Heatmap](figures/Automated_workflow/Automated_autospectral_similarity_matrix.jpg)

Cosine Similarity Heatmap

**Hotspot matrix** (`figure_similarity_heatmap/`) — highlights
fluorophore pairs with high spectral overlap, as in Mage et al. (2026).
Values above 6 are most likely to cause unmixing problems; values
between 4 and 6 are worth reviewing.

![Hotspot Matrix
Heatmap](figures/Automated_workflow/Automated_Hotspot_Matrix_heatmap.jpg)

Hotspot Matrix Heatmap

**Per-fluorophore cosine-filter traces** (`figure_spectra/`) — a
multi-panel PDF showing, for each control, how events are distributed by
their cosine similarity to the AF vector. Quantiles are coloured from
least (blue) to most (red) AF-like. This is a very quick, automated
approach to intrusive AF noise exclusion that takes the place of the
gating-based exclusion in AutoSpectral \<1.6.0. You’ll notice that the
brightest events are typically the cleanest, as should be expected (they
are farthest from background).

![Hotspot Matrix
Heatmap](figures/Automated_workflow/Automated_cosine_filter.jpg)

Hotspot Matrix Heatmap

**Scatter-match plots** (`figure_scatter_match/`) — a multi-panel PDF
showing, for each fluorophore, the unstained background population, the
selected spectral events, and the matched AF/negative events used for
subtraction. This is now done using k-nearest neighbours, and should be
essentially perfect. Here’s CD11b - BUV805:

![Hotspot Matrix
Heatmap](figures/Automated_workflow/BUV805_universal_negative_scatter_plot.jpg)

Hotspot Matrix Heatmap

**Spectral QC report** (`figure_spectral_ribbon/`) — a per-fluorophore
PDF comparing the extracted spectrum against the reference library entry
for that instrument. Fluorophores that triggered the RLM fallback are
flagged, and both the automated and refined spectra are shown where
applicable.

![Spectral QC Report](figures/Automated_workflow/spectral_qc.png)

Spectral QC Report

![Spectral QC BUV395](figures/Automated_workflow/spectral_qc_buv395.png)

Spectral QC BUV395

![Spectral QC BUV395](figures/Automated_workflow/spectral_qc_buv805.png)

Spectral QC BUV395

**Spectra CSV** — the final normalised spectra matrix is saved to
`table_spectra/`. You can reload it later using
[`read.spectra()`](https://drcytometer.github.io/AutoSpectral/reference/read.spectra.md)
and pass it directly to any unmixing function. Call
`list.files("table_spectra/")` to find all the files in that folder.

By default, the new spectral profile extraction pipeline does not
include any autofluorescence parameter in the output spectra. This is to
try to reduce confusion. If you want a single AF, as you might have in
SpectroFlo or other software, you can set `return.af=TRUE` in the call
to
[`get.spectra.automated()`](https://drcytometer.github.io/AutoSpectral/reference/get.spectra.automated.md).
This will extract the mean AF background in the unstained sample that
you label as “AF” in the `fluorophore` column of your control file.

**Note for ID7000 users:** because the ID7000 can be set up with
basically any voltage settings for the controls, the spectral signatures
are really not very consistent between machines (in my experience). So,
the spectral references in AutoSpectral will not be very informative. In
order to avoid having all of the “mismatches” trigger legacy refinement,
the thresholds for this are relaxed for ID7000 files. This should be
fine, since the new automated pipeline tends to be at least as accurate
as the legacy approach.

#### `get.spectra.automated()` parameter reference

| Parameter | Default | What it does |
|----|----|----|
| `control.dir` | — | Path to the directory of single-stained control FCS files. |
| `control.def.file` | — | Path/filename of the control definition CSV. Must already pass [`check.control.file()`](https://drcytometer.github.io/AutoSpectral/reference/check.control.file.md). |
| `asp` | — | The AutoSpectral parameter list from [`get.autospectral.param()`](https://drcytometer.github.io/AutoSpectral/reference/get.autospectral.param.md). |
| `n.candidates` | `1000L` | Top-expressing candidate events selected per fluorophore before cosine filtering. **Ignored in internal-negative mode** (no paired `universal.negative` file), where the top 5% of events by peak channel are used instead. |
| `n.spectral` | `200L` | Number of spectral events retained after cosine-similarity filtering against the AF vector. |
| `k.neighbors` | `2L` | Number of nearest neighbours in scatter space used for per-event AF subtraction (KNN scatter-matched AF subtraction step). |
| `singlet.quantiles` | `c(0.85, 0.975)` | Quantile range used for doublet discrimination on the FSC-H/FSC-A (and SSC) ratio. Tighten this range if you suspect doublet contamination is still getting through. |
| `cosine.threshold` | `0.9` | Minimum cosine similarity against the spectral reference library required to accept the automated spectrum. Anything below this triggers legacy-pipeline refinement (see note above for ID7000 data). |
| `peak.signal.threshold` | `0.5` | Minimum normalised signal expected in the peak detector. Informational QC only — it’s reported in the QC log but does not itself trigger legacy refinement. |
| `legacy.refinement` | `TRUE` | Whether to fall back to the legacy `define.flow.control` → `clean.controls` → `get.fluorophore.spectra` pipeline for any fluorophore that fails the cosine QC check. Set to `FALSE` if you’d rather just see the QC failures and handle them manually. |
| `top.expressing.override` | `NULL` | A named numeric vector to override the candidate-event count for specific controls (e.g. `c("BUV805" = 500)`). Names can be the FCS filename (no extension) or the fluorophore name. Useful for a control with unusually low event counts or very few positives. |
| `return.af` | `FALSE` | Appends a single mean-AF row (named `"AF"`) to the output spectra matrix, for use with plain OLS/WLS unmixing. Requires a control row with `fluorophore = AF`. |
| `figures` | `TRUE` | Produces the full set of diagnostic plots (spectral trace, heatmap, cosine-similarity heatmap, hotspot matrix, QC report). |
| `plot.cosine.filter` | `TRUE` | When `figures = TRUE`, also generates the multi-panel cosine-similarity filter PDF (per-fluorophore, binned by AF-likeness). Turn off to save time on large panels. |
| `plot.scatter.match` | `TRUE` | When `figures = TRUE`, also generates the multi-panel KNN scatter-match PDF. Turn off to save time on large panels. |
| `verbose` | `TRUE` | Print progress messages and the final QC summary table to the console. |

**Tips:**

- If you’re getting a lot of `LEGACY_REFINEMENT` flags, check
  `peak.signal.threshold` and `cosine.threshold` together in the QC log
  before assuming your controls are bad. A genuinely dim control will
  show low `PeakSignal` as well as low `CosineSim`.
- `n.candidates` and `n.spectral` only matter in **external-negative**
  mode (i.e. where a `universal.negative` file is paired with the
  control). In **internal-negative** mode, the top-5%/bottom-10% event
  split is fixed and these two parameters are silently ignored.
- The function always writes two CSVs to `table_spectra/`:
  `Automated_<name>.csv` (best-choice, may include legacy-adopted
  spectra) and `Automated_original_<name>.csv` (always all-automated).
  If you’re benchmarking the automated pipeline itself, use the
  `_original_` file so legacy fallbacks don’t skew your comparison.

### Basic unmixing

Before the full AutoSpectral unmixing, a quick look at plain unmixing is
useful for comparison. Let’s start with the most basic, which is
replicating the OLS unmixing as in SpectroFlo (this is Aurora data). By
default, the automated spectral extraction pipeline does not provide an
autofluorescence signature, so this will be comparable to performing
unmixing without autofluorescence extraction. Autofluorescence is best
handled via the per-cell approach detailed below.

We need a minimal `flow.control` object for feeding in the dye and
marker names during unmixing. In the automated workflow, this is created
using the
[`reload.flow.control()`](https://drcytometer.github.io/AutoSpectral/reference/reload.flow.control.md)
tool:

``` r

flow.control <- reload.flow.control(
  control.dir      = control.dir,
  control.def.file = control.file,
  asp              = asp
)
```

To unmix, specify the file (and path) of the FCS file you want to unmix:

``` r

spleen.fcs.file <- "./Raw/Set1/Stained/D4 Spleen_Set1.fcs"
unmix.fcs(
  spleen.fcs.file,
  spectra,
  asp,
  flow.control,
  method = "OLS",
  file.suffix = "without AF extraction"
)
```

Note that this is just using OLS–this is not the “AutoSpectral” unmixing
method, we are just using the AutoSpectral R package to perform bog
standard unmixing.

If we have a folder full of FCS files, we can do all the files in the
folder. Note that this is essentially just an `lapply` loop over the
files. It can, however, be parallelized (set `parallel=TRUE`). Memory
usage is handled via file chunking, which you can modify using the
`chunk.size` argument, if needed.

``` r

unmix.folder(
  fcs.dir = "./Raw/Set1/Stained/",
  spectra = spectra,
  asp = asp,
  flow.control = flow.control,
  method = "OLS" # use OLS unmixing (not AutoSpectral unmixing)
)
```

By default, the unmixed files are generated in `AutoSpectral_unmixed`,
but you can change that by passing a path to `output.dir`.

If we want to use weighted least-squares, we call like this:

``` r

unmix.fcs(spleen.fcs.file, spectra, asp, flow.control, method = "WLS")
```

More details on WLS unmixing, including calculating and re-using weights
are detailed in [dedicated
article](https://drcytometer.github.io/AutoSpectral/articles/18_Weighted_Least_Squares.html)

Okay, that’s basic unmixing. And, I think you should see a bit of
improvement using AutoSpectral even with the same unmixing algorithms
due to the improvements in single-colour control handling. We do. Older
weighted options, and the per-cell pipelines of AutoSpectral 1.x, are
described in [Legacy
pipelines](https://drcytometer.github.io/AutoSpectral/articles/Legacy_Pipelines.html).

### Preparing the model

The noise-model unmixing needs more than the spectra: an AF profile for
each unstained sample, the spillover spread, the noise model, and
optionally the variant terms and AF shape bends.
[`prepare.unmixing()`](https://drcytometer.github.io/AutoSpectral/reference/prepare.unmixing.md)
builds all of them, in the order they depend on each other, and keeps
them in one object, the **model**, saved after every step as
`autospectral_model.rds` in its output folder.

``` r

model <- prepare.unmixing(
  control.dir       = control.dir,
  control.def.file  = control.file,
  asp               = asp,
  spectra           = spectra,
  unstained.samples = unstained.samples,
  output.dir        = "AutoSpectral_model"
)
model
```

    AutoSpectral model (2.0.0), 7 fluorophores x 64 detectors, Aurora
      af.profiles     ok (4: A1 Unstained (Cells)_Set1, Spleen, Lung, Liver)
      spread          ok
      noise.model     ok
      af.priors       absent
      af.bend         ok
      variant.terms   ok
      settled.spread  ok
      corrections     absent
      samples         absent

The AF priors and the per-sample table are filled in when samples are
unmixed (below).

Like
[`run.autospectral()`](https://drcytometer.github.io/AutoSpectral/reference/run.autospectral.md),
it records what each step was built from. Called again with the same
output folder, it reuses every step whose inputs are unchanged, so a new
unstained sample adds its AF profile and re-runs only the steps that use
AF profiles.

The steps, and the function behind each if you want to run or replace
one yourself:

| Step | Function | See |
|----|----|----|
| AF profile of each unstained sample | [`get.af.spectra()`](https://drcytometer.github.io/AutoSpectral/reference/get.af.spectra.md) | [Per-Cell Autofluorescence](https://drcytometer.github.io/AutoSpectral/articles/10_Single_Cell_AutoFluorescence.md) |
| Spillover spread and positivity thresholds | [`get.spillover.spread()`](https://drcytometer.github.io/AutoSpectral/reference/get.spillover.spread.md) | [Noise Modelling](https://drcytometer.github.io/AutoSpectral/articles/18_Weighted_Least_Squares.md) |
| Noise model | [`estimate.noise.model()`](https://drcytometer.github.io/AutoSpectral/reference/estimate.noise.model.md) | [Noise Modelling](https://drcytometer.github.io/AutoSpectral/articles/18_Weighted_Least_Squares.md) |
| Spectral variant terms | [`set.model.variant.terms()`](https://drcytometer.github.io/AutoSpectral/reference/set.model.variant.terms.md) | [Spectral Variation](https://drcytometer.github.io/AutoSpectral/articles/11_Per_Cell_Optimization.md) |
| Settled spread | [`set.model.settled.spread()`](https://drcytometer.github.io/AutoSpectral/reference/set.model.settled.spread.md) | [Noise Modelling](https://drcytometer.github.io/AutoSpectral/articles/18_Weighted_Least_Squares.md) |
| AF shape bends | [`set.model.af.bend()`](https://drcytometer.github.io/AutoSpectral/reference/set.model.af.bend.md) | [Per-Cell Autofluorescence](https://drcytometer.github.io/AutoSpectral/articles/10_Single_Cell_AutoFluorescence.md) |

A part built with different spectra is refused, naming the step to run
again, so a model cannot silently mix pieces from two sets of spectra.
[`check.autospectral.model()`](https://drcytometer.github.io/AutoSpectral/reference/check.autospectral.model.md)
reports what the model holds and whether each part is current.

Each AF profile is plotted in `figure_autofluorescence` as a spectral
trace and heatmap, and saved in `table_spectra`. Here is the spleen:

![Autofluorescence profiles in the
spleen](figures/Automated_workflow/af_spectra.jpg)

Autofluorescence profiles in the spleen

The black line is the median AF spectrum (what you might use as a single
AF parameter); the red band is the variation around it:

![Autofluorescence variation in the
spleen](figures/Automated_workflow/af_density.jpg)

Autofluorescence variation in the spleen

### Unmixing with the model

[`unmix.folder()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.folder.md)
unmixes every file in a folder with the model. `af.assignment` says
which AF profile each file uses, as in
[`run.autospectral()`](https://drcytometer.github.io/AutoSpectral/reference/run.autospectral.md):

``` r

model <- unmix.folder(
  fcs.dir       = "./Raw/Set1/Stained",
  asp           = asp,
  model         = model,
  af.assignment = af.assignment,
  output.dir    = "AutoSpectral_unmixed"
)
saveRDS( model, "AutoSpectral_model/autospectral_model.rds" )
```

[`unmix.folder()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.folder.md)
returns the model with the folder’s files entered in its per-sample
table (`samples 3 files`) and each file’s AF prior fitted
(`af.priors ok (3 files)`) (see [Per-Cell
Autofluorescence](https://drcytometer.github.io/AutoSpectral/articles/10_Single_Cell_AutoFluorescence.md)).
Saving it means the next call on the same files reuses the priors.

`pipeline = "noise"` is the default, so it need not be given. With the
model, `spectra` and `flow.control` are not needed either: the model
carries the spectra and the fluorophore and marker names. The variant
terms are not used unless you pass `use.variants = TRUE` (see [Spectral
Variation](https://drcytometer.github.io/AutoSpectral/articles/11_Per_Cell_Optimization.md)).

A single file:

``` r

unmix.fcs(
  fcs.file   = "./Raw/Set1/Stained/D5 Lung_Set1.fcs",
  asp        = asp,
  model      = model,
  af.profile = "Lung"
)
```

The unmixed files are named `<sample> AutoSpectral.fcs`. Besides the
fluorophores, they carry `AF` (each cell’s AF amount) and `AF Index`
(which spectrum of its profile it was given), and record in their
keywords how they were unmixed.

A call without a model, as in AutoSpectral 1.x scripts, falls back to
the 1.x `joint` pipeline with a warning:

    No `model` given, so the noise pipeline cannot run; using pipeline = "joint". Give `model` (see ?autospectral.model), or pipeline = "joint" to keep this behaviour.

Pass `pipeline = "joint"` to keep the 1.x unmixing without the warning.

## Plotting

You can compare results with the plotting functions in AutoSpectral, but
a dedicated flow cytometry analysis program with a graphical interface
will be better. The app’s Review page also has a biaxial plot. More on
plotting in the
[Plotting](https://drcytometer.github.io/AutoSpectral/articles/13_Plotting.md)
article.

``` r

ols.lung <- readFCS( "AutoSpectral_unmixed/D5 Lung_Set1 OLS.fcs" )
as.lung  <- readFCS( "AutoSpectral_run/unmixed/Stained/D5 Lung_Set1 AutoSpectral.fcs" )
sf.lung  <- readFCS( "./Unmixed/Set1/Stained/D5 Lung_Set1.fcs" )

create.biplot( ols.lung, "BUV395-A", "BV421-A", asp, title = "OLS, no AF extraction" )
create.biplot( sf.lung,  "BUV395-A", "BV421-A", asp, title = "SpectroFlo" )
create.biplot( as.lung,  "BUV395-A", "BV421-A", asp, title = "AutoSpectral" )
```

![OLS, no AF
extraction](figures/Automated_workflow/Lung_OLS_no_AF_v2.jpg)

OLS, no AF extraction

![SpectroFlo Unmixed](figures/Automated_workflow/SpectroFlo.jpg)

SpectroFlo Unmixed

![AutoSpectral
Unmixed](figures/Automated_workflow/Lung_AutoSpectral_v2.jpg)

AutoSpectral Unmixed

Here we have CD45-BUV395 and CD4-BV421 in the lung. There really
shouldn’t be much of anything low for CD4 in the mouse. This is ungated
data, so we’re seeing everything, without any clean-up. Without AF
extraction, the lung’s AF puts a long diagonal smear through both
channels; with per-cell AF it is gone, and the CD4 T cells stand clear
of the negatives.

The original unmixing only uses a single autofluorescence parameter. You
can use multiple autofluorescence parameters to achieve better results
in SpectroFlo with this small panel, as it has been designed to
accommodate that. There is no one solution for that approach, though,
and it gets harder as panels get bigger.

Also, the plots shown here have hard cut-offs on the x and y axes,
determined by arguments to
[`create.biplot()`](https://drcytometer.github.io/AutoSpectral/reference/create.biplot.md).
That can be modified, of course, but as stated, you’re better off doing
that in dedicated flow analysis software.

If you are comparing files in FlowJo, set the same transformation on the
axes for every file you compare: FlowJo V10 otherwise picks a different
scale for each.

## What next

- [Per-Cell
  Autofluorescence](https://drcytometer.github.io/AutoSpectral/articles/10_Single_Cell_AutoFluorescence.md),
  [Spectral
  Variation](https://drcytometer.github.io/AutoSpectral/articles/11_Per_Cell_Optimization.md)
  and [Noise
  Modelling](https://drcytometer.github.io/AutoSpectral/articles/18_Weighted_Least_Squares.md)
  explain what each step does.
- [Re-running
  AutoSpectral](https://drcytometer.github.io/AutoSpectral/articles/12_Reload_AutoSpectral.md):
  picking up a saved model or run later.
- [Speed It
  Up](https://drcytometer.github.io/AutoSpectral/articles/14_Speed_It_Up.md):
  getting the most out of AutoSpectralRcpp.

### References

- Ferrer-Font L, Small SJ, Lewer B, Pilkington KR, Johnston LK, Park LM,
  Lannigan J, Jaimes MC, Price KM (2021). Panel optimization for
  high-dimensional immunophenotyping assays using full-spectrum flow
  cytometry. *Curr Protoc* 1(9):e222.
  [doi:10.1002/cpz1.222](https://doi.org/10.1002/cpz1.222)
- Mage PL, Konecny AJ, Mair F (2026). Measurement and prediction of
  unmixing-dependent spreading due to collinearity in spectral flow
  cytometry. *Cytometry A* 109(6):436-455.
  [doi:10.1002/cyto.a.70044](https://doi.org/10.1002/cyto.a.70044)
- Roca CP, Burton OT, Gergelits V, Prezzemolo T, Whyte CE, Halpert R,
  Kreft L, Collier J, Botzki A, Spidlen J, Humblet-Baron S, Liston A
  (2021). AutoSpill is a principled framework that simplifies the
  analysis of multichromatic flow cytometry data. *Nat Commun*
  12(1):2890.
  [doi:10.1038/s41467-021-23126-8](https://doi.org/10.1038/s41467-021-23126-8)
- Roederer M (2002). Compensation in flow cytometry. *Curr Protoc Cytom*
  Chapter 1:Unit 1.14.
  [doi:10.1002/0471142956.cy0114s22](https://doi.org/10.1002/0471142956.cy0114s22)
