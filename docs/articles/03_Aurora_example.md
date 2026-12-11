# 03 Aurora Example

This example runs AutoSpectral 2.0 on data from a 5-laser Cytek Aurora,
first as one call to
[`run.autospectral()`](https://drcytometer.github.io/AutoSpectral/reference/run.autospectral.md)
(the noise pipeline: per-cell autofluorescence and noise-weighted
unmixing), then with standard OLS unmixing for comparison, and finally
with the gating-based control processing of AutoSpectral 1.x. The
[Scripted
Workflow](https://drcytometer.github.io/AutoSpectral/articles/01_Automated_Spectral_Workflow.html)
explains every step and option in more detail; [The AutoSpectral
App](https://drcytometer.github.io/AutoSpectral/articles/AutoSpectral_App.html)
does the same with a graphical interface.

``` r

library(AutoSpectral)
#> AutoSpectralRcpp detected: using Rcpp-accelerated readFCS and writeFCS.
```

To start, we need to get the relevant parameters for the cytometer. This
tells AutoSpectral a lot about what you’re doing. In this example, we’ll
use data from the Cytek Aurora.

``` r

asp <- get.autospectral.param(cytometer = "aurora", figures = TRUE)
```

Create a folder containing only the single-stained control FCS files
describe the path to that folder here.

``` r

control.dir <- "~/AutoSpectral_data/Aurora_example/Aurora_controls"
```

With this information, we can create a draft of the control file. More
detail on this in the dedicated [control file
article](https://drcytometer.github.io/AutoSpectral/articles/02_Control_File_example.html).

``` r

create.control.file(control.dir, asp)
```

To modify the control file open it in your favorite spreadsheet viewing
program.

For now, we’ll use the pre-filled control file, which you can get from
[Mendeley Data](https://data.mendeley.com/datasets/xzt3h3gnx9/1).

``` r

control.file <- "~/AutoSpectral_data/Aurora_example/aurora_fcs_control_file.csv"
```

## The whole pipeline in one call

[`run.autospectral()`](https://drcytometer.github.io/AutoSpectral/reference/run.autospectral.md)
checks the control file, extracts the spectra with
[`get.spectra.automated()`](https://drcytometer.github.io/AutoSpectral/reference/get.spectra.automated.md),
builds the AF profile from the unstained cell control (the `AF` row),
fits the noise model, measures the spillover spread and unmixes every
file in `fcs.dir`:

``` r

fully.stained.dir <- "~/AutoSpectral_data/Aurora_example/Aurora_fully_stained"

run.autospectral(
  control.dir      = control.dir,
  control.def.file = control.file,
  fcs.dir          = fully.stained.dir,
  asp              = asp,
  output.dir       = "AutoSpectral_run"
)
```

With one AF profile, every cell file gets it, so `af.assignment` is not
needed. If your samples come from tissues other than the controls, add
an unstained sample of each tissue with `unstained.samples` and say
which profile each file takes with `af.assignment` (see the [Scripted
Workflow](https://drcytometer.github.io/AutoSpectral/articles/01_Automated_Spectral_Workflow.html)).

The unmixed files are in `AutoSpectral_run/unmixed/`, with the model,
the figures of every step, and the run’s stage table. Follow a run, or
look at it afterwards, with:

``` r

read.run.status( "AutoSpectral_run" )
```

Called again with the same `output.dir`, the run reuses every finished
step whose inputs are unchanged.

## Standard OLS unmixing

To compare with what you get in SpectroFlo, unmix with ordinary least
squares and a single AF parameter. Use the spectra the run extracted, or
extract them directly:

``` r

spectra <- get.spectra.automated(
  control.dir      = control.dir,
  control.def.file = control.file,
  asp              = asp
)
```

## Gating-based control processing (1.x)

The gating route of AutoSpectral 1.x is still available, for example
when the automated extraction fails a control. Its spectra can be passed
to `run.autospectral( spectra = )`. Read in the FCS files, gate the
cells and organize the experiment:

``` r

flow.control <- define.flow.control(control.dir, control.file, asp)
```

Check the gating plots.

CD8 T cell gating: ![CD8 lymphocyte gating plot](figures/SparkUV387.jpg)

CD14 monocyte gating: ![CD14 monocyte gating plot](figures/BV510.jpg)

There are several parameters that control the automated gating. This
will be covered in a separate article.

Control cleaning is always recommended. The default option downsamples
and sets universal negatives, provided these are specified in the
control file. More detail on this in the [Cleaning
article](https://drcytometer.github.io/AutoSpectral/articles/09_Cleaning.html).

``` r

flow.control <- clean.controls(flow.control, asp)
```

This generates scatter-matching plots showing the FSC/SSC of the
positive events and events from the universal negative in the same
region.

CD8 scatter-matching plot: ![CD8 scatter match
plot](figures/SparkUV387_scatter_plot.jpg)

CD14 scatter-matching plot: ![CD14 scatter match
plot](figures/BV510_scatter_plot.jpg)

Spectra can now be isolated from the controls. By default, we use the
cleaned data. If you want to see the spectra without cleaning, set
`use.clean.expr` to `FALSE`.

``` r

spectra <- get.fluorophore.spectra(flow.control, asp)
```

Check the spectral traces and heatmaps–do they look right?

Normalized fluorophore signatures: ![Spectral
Trace](figures/UniversalNegativeSpectra.jpg) Spectral heatmap:
![Spectral heatmap](figures/Viridis_spectral_heatmap.jpg)

These spectra can be used for OLS unmixing as below, or passed to
`run.autospectral( spectra = spectra )`, which drops the AF row because
per-cell AF takes its place.

## Unmixing with OLS

Here we cover basic unmixing using ordinary least squares, which is what
you’ll get in SpectroFlo on the Aurora, with spectra from either route
above.
[`unmix.fcs()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.fcs.md)
takes the fluorophore and marker names from `flow.control`. With the
gating route you already have it; with spectra from
[`get.spectra.automated()`](https://drcytometer.github.io/AutoSpectral/reference/get.spectra.automated.md),
make a minimal one with
[`reload.flow.control()`](https://drcytometer.github.io/AutoSpectral/reference/reload.flow.control.md)
(see the [Scripted
Workflow](https://drcytometer.github.io/AutoSpectral/articles/01_Automated_Spectral_Workflow.html)).
Spectra from the gating route include a single AF row, much like
selecting the “spectral unmixing with autofluorescence extraction”
option; spectra from
[`get.spectra.automated()`](https://drcytometer.github.io/AutoSpectral/reference/get.spectra.automated.md)
do not. To unmix without AF extraction, remove the AF row from the
spectral matrix:

``` r

fluorophore.only.spectra <- spectra[rownames(spectra) != "AF", ]
```

We can unmix a single FCS file using standard OLS unmixing:

``` r

unmix.fcs(
  file.path( fully.stained.dir, "E1 Fresh_100ul_TS_BS_005.fcs" ),
  spectra,
  asp,
  flow.control,
  method = "OLS"
  )
```

Or, if we have a bunch of files in the folder, we can unmix them all:

``` r

unmix.folder(
  fully.stained.dir,
  spectra,
  asp,
  flow.control,
  method = "OLS"
  )
```

For faster processing, check for a `parallel` argument in the function
calls and use `parallel = TRUE` to activation parallel processing.
