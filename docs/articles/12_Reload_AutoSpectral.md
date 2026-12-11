# 12 Re-running AutoSpectral

## Coming back to a run

AutoSpectral 2.0 keeps everything a run needs in its run folder: the
model (`autospectral_model.rds`, with the spectra, AF profiles, noise
model and the rest), the stage table and the list of unmixed files.
Coming back to an experiment means pointing AutoSpectral at that folder
again.

### In the app

Start the app from the same folder you started it from before:

``` r

library( AutoSpectral )
setwd( "~/Documents/My experiment" )
launch.autospectral.app()
```

The app restores where you left it: the cytometer, the control file and
its folder, the sample folders and the sample table, the additional
unstained samples and the last run folder (they are kept in
`autospectral_app_state.rds` in that folder; “Start afresh” forgets
them). If a run was still going when you closed the app, the Run page
picks it up and follows it.

From there:

- **To look at a finished run**, open the Review page, or choose any
  earlier run under “Recent runs”.
- **To unmix more samples with the same controls**, add their folder on
  the Samples page, give them their AF profiles, and press Start on the
  same run folder. Every preparation stage is reused, and only the new
  files are unmixed.
- **To change something**, edit the control file or the sample table, or
  change a setting on the Run page, and press Start on the same run
  folder. Only what depends on the change is run again: a corrected
  control file re-runs the spectra and every step after them; a
  different AF profile for one sample re-unmixes that sample only.
- **To start a separate run** with the same set-up, for example to
  compare settings, use “Set up a new run instead”: it gets its own
  folder and leaves the old one as it was.

### In R

Every run folder holds `run_autospectral.R`, the run as a single call.
Running it again, or the same
[`run.autospectral()`](https://drcytometer.github.io/AutoSpectral/reference/run.autospectral.md)
call from your own script, carries on in the same way: finished stages
whose inputs are unchanged are reused, and finished files are not
unmixed again.

``` r

source( "AutoSpectral_run_20261209_120847/run_autospectral.R" )
read.run.status( "AutoSpectral_run_20261209_120847" )$stages
```

To unmix new files with a finished model, without the rest of the run,
read the model and pass it to
[`unmix.folder()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.folder.md):

``` r

asp <- get.autospectral.param( cytometer = "aurora" )
model <- readRDS( "AutoSpectral_run_20261209_120847/autospectral_model.rds" )

model <- unmix.folder(
  fcs.dir       = "./More samples",
  asp           = asp,
  model         = model,
  af.assignment = "D2 Lung_Set1"
)
saveRDS( model, "AutoSpectral_run_20261209_120847/autospectral_model.rds" )
```

`af.assignment` names the AF profile of the new files (one name for all
of them, or a vector named by file). `names( model$af.profiles )` lists
the profiles in the model. Saving the model again keeps the new files’
AF priors for next time.

The model refuses parts that do not belong together: if you change the
spectra, `check.autospectral.model( model )` lists the parts that are
out of date and the step that rebuilds each.

### The 1.x way: spectra only

With the 1.x methods (`OLS`, `WLS` and the `joint` and `legacy`
pipelines), a run needed only the spectra and a `flow.control` list for
the channel and fluorophore names. That still works:

``` r

flow.control <- reload.flow.control( control.dir, control.def.file, asp )
spectral.matrix <- read.spectra( "Automated_autospectral_spectra.csv" )
unmix.folder( "./Raw samples", spectral.matrix, asp, flow.control, method = "WLS" )
```

[`read.spectra()`](https://drcytometer.github.io/AutoSpectral/reference/read.spectra.md)
reads a spectra CSV from `./table_spectra` by default;
`remove.af = TRUE` drops an `AF` row. See the [Legacy
pipelines](https://drcytometer.github.io/AutoSpectral/articles/Legacy_Pipelines.html)
page for the 1.x unmixing options.

------------------------------------------------------------------------

## Loading non-AutoSpectral spectral matrices

Spectra from other software can be used with the noise pipeline too:
read them into a matrix as below and pass it as `spectra` to
[`run.autospectral()`](https://drcytometer.github.io/AutoSpectral/reference/run.autospectral.md)
or
[`prepare.unmixing()`](https://drcytometer.github.io/AutoSpectral/reference/prepare.unmixing.md),
and AutoSpectral builds the rest of the model around it from your
controls. The sections below show how to get such a matrix out of
FlowJo, SpectroFlo and BD Chorus.

### FlowJo Spectra

You can also load a spectral matrix you’ve prepared using something
else. For instance, we can spectra that we isolate in FlowJo or directly
pull them from the SpectroFlo Experiment file. Why would you want to do
this? Well, perhaps you’re struggling with AutoSpectral and know you can
get decent spectra from your beads in FlowJo or know that you’ve already
gotten clean spectra on your cytometer’s software. Maybe you’d just like
to try out different unmixing approaches, perhaps checking the per-cell
autofluorescence extraction. Let’s look at how to do this.

You’ll need to run the steps above up to the point of loading in the
spectra. In other words, you need to create `asp`, `control.dir`,
`control.def.file` and `flow.control`. Hopefully this can be simplified
in the future.

Now, to load in a matrix from FlowJo, first create it using the Spectral
Population Viewer tool. Use negative and positive gating, as appropriate
for your sample.
<https://docs.flowjo.com/flowjo/advanced-features/spectral-populations/>

![FlowJo Spectral Viewer](figures/FlowJo_Spectral_Viewer.jpg)

FlowJo Spectral Viewer

To get the spectral (spillover) data, first set the Spectral Viewer Plot
to normalized values by going to Options/Normalized/Only Positive
Values. Then, right click on the plot and “Copy Content”. Paste this
into your favorite spreadsheet program (e.g., Excel), which will
probably give you a mess like this:

![FlowJo Matrix Formatting](figures/FlowJo_matrix_formatting.png)

FlowJo Matrix Formatting

![FlowJo Matrix Formatting](figures/Reformatted_FlowJo_Matrix.jpg)

FlowJo Matrix Formatting

To reformat it, click on the clipboard icon and select “Use Text Import
Wizard”. Select “delimited”, hit “Next”, then select “Comma” and finally
“Finish”.

![Text Import Wizard](figures/Text_import_wizard.jpg)

Text Import Wizard

![FlowJo Matrix Reformatted](figures/Reformatted_FlowJo_Matrix.jpg)

FlowJo Matrix Reformatted

The spectra are normalized to 100 in FlowJo, whereas in AutoSpectral and
in SpectroFlo everything is normalized to 1. You’ll need to re-normalize
to 1 (i.e., divide by 100) if you want to use this for unmixing. If you
start combining data from different sources with different normalization
schemes, re-normalize before unmixing or the normalization will carry
over into the scaling of the unmixed data, which you don’t want. This
renormalization happens automatically if you use the read.spectra
function below.

You should probably rename the stuff in column A to be the names of the
fluorophores, as this is what you’ll be importing into R.

Save the spreadsheet as a CSV file. Then you can read it into R as
follows:

``` r

spectra.file <- "FlowJo_Spectra.csv"
flowjo.spectra <- read.spectra(spectra.file, spectra.dir = "~/AutoSpectral_data/AlternativeMatrices/")
flowjo.spectra
```

### SpectroFlo Spectra

Pulling the spillover matrix directly from your SpectroFlo experiment is
also possible, provided you’ve gone through the unmixing process in
SpectroFlo. This should work whether you’ve used controls as part of a
Reference Group or used stored controls from the library. In other
words, we can obtain the spillover matrix that was used for the unmixing
in SpectroFlo.

List the name and location of your experiment file. The function will
extract the spillover matrix both to an object in R as well as writing a
copy to disk as a CSV file. Define where you’d like the CSV file to end
up as `output.dir`.

``` r

spectroflo.expt <- "~/AutoSpectral_data/AlternativeMatrices/20240620 Spectral Symposium-poor cell unmixed.Expt"
output.dir <- "./table_spectra"
spectral.matrix <- read.spectroflo.expt(spectroflo.expt, output.dir)
spectral.matrix
```

Note: this sometimes gives odd spectra. Check by plotting
`spectral.trace` or `spectral.heatmap`. I suspect this happens if you
re-import the experiment into an non-cytometer-connected version of
SpectroFlo, but I need to look into it a bit more.

Note 2: By default, the autofluorescence spectra stored in SpectroFlo
are not in a normalized format. I do not know why this is. When you read
them in using
[`read.spectroflo.expt()`](https://drcytometer.github.io/AutoSpectral/reference/read.spectroflo.expt.md),
they will be L-infinity (peak) normalized.

### BD (Chorus) Spectra

For BD instruments, the spectra are stored correctly in the `SPILL`
keyword in the unmixed flow files. So, these should be in any FCS file
from the A8 or S8 that is not a single-stained control and where you
have run the unmixing in Chorus. The file here is from OMIP-102 (Konecny
et al., 2024).

``` r

s8.fcs <- "~/AutoSpectral_data/S8_data/BP0323502_1.fcs"
chorus.spectra <- read.bd.spectra(s8.fcs)
chorus.spectra
```

A plea to instrument manufacturers: Please, please start doing what BD
is doing. Including the fluorophore spectra used for the unmixing
calculation in the FCS file provides really important information for QC
and reproducibility.

### References

- Konecny AJ, Mage PL, Tyznik AJ, Prlic M, Mair F (2024). OMIP-102:
  50-color phenotyping of the human immune system with in-depth
  assessment of T cells and dendritic cells. *Cytometry A*
  105(6):430-436.
  [doi:10.1002/cyto.a.24841](https://doi.org/10.1002/cyto.a.24841)
