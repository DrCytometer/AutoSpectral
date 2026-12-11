# What's New in 2.0

AutoSpectral 2.0 changes how files are unmixed by default and adds two
easier ways to run everything. This page is for users of 1.x. The full
list of changes is on the
[News](https://drcytometer.github.io/AutoSpectral/news/index.html) page.

## A new default unmixing: the noise pipeline

[`unmix.fcs()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.fcs.md)
and
[`unmix.folder()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.folder.md)
now default to `pipeline = "noise"`, the unmixing developed with
Honeychrome:

- **Per-cell autofluorescence (AF)**: each cell’s AF spectrum is chosen
  while leaving out the fluorophores the cell is clearly positive for,
  so real staining is not taken for AF, and the AF amount is weighed
  against the AF typical of cells of that size in the sample, so bright
  cells no longer pile up at zero AF. See [Per-Cell
  Autofluorescence](https://drcytometer.github.io/AutoSpectral/articles/10_Single_Cell_AutoFluorescence.html).
- **AF shape bend**: on high-AF cells the AF spectrum may bend a little
  along shapes learnt from the unstained sample.
- **Noise-weighted unmixing (M2pg)**: each detector counts according to
  its expected noise in that cell (an electronic floor plus photon
  noise, from a noise model fitted to your controls), with a mild pull
  towards zero for fluorophores inside their negative’s spread. The
  spillover spread is measured again under this unmixing until it
  settles. See [Noise Modelling and Weighted
  Unmixing](https://drcytometer.github.io/AutoSpectral/articles/18_Weighted_Least_Squares.html).
- **Spectral variant terms** (learnt by default, used with
  `use.variants = TRUE`): instead of picking a variant spectrum per
  cell, the unmixing is told how each dye’s spectrum varies. See
  [Spectral
  Variation](https://drcytometer.github.io/AutoSpectral/articles/11_Per_Cell_Optimization.html).
- **Spectral Correction**
  ([`fix.my.unmix()`](https://drcytometer.github.io/AutoSpectral/reference/fix.my.unmix.md),
  rewritten): corrects reference spectra from fully stained samples,
  with the corrected rows stored next to the base spectra and used for
  the samples they were measured on. See [Spectral
  Correction](https://drcytometer.github.io/AutoSpectral/articles/19_Correcting_Unmixing_Errors.html).

## One model object

Everything the noise pipeline needs (spectra, AF profiles, spillover
spread, noise model, variant terms, settled spread, AF shape bends,
corrections and the per-sample table) is held in one object of class
`autospectral.model`, saved as `autospectral_model.rds`. Each part
records what it was built from, and a part built with other spectra or
controls is refused, naming the step to run again.
[`prepare.unmixing()`](https://drcytometer.github.io/AutoSpectral/reference/prepare.unmixing.md)
builds the model in one call; `unmix.fcs( model = )` and
`unmix.folder( model = )` use it.

## Two ways to run it

- **The AutoSpectral app**,
  [`launch.autospectral.app()`](https://drcytometer.github.io/AutoSpectral/reference/launch.autospectral.app.md),
  ships with the package (it replaces AutoSpectralHelper): control file,
  samples and their AF profiles, a run in the background that carries on
  when the app is closed, and a review of the results. See [The
  AutoSpectral
  App](https://drcytometer.github.io/AutoSpectral/articles/AutoSpectral_App.html).
- **[`run.autospectral()`](https://drcytometer.github.io/AutoSpectral/reference/run.autospectral.md)**
  runs the whole pipeline from the control file to the unmixed files in
  one call, with a stage table, and resumes from the first stage whose
  inputs changed. See the [Scripted
  Workflow](https://drcytometer.github.io/AutoSpectral/articles/01_Automated_Spectral_Workflow.html).

## What changes for your 1.x scripts

- A call such as
  `unmix.fcs( fcs.file, spectra, asp, flow.control, method = "AutoSpectral", af.spectra = af )`
  has no model, so through 2.0.x it **falls back to the 1.x `joint`
  pipeline with a warning**. From 2.1.0 it will stop. Add
  `pipeline = "joint"` to keep the 1.x result without the warning, or
  move to a model.
- `method = "OLS"`, `"WLS"`, `"Poisson"` and `"FastPoisson"` are
  unchanged.
- [`fix.my.unmix()`](https://drcytometer.github.io/AutoSpectral/reference/fix.my.unmix.md)
  takes a model and FCS file paths; its 1.x arguments (`flow.control`,
  `variants`, `bg.mode`, `af.spectra` and others) are gone.
- [`estimate.noise.model()`](https://drcytometer.github.io/AutoSpectral/reference/estimate.noise.model.md)
  fits one noise floor per particle class (cells, beads) by default;
  `sigma0.by.class = FALSE` gives the 1.9.x model.
- The first AF spectrum from
  [`get.af.spectra()`](https://drcytometer.github.io/AutoSpectral/reference/get.af.spectra.md)
  (the mean AF) is now scaled to peak 1 like the others. Extract AF
  profiles again.
- Without AutoSpectralRcpp, AF spectra now come from AutoSpectral’s own
  self-organising map instead of FlowSOM, so they differ slightly from
  1.9.x. FlowSOM, CompensAID and flowCore are no longer needed.
- Deprecated:
  [`unmix.gls()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.gls.md),
  [`unmix.af.gls()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.af.gls.md)
  and
  [`correct.spectra.glasso()`](https://drcytometer.github.io/AutoSpectral/reference/correct.spectra.glasso.md)
  (they warn when called). `fix.my.unmix.test()` is no longer exported.
- Unmixed files record how they were made in their keywords:
  `AUTOSPECTRALPIPELINE`, `UNMIXINGMETHOD` and `UNMIXINGSETTINGS`.

The 1.x pipelines, discrete variants and WLS/Poisson functions are
documented on the [Legacy
pipelines](https://drcytometer.github.io/AutoSpectral/articles/Legacy_Pipelines.html)
page. To reproduce a 1.x result exactly, install that release:
`pak::pak( "DrCytometer/AutoSpectral@v1.9.1" )`.

## AutoSpectralRcpp 2.0

The companion package has compiled versions of the per-cell AF, the M2pg
unmixing, the AF shape bend and Spectral Correction’s slopes and lasso,
and links a fast BLAS on macOS and Windows. AutoSpectral 2.0 works
without it but is much slower; with it, the demo experiment runs from
the control file to unmixed files in about a minute. AutoSpectral 2.0
needs AutoSpectralRcpp 2.0.0 or later. See [Speed It
Up](https://drcytometer.github.io/AutoSpectral/articles/14_Speed_It_Up.html).
