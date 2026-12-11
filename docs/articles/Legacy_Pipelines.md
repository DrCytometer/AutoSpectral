# Legacy Pipelines (1.x)

AutoSpectral 2.0 unmixes with the `"noise"` pipeline by default (see
[Noise Modelling and Weighted
Unmixing](https://drcytometer.github.io/AutoSpectral/articles/18_Weighted_Least_Squares.html)).
Everything that AutoSpectral 1.x did is still in the package, and this
page documents it so that older scripts keep working and stay explained:

- the `joint` and `legacy` per-cell pipelines of
  `unmix.fcs( method = "AutoSpectral" )`, with discrete spectral
  variants from
  [`get.spectral.variants()`](https://drcytometer.github.io/AutoSpectral/reference/get.spectral.variants.md);
- the 1.x per-cell AF options (`n.af.passes`, `refine.af.quantile`);
- the `OLS`, `WLS`, `Poisson` and `FastPoisson` methods,
  [`calculate.weights()`](https://drcytometer.github.io/AutoSpectral/reference/calculate.weights.md),
  [`unmix.wls()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.wls.md),
  [`unmix.poisson()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.poisson.md)
  and
  [`save.unmixing.matrix()`](https://drcytometer.github.io/AutoSpectral/reference/save.unmixing.matrix.md).

The step-by-step 1.x workflow with manual gating is on the [Full Legacy
Workflow](https://drcytometer.github.io/AutoSpectral/articles/01_Full_AutoSpectral_Workflow.html)
page.

``` r

library( AutoSpectral )
```

## Keeping 1.x behaviour

The default of
[`unmix.fcs()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.fcs.md)
and
[`unmix.folder()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.folder.md)
changed in 2.0 from `pipeline = "joint"` to `pipeline = "noise"`. A 1.x
call that gives `method = "AutoSpectral"` and AF spectra but no `model`
still runs: through 2.0.x it falls back to `joint` with a warning, and
from 2.1.0 it will stop. To keep the 1.x result without the warning, say
which pipeline you want:

``` r

unmix.fcs(
  fcs.file = "./Raw/Set1/Stained/C3 Lung_GFP_003_Samples.fcs",
  spectra = spectra,
  asp = asp,
  flow.control = flow.control,
  method = "AutoSpectral",
  af.spectra = lung.af,
  pipeline = "joint"
)
```

To reproduce a 1.x result exactly, install that release, for example
`pak::pak( "DrCytometer/AutoSpectral@v1.9.1" )`. AF spectra extracted
without AutoSpectralRcpp differ slightly from 1.9.x, because 2.0 uses
its own self-organising map in place of FlowSOM.

## Per-cell AF in the 1.x pipelines

[`get.af.spectra()`](https://drcytometer.github.io/AutoSpectral/reference/get.af.spectra.md)
builds the AF library in the same way in both versions. In the 1.x
pipelines each cell is given the library spectrum that best explains its
residual, and its AF abundance is the projection onto that spectrum,
clamped at zero. The `"noise"` pipeline replaces both steps with the
positivity-weighted choice and the noise-aware AF abundance described in
[Per-Cell
Autofluorescence](https://drcytometer.github.io/AutoSpectral/articles/10_Single_Cell_AutoFluorescence.html).

If you work with several tissues, give each sample the AF spectra of its
own tissue: for lung cells, the lung AF spectra. A non-matching library
does not cause problems, but the result is not as good, because the best
match is not present for every cell.

### Refining the AF library

`get.af.spectra( refine = TRUE )` (the default since 1.0.0) unmixes the
unstained sample with per-cell AF, takes the cells furthest from zero in
the unmixed fluorophore channels (any signal there is error) and
clusters them again, adding AF spectra that focus on those cells. This
is most useful for complex tissues, where it places the last 1 to 3% of
cells correctly.

### Multipass AF assignment

For messy samples (tissues, tumours) one AF pass per cell may not remove
everything, particularly on the cells with the most AF. The `joint`
pipeline can give each cell more than one AF assignment:

- `n.af.passes` (default `1`): the number of AF passes per cell. With
  `2`, the residual left after the first pass is scored against the AF
  library again and, if a better match is found, that AF contribution is
  added on top of the first.
- `refine.af.quantile` (default `0.5`): only cells at or above this
  quantile of first-pass AF abundance get the further passes. `1` sends
  every cell through them, which is rarely needed and slower. About
  `0.7` suits most problem samples.

``` r

unmix.fcs(
  fcs.file = "./Raw/Set1/Stained/C3 Lung_GFP_003_Samples.fcs",
  spectra = spectra,
  asp = asp,
  flow.control = flow.control,
  method = "AutoSpectral",
  af.spectra = lung.af,
  pipeline = "joint",
  n.af.passes = 2L,
  refine.af.quantile = 0.5
)
```

For clean PBMC-type samples `n.af.passes = 1` is usually enough.

## Discrete spectral variants

In AutoSpectral 1.x each fluorophore’s spectral variation was handled by
**picking**: a set of variant spectra was built from each single-stained
control, and for each cell the variants that best explained it were
chosen. The `"noise"` pipeline instead learns variant terms and lets the
weighting absorb the variation; see [Spectral Variation: Variant
Terms](https://drcytometer.github.io/AutoSpectral/articles/11_Per_Cell_Optimization.html).
The two are separate: `spectra.variants` is used only by the `joint` and
`legacy` pipelines, and the variant terms only by `"noise"`.

### Finding variants

[`get.spectral.variants()`](https://drcytometer.github.io/AutoSpectral/reference/get.spectral.variants.md)
reads each single-stained control, takes the brightest events in the
peak channel that are not AF, and clusters them with a self-organising
map:

``` r

asp <- get.autospectral.param( cytometer = "aurora", figures = TRUE )
spectra <- read.spectra( "Cells AF Removed autospectral spectra.csv" )

variants <- get.spectral.variants(
  control.dir = "./Raw/Set1/Reference Group",
  control.def.file = "fcs_control_file.csv",
  asp = asp,
  spectra = spectra
)
```

The AF spectra for the controls are extracted on the fly from the `AF`
sample in the control file (since 1.6.0). The result is a list holding
the positivity thresholds of each unmixed channel (the 99.5th percentile
on the unstained cell control) and one matrix of variant spectra per
fluorophore. It is saved as an `.rds` file in `asp$variant.dir` (or
`output.dir`), with a plot per fluorophore.

| Argument | Default | Meaning |
|----|----|----|
| `som.dim` | `5` | Side of the SOM grid; up to `som.dim^2` variants per fluorophore. |
| `n.cells` | `10000` | Positive events per fluorophore used for the SOM (downsampled above this). |
| `k.neighbors` | `3` | Scatter-matched neighbours from the unstained sample used for each event’s background. |
| `sim.threshold` | `0.985` | Cosine similarity to the fluorophore’s spectrum below which a variant is dropped. |
| `stained.sample` | `NULL` | Optional fully stained file; its per-fluorophore brightness weights the optimisation necessity score. |
| `optimize.necessity.threshold` | `0.01` | Fluorophores scoring below this are marked as not needing optimisation and skipped. |
| `spread.estimator` | `"binned.mad"` | How the spillover spread is measured (`"huber.squared"` for the older estimator). |

Variation is only allowed within the range seen in the control. If the
`spectra` are wrong, the variants will be too.

Here is BUV661 (anti-mouse CD19). The dark line is the fluorophore’s
spectrum, the shaded region the range of its variants. The main
variation is in the R1 and R2 detectors: the share of red-laser
excitation of the acceptor varies from cell to cell, probably because
the vial holds a mixture of intact and partly broken tandem. Any dye
read mostly in R1 and R2, such as APC, then shows spread on
BUV661-positive cells.

![BUV661 variability](figures/BUV661_variants.jpg)

BUV661 variability

PE-Vio770, essentially PE-Cy7, shows tandem breakdown as variation
around YG1, where PE itself emits. The variation in the mid-UV,
mid-violet and narrow-blue detectors is AF.

![PE-Vio770 variation](figures/PE-Vio770_variants.jpg)

PE-Vio770 variation

### Unmixing with variants: the joint pipeline

The `joint` pipeline (the 1.x default from 1.6.0) looks at how each
fluorophore’s variation would propagate into the unmixed data (the
covariance tells it where the error will go; the cell’s residual tells
it in which direction), and holds off choosing a variant for one
fluorophore until the fluorophores competing for the same information
have been assessed.

``` r

unmix.fcs(
  fcs.file = "./Raw/Set1/Stained/C3 Lung_GFP_003_Samples.fcs",
  spectra = spectra,
  asp = asp,
  flow.control = flow.control,
  method = "AutoSpectral",
  af.spectra = lung.af,
  spectra.variants = variants,
  pipeline = "joint",
  n.passes = 1
)
```

| Argument | Default | Meaning |
|----|----|----|
| `n.passes` | `1` | Passes of variant selection. 2 to 10 can help messy data; time grows about linearly. |
| `collinear.threshold` | `0.5` | Cosine similarity above which two variants are treated as collinear (for example APC and BUV661) and resolved together. Lower is more thorough and slower. |
| `joint.pair.resolution` | `TRUE` | Test competing pairs jointly. |
| `cell.weight` | `TRUE` on the ID7000, else `FALSE` | Weight each cell’s solve by each detector’s fitted signal. |
| `noise.floor` | `125` | Lowest signal used for a detector’s weight, so dark detectors do not get runaway weight. |
| `alpha` | `0.5` | Balance between the residual and the covariance-based spillover when scoring candidates. |

### The legacy pipeline

`pipeline = "legacy"` is the method used up to 1.5: variants are
pre-screened per cell by how well the change from the base spectrum
lines up with the cell’s residual, and the selection is made using only
the fluorophores the cell is positive for. That last shortcut makes it
fast but can create discontinuities in the unmixed data. `speed` sets
how many candidates are tested per cell (`"fast"` 1, `"medium"` 3,
`"slow"` 10), and `n.variants` overrides it:

``` r

unmix.fcs(
  fcs.file = "./Raw/Set1/Stained/C3 Lung_GFP_003_Samples.fcs",
  spectra = spectra,
  asp = asp,
  flow.control = flow.control,
  method = "AutoSpectral",
  af.spectra = lung.af,
  spectra.variants = variants,
  pipeline = "legacy",
  n.variants = 100
)
```

### How well variant picking works

On a synthetic 42-colour Aurora set, BUV661+ and APC+ events (CD19 and
Foxp3, not co-expressed) were combined in silico, so that ground truth
was known for BUV661+, APC+ and double-positive events. With OLS, BUV661
cells were wrongly called APC-positive against a threshold of twice the
unstained 99.5th percentile. Per-cell variant picking reduced these
errors and lowered the spread (median absolute deviation) of true
BUV661+APC- events in the APC channel from 2,194 to 723 (lower is
better). The figure was produced with the legacy pipeline; the joint
pipeline gives similar results.

![Synthetic per-cell fluorophore
optimization](figures/Synthetic_perCell_fluor.jpg)

Synthetic per-cell fluorophore optimization

The cosine similarity between the assigned and the true BUV661 spectrum
was also closer to 1 (higher is better).

![Matching the underlying spectrum](figures/perCellFluor_similarity.jpg)

Matching the underlying spectrum

## OLS, WLS and Poisson unmixing

These methods use one spectrum per fluorophore, no per-cell AF and no
variants. Pick them with `method`:

``` r

unmix.fcs( fcs.file, spectra, asp, flow.control, method = "OLS" )
unmix.fcs( fcs.file, spectra, asp, flow.control, method = "WLS" )
unmix.fcs( fcs.file, spectra, asp, flow.control, method = "Poisson" )
unmix.fcs( fcs.file, spectra, asp, flow.control, method = "FastPoisson" )
```

OLS treats every detector as equally reliable (Futamura et al., 2015;
Nolan et al., 2013). The noise model of the `"noise"` pipeline weights
each detector by its expected noise in each cell, with an electronic
floor and photon noise; WLS and Poisson below are its older, simpler
special cases.

### WLS

WLS weights each detector by one over its mean signal (photon noise
only, no floor, one set of weights for the whole file): a detector
carrying a large signal has a large absolute variance and gets less
weight, and a detector that reliably reads near zero gets more. Means
below `noise.floor` (default `125`) are raised to it before the
reciprocal is taken.

[`calculate.weights()`](https://drcytometer.github.io/AutoSpectral/reference/calculate.weights.md)
computes the weights from a file:

``` r

weights <- calculate.weights(
  fcs.file = "./samples/representative_sample.fcs",
  spectral.channels = flow.control$spectral.channel,
  save = TRUE,
  output.dir = "./table_spectra",
  filename = "weights.csv"
)
```

`unmix.wls( raw.data, spectra, weights )` unmixes a matrix (cells x
detectors) and computes the weights from `raw.data` when `weights` is
`NULL`. The solve is by SVD of the weighted design, \hat{x} = (A^T W
A)^{-1} A^T W y.

With `unmix.fcs( method = "WLS" )` and no `weights`, each file gets its
own weights from its first 100,000 events. For a batch, compute one set
of weights from a representative file, or from a concatenation of the
samples, and pass it to every file so that the unmixing matrix is the
same for all of them:

``` r

concatenateFCS(
  fcs.paths = list.files( "./samples", pattern = "\\.fcs$", full.names = TRUE ),
  output.name = "My merged.fcs",
  output.dir = "./concatenated_fcs"
)

weights <- calculate.weights(
  fcs.file = "./concatenated_fcs/My merged.fcs",
  spectral.channels = flow.control$spectral.channel
)

unmix.folder(
  fcs.dir = "./samples",
  spectra = spectra,
  asp = asp,
  flow.control = flow.control,
  method = "WLS",
  weights = weights
)
```

Avoid a representative file that is missing markers or has few cells.

### Saving the unmixing matrix

[`save.unmixing.matrix()`](https://drcytometer.github.io/AutoSpectral/reference/save.unmixing.matrix.md)
writes the OLS matrix, or the WLS matrix when `weights` is given, to a
CSV, with a heatmap of the coefficients when `figures = TRUE`:

``` r

save.unmixing.matrix( spectra, filename = "unmixing_matrix_OLS" )
save.unmixing.matrix( spectra, weights = weights, filename = "unmixing_matrix_WLS" )
```

### Poisson

[`unmix.poisson()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.poisson.md)
replaces the file’s weights with each cell’s own: starting from the WLS
solution, it fits a Poisson model with an identity link per cell by
iteratively reweighted least squares, so the weights follow that cell’s
predicted signal. A cell that does not converge keeps its WLS result.
`method = "FastPoisson"` runs the same loop in C++ (AutoSpectralRcpp)
and falls back to `Poisson` without it. Poisson unmixing helps most in
small panels on many detectors with a wide dynamic range (Novo et al.,
2013).

## References

- Futamura K, Sekino M, Hata A, Ikebuchi R, Nakanishi Y, Egawa G,
  Kabashima K, Watanabe T, Furuki M, Tomura M (2015). Novel
  full-spectral flow cytometry with multiple spectrally-adjacent
  fluorescent proteins and fluorochromes and visualization of in vivo
  cellular movement. *Cytometry A* 87(9):830-842.
  [doi:10.1002/cyto.a.22725](https://doi.org/10.1002/cyto.a.22725)
- Kmet R, Novo D (2025). Reducing spreading: removing the impact of
  irrelevant dyes improves unmixed flow cytometry data. *Cytometry A*.
  [doi:10.1002/cyto.a.24957](https://doi.org/10.1002/cyto.a.24957)
- Kohonen T (1995). *Self-organizing maps*. Springer.
- Nolan JP, Condello D, Duggan E, Naivar M, Novo D (2013). Visible and
  near infrared fluorescence spectral flow cytometry. *Cytometry A*
  83(3):253-264.
  [doi:10.1002/cyto.a.22241](https://doi.org/10.1002/cyto.a.22241)
- Novo D, Gregori G, Rajwa B (2013). Generalized unmixing model for
  multispectral flow cytometry utilizing nonsquare compensation
  matrices. *Cytometry A* 83(5):508-520.
  [doi:10.1002/cyto.a.22272](https://doi.org/10.1002/cyto.a.22272)
