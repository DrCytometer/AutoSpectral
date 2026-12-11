# 10 Per-Cell Autofluorescence

Autofluorescence (AF) is not one spectrum. A lung sample holds alveolar
macrophages, eosinophils, epithelial cells and lymphocytes, each with
its own mixture of NAD(P)H, flavins, porphyrins and lipofuscin, and even
within one cell type the AF of a bright cell differs from that of a dim
one. Extracting one AF spectrum (or a handful) treats all of these as
the same, and whatever does not fit ends up in the fluorophore channels
that resemble AF: the familiar skewed, smeared negatives in BUV395,
BUV496, BV421, BV510 and their neighbours.

AutoSpectral handles this per cell. It first builds a library of AF
spectra from an unstained sample, then gives every cell in the stained
sample the library spectrum that fits it best, at the amount that fits
it best. Version 2.0 changes how both of those choices are made, and
adds a third step for the cells with the most AF:

- **Positivity-weighted AF choice.** When judging which AF spectrum fits
  a cell, the fluorophores that cell is clearly positive for are left
  out of the judgement, so real staining is not mistaken for AF and
  removed.
- **Noise-aware AF amount.** A cell’s AF is read from the part of its
  light that no dye explains. On a cell that is bright for a dye, that
  reading is mostly the dye’s photon noise. The AF amount is weighed
  against the AF typical for cells of the same size in the sample, by
  how informative the cell’s own reading is.
- **AF shape bend.** In cells with a lot of AF, the true AF spectrum
  still differs a little from every library spectrum. The bend lets it
  change shape slightly, along a few shapes learnt from the unstained
  sample, by about as much as AF of that brightness varies there.

This page explains each step in plain terms, shows how to run it, and
ends with the mathematics. All of it is part of the `"noise"` pipeline
(the default from version 2.0); the AutoSpectral app and
[`run.autospectral()`](https://drcytometer.github.io/AutoSpectral/reference/run.autospectral.md)
do every step for you. The per-cell AF of the 1.x `joint` and `legacy`
pipelines is described on the [Legacy
pipelines](https://drcytometer.github.io/AutoSpectral/articles/Legacy_Pipelines.html)
page.

Here is a mouse lung sample from a 47-colour panel, BUV496 against
BV421, unmixed with per-cell AF from the wrong tissue (unstained
splenocytes) and from the right one (unstained lung). With the
splenocyte library, lung cells whose AF has no match there leave a
diagonal smear into BV421 and a population bending below zero; with the
lung’s own library, both go.

![Lung, splenocyte AF
profile](figures/AF/Lung_7C_splenocyte_AF_BUV496_BV421.jpg)

Lung, splenocyte AF profile

![Lung, lung AF profile](figures/AF/Lung_7C_lung_AF_BUV496_BV421.jpg)

Lung, lung AF profile

![Lung without AF extraction
(OLS)](figures/AF/af_without_extraction_lung.jpg)

Lung without AF extraction (OLS)

## Preparing the unstained sample

Everything here depends on the unstained sample, so the wet-lab side
matters.

- **Prepare a truly unstained sample.** No added fluorophores: no
  conjugated antibodies, no live/dead stain, no fluorescent buffers such
  as Brilliant Stain Buffer, and no fluorescent reporters. If your
  unstained cells express GFP, GFP becomes part of the AF library and is
  removed as AF. Contamination with stained cells, single-stained
  controls or beads is screened for (below), but it is better avoided.
- **Treat it like the fully stained sample.** Same protocol, including
  fixation and permeabilisation.
- **Acquire plenty of cells.** Ideally as many as in your stained
  samples. With 10,000 events, the rare high-AF populations that cause
  most of the trouble barely show up.
- **One unstained sample per sample type.** Spleen, lymph node and lung
  each need their own if you expect their AF to differ, and so may
  drastically different conditions (infected versus healthy, infant
  versus adult). For small differences, such as PBMC from several
  donors, a pooled unstained works well.

Pooling is safest in silico: concatenate the unstained FCS files with
[`concatenateFCS()`](https://drcytometer.github.io/AutoSpectral/reference/concatenateFCS.md).

## Step 1: the AF library of each unstained sample

[`get.af.spectra()`](https://drcytometer.github.io/AutoSpectral/reference/get.af.spectra.md)
reads an unstained FCS file and returns a matrix of AF spectra, one per
row. In the noise pipeline this runs once for every unstained cell
sample: the control file’s `AF` row, the unstained cell negatives in the
control file, and any further unstained samples you add (in the app,
“Additional unstained samples”; in scripts, `unstained.samples`). Each
library is an **AF profile**, named after its sample.

What happens inside:

1.  **Contaminant screen.** Events whose cosine similarity to any
    fluorophore spectrum is 0.99 or more (`contaminant.threshold`) are
    removed before anything else, so a stray stained cell or bead cannot
    become an AF spectrum.
2.  **Clustering.** A self-organizing map (SOM; Kohonen, 1995) is
    trained on the raw detector values together with an ordinary
    least-squares (OLS) unmix of the same events. Each SOM node is a
    candidate AF spectrum. The default `som.dim = 10` gives 100 nodes,
    enough even for mouse lung.
3.  **Refinement** (`refine = TRUE`, the default). The unstained sample
    is unmixed with the first library. Any signal left in the
    fluorophore channels is error, so the 1% of cells furthest from zero
    (`problem.quantile = 0.99`) are grouped by the pattern of their
    error, and each group seeds a candidate spectrum from its nearest
    neighbours in the full sample. A candidate joins the library only if
    the per-cell AF solver actually moves at least 8 of its seed cells
    onto it and their fit improves. This recovers the last 1 to 3% of
    cells, typically in complex tissues.
4.  **Deduplication.** Spectra with a cosine similarity of 0.995 or more
    to one already kept are dropped (`deduplicate = TRUE`,
    `duplication.threshold = 0.995`).
5.  **Ordering.** The population mean AF spectrum is added as the first
    row, and the rest are ordered by their spectral angle to it, so the
    row number (reported per cell as `AF Index`) grows with how unusual
    a cell’s AF is. AF Index can therefore be plotted and gated like any
    other parameter.
6.  **Negative envelope** (`envelope = TRUE`, the default). On a
    5,000-event subsample of the unstained cells, every fluorophore
    should read zero once the mean AF is taken out. It never does
    exactly, and how far off it reads grows with how much AF a cell has:
    more AF brings more photon noise, and bright AF varies in shape more
    than the library can follow. The envelope records how wide each
    fluorophore’s negative is as a smooth function of the AF amount. The
    AF choice below uses it to decide when a reading is more likely
    staining than AF. The subsample is stored with the envelope, so it
    can be measured again if the spectra change.

``` r

asp <- get.autospectral.param( cytometer = "aurora", figures = TRUE )
control.dir <- "./SSC"
control.file <- "fcs_control_file.csv"
spectra <- get.spectra.automated( control.dir, control.file, asp )

lung.af <- get.af.spectra( "./AF samples/G2 WT Lung_Samples.fcs",
                           asp, spectra, title = "Lung AF" )
```

You will rarely call this yourself:
[`prepare.unmixing()`](https://drcytometer.github.io/AutoSpectral/reference/prepare.unmixing.md)
and
[`run.autospectral()`](https://drcytometer.github.io/AutoSpectral/reference/run.autospectral.md)
extract every profile and keep them in the model. AF profiles saved by
version 1.9 or earlier have no envelope;
[`add.af.envelope()`](https://drcytometer.github.io/AutoSpectral/reference/add.af.envelope.md)
adds one from the original unstained file without changing the spectra.

The plots in the `figure_autofluorescence` folder show the range of AF
in each sample:

![Lung AF](figures/Lung_AF_20250909.jpg)![Brain
AF](figures/Brain_AF_20250909.jpg)![Spleen
AF](figures/Spleen_AF_20250909.jpg)

From the spread of those traces you can see why one or a few AF spectra
are rarely enough. Extracting several AF signatures by hand is the
established approach (Niewold et al., 2020; Kharraz et al., 2022; Wanner
et al., 2022; Jameson et al., 2022; Roet et al., 2024; Pilkington,
2024), but it is laborious and tends to produce poorly conditioned
unmixing matrices (Ferrer-Font et al., 2021; Jameson et al., 2022;
Pilkington, 2024; Roet et al., 2024). Per-cell AF never puts more than
one AF spectrum into a cell’s fit, so the library can be as large as the
sample needs.

![The negative envelope of the lung AF profile: binned variance of each
fluorophore on the lung unstained sample against AF abundance, and the
fitted curve](figures/AF/af_envelope_lung.png)

The negative envelope of the lung AF profile: binned variance of each
fluorophore on the lung unstained sample against AF abundance, and the
fitted curve

## Step 2: which AF profile each sample uses

Each stained sample is unmixed with one AF profile: the profile of the
unstained sample that matches it. Bead samples get none. With a single
profile there is nothing to decide. With several, each cell file needs
its profile named:

- **In the app**, on the Samples page, choose each file’s profile, or
  select files and press “Suggest AF profiles from scatter”.
- **In scripts**, give `af.assignment` to
  [`run.autospectral()`](https://drcytometer.github.io/AutoSpectral/reference/run.autospectral.md)
  or
  [`unmix.folder()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.folder.md)
  (one profile for every file, or a vector named by file), or a sample
  table
  ([`define.sample.table()`](https://drcytometer.github.io/AutoSpectral/reference/define.sample.table.md)).

[`suggest.af.profiles()`](https://drcytometer.github.io/AutoSpectral/reference/suggest.af.profiles.md)
(the app’s suggestion button) compares each sample’s forward and side
scatter with that of the unstained samples the profiles came from, and
suggests the closest. Samples that sit largely outside every reference
are flagged. It is a suggestion: lung and spleen can scatter alike, so
check it.

A cell file left without a profile when there are several stops the run
before any heavy work, naming the file. A non-matching profile does no
harm, but the result is not as good, because the best AF spectrum for
some cells is missing from the library.

## Step 3: AF for each cell

For each event of a stained sample, three things are decided.

### Which AF spectrum

Every spectrum in the profile is tried. For each, the amount of it that
fits the cell is read from the part of the cell’s light that no
fluorophore can produce, and the cell is unmixed with that much of it
removed. The spectrum that best explains the cell wins, judged on two
things together: how much it reduces the leftover light that nothing
explains, and how much it reduces the fluorophore readings.

The second of these is where 2.0 differs. In 1.x, every fluorophore
reading counted: a spectrum that reduced all fluorophore readings
towards zero scored well. On a cell that is genuinely bright for BV510,
that rewards the AF spectrum that removes the most BV510, which is the
wrong one. Now each fluorophore counts in the judgement only as far as
the cell is not clearly positive for it. “Clearly positive” is judged
against how wide that fluorophore’s negative would be on this cell: the
envelope at the cell’s AF level, plus the spillover spread from the dyes
the cell is bright for. A cell reading BV510 far above that width is
BV510 positive, and the AF choice ignores BV510 for it; a cell reading
BV510 within that width is treated as negative, and its BV510 reading
helps choose the AF.

### How much AF

The AF amount comes from the same place: the part of the cell’s light
outside what the fluorophores can produce. For a dim cell this reading
is good. For a cell that is bright for a dye, the dye’s photon noise
spills into that part too, and the AF reading becomes mostly noise.
Clamping the noisy readings at zero (as 1.x did) piles many bright cells
up at exactly zero AF, with their AF left in the fluorophore channels,
and leaves a tail of cells with too much AF taken out.

The noise-aware amount weighs each cell’s own reading against what is
typical, by how informative the reading is. What is typical is a
**prior** fitted once per sample by
[`fit.af.prior()`](https://drcytometer.github.io/AutoSpectral/reference/fit.af.prior.md)
on a random 20,000 events: the AF amount of cells of a given size (log
SSC), plus a broad second component so that cells with clearly unusual
AF (dead cells, high-AF myeloid cells) keep it. The noise model (see the
[Noise
Modelling](https://drcytometer.github.io/AutoSpectral/articles/18_Weighted_Least_Squares.md)
page) says how noisy each cell’s reading is. A dim cell keeps its own
reading; a cell whose reading is mostly noise is pulled towards the
typical AF of cells its size. The result is never below zero.

The chosen spectrum is the same either way; only the amount changes. The
prior is kept in the model for each file and fitted again only when the
file, its profile, the spread or the noise model change. A file with too
few usable events (fewer than 2,000) takes the prior of the unstained
sample its profile came from.

![Stained lung: AF amount against PE (top) and Spark YG 593 against PE
(bottom), with the clamped projection (left) and the noise-aware AF
amount (right)](figures/AF/af_amount_clamped_vs_noise.jpg)

Stained lung: AF amount against PE (top) and Spark YG 593 against PE
(bottom), with the clamped projection (left) and the noise-aware AF
amount (right)

### Saturated detectors

A detector at its ceiling reads the ceiling, not the cell. Events with
saturated detectors are fitted again on their other detectors (grouped
by which detectors are saturated), as long as every fluorophore can
still be told apart without them. Otherwise they keep their first
result.

### The AF shape bend

Per-cell AF gives each cell the closest library spectrum, scaled to the
cell. In cells with a lot of AF (lung and liver macrophages, dead cells,
the high-AF tail of most tissues), the real AF spectrum still differs a
little from every library spectrum, and at high AF a small difference in
shape leaves a large error. That error lands in the fluorophores whose
spectra resemble AF, so their spread widens with AF.

The bend lets the AF of high-AF cells change shape slightly. It is
learnt once per AF profile, on the unstained sample the profile came
from
([`learn.af.bend()`](https://drcytometer.github.io/AutoSpectral/reference/learn.af.bend.md),
stored in the model by
[`set.model.af.bend()`](https://drcytometer.github.io/AutoSpectral/reference/set.model.af.bend.md)):

- **The shapes.** Up to three directions from the library itself (how
  its spectra differ from one another), and up to three from what is
  left over in the 10% of unstained cells with the most AF once their
  own library spectrum is taken out. A shape must spread over at least
  four detectors, so a single noisy detector cannot become one.
- **How much.** For each shape, how far unstained cells actually bend
  along it, as a share of their AF, measured separately for cells at
  different AF levels, with the part due to detector noise taken off.
- **Who bends.** Cells below the sample’s 70th AF percentile are not
  bent at all. From the 70th to the 90th percentile the bend allowed
  grows to its full size.

In a stained sample, each high-AF cell’s bend is estimated from two
kinds of evidence: the detectors the fluorophores cannot explain, and
the fluorophores the cell is negative for (which should read near zero).
The estimate is held to the size learnt for that AF level, so a bend can
tidy up AF but cannot absorb a real dye. Each fluorophore is then
corrected by the bend estimated **without** that fluorophore’s own
reading, so a cell’s BV510 value cannot pull its own correction.

The AF amount and AF Index of a cell never change with the bend; only
the fluorophore values do. The bend is on by default
(`af.shape.bend = TRUE`) whenever the model holds one;
[`prepare.unmixing()`](https://drcytometer.github.io/AutoSpectral/reference/prepare.unmixing.md)
learns one for every profile unless `af.shape.bend = FALSE`. M2pg, the
noise-weighted fit that follows, uses the same bend in a different way:
it does not estimate a bent spectrum, but gives less weight to whatever
part of the cell such a bend could explain (see the [Noise
Modelling](https://drcytometer.github.io/AutoSpectral/articles/18_Weighted_Least_Squares.md)
page).

![Unstained lung: BUV496 against AF with the AF shape bend off and on,
and the spread of the fluorophores by AF percentile (top); the learnt
shapes (bottom)](figures/AF/af_bend_lung.jpg)

Unstained lung: BUV496 against AF with the AF shape bend off and on, and
the spread of the fluorophores by AF percentile (top); the learnt shapes
(bottom)

## Running it

In the noise pipeline all of this happens when a file is unmixed; there
is nothing extra to call. With the app or
[`run.autospectral()`](https://drcytometer.github.io/AutoSpectral/reference/run.autospectral.md),
the AF profiles, envelopes, priors and bends are made and kept in the
model. With your own model:

``` r

model <- prepare.unmixing(
  control.dir       = "./SSC",
  control.def.file  = "fcs_control_file.csv",
  asp               = asp,
  spectra           = spectra,
  unstained.samples = c( Lung   = "./AF samples/G2 WT Lung_Samples.fcs",
                         Spleen = "./AF samples/G1 WT Spleen_Samples.fcs" )
)

unmix.folder(
  fcs.dir       = "./Fully stained",
  asp           = asp,
  model         = model,
  pipeline      = "noise",
  af.assignment = c( "C3 Lung_GFP_003_Samples.fcs"   = "Lung",
                     "C1 Spleen_GFP_001_Samples.fcs" = "Spleen" )
)
```

The unmixed files carry two extra parameters, `AF` (the AF amount) and
`AF Index` (the library row each cell was given).

To look at the per-cell AF on its own, without the noise-weighted fit,
[`unmix.per.cell.af()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.per.cell.af.md)
takes raw events and a model and returns the fluorophores, `AF` and
`AF Index`:

``` r

raw <- readFCS( "./Fully stained/C3 Lung_GFP_003_Samples.fcs" )
prior <- fit.af.prior( "./Fully stained/C3 Lung_GFP_003_Samples.fcs",
                       model, af.profile = "Lung", asp = asp )
per.cell <- unmix.per.cell.af( raw, model, af.profile = "Lung",
                               asp = asp, af.prior = prior )
```

Options and defaults:

| Argument | Where | Default | Effect |
|----|----|----|----|
| `som.dim` | [`get.af.spectra()`](https://drcytometer.github.io/AutoSpectral/reference/get.af.spectra.md) | `10` | SOM size; 10 gives up to 100 spectra before refinement. |
| `refine` | [`get.af.spectra()`](https://drcytometer.github.io/AutoSpectral/reference/get.af.spectra.md) | `TRUE` | Second round of discovery on the worst 1% of cells. |
| `contaminant.threshold` | [`get.af.spectra()`](https://drcytometer.github.io/AutoSpectral/reference/get.af.spectra.md) | `0.99` | Cosine similarity at which an unstained event is taken for a contaminant. |
| `envelope` | [`get.af.spectra()`](https://drcytometer.github.io/AutoSpectral/reference/get.af.spectra.md) | `TRUE` | Measure and attach the negative envelope. |
| `positivity` | [`unmix.per.cell.af()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.per.cell.af.md) | `TRUE` | Positivity-weighted AF choice (needs the envelope). |
| `abundance` | [`unmix.per.cell.af()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.per.cell.af.md) | `"noise.aware"` | `"clamped"` gives the 1.x amount. |
| `handle.saturation` | [`unmix.per.cell.af()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.per.cell.af.md) | `TRUE` | Refit events with saturated detectors. |
| `af.shape.bend` | [`prepare.unmixing()`](https://drcytometer.github.io/AutoSpectral/reference/prepare.unmixing.md), [`unmix.fcs()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.fcs.md) | `TRUE` | Learn and use the AF shape bend. |
| `use.rcpp` | [`unmix.per.cell.af()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.per.cell.af.md) | `FALSE` | Run the per-cell work in AutoSpectralRcpp (same results). [`unmix.fcs()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.fcs.md) turns it on when AutoSpectralRcpp 2.0 is installed. |

## Limits of this version

- One AF profile per sample. A pooled sample of two tissues needs a
  profile extracted from a matching pool.
- The prior’s typical AF depends on side scatter only.
- One bend per AF profile, learnt on its unstained sample and used for
  every sample unmixed with that profile; the 70th and 90th percentiles
  are fixed, not chosen per sample.
- The bend acts only with the noise-aware AF amount, and events refitted
  for saturated detectors are not bent.

## Why the residual is not the AF

A common idea is to take what unmixing leaves over (the residual) and
treat it as the cell’s AF. It does nothing. Only the part of the AF that
resembles a combination of fluorophore spectra changes the unmixed
values; that part is credited to those fluorophores, and it is exactly
the part the residual does not contain. The residual is, by
construction, what the fluorophores cannot produce, so unmixing it again
gives zero for every fluorophore. The residual tells you **which** AF
spectrum a cell has and **how much** of it; the AF spectrum’s own
projection onto the fluorophores is what then has to be taken out. That
is what per-cell AF does, and why it needs a library of real AF spectra
rather than the residual itself.

## Mathematical formulation

### Notation

| Symbol | Meaning |
|----|----|
| \mathbf{y} | An event’s raw signal, one value per detector (D detectors) |
| \mathbf{S} | Fluorophore spectra, F \times D, each row peak-normalised |
| \mathbf{U} = (\mathbf{S}\mathbf{S}^\top)^{-1}\mathbf{S} | OLS unmixing matrix, F \times D |
| \mathbf{a}\_j | Spectrum j of the AF profile, j = 1 the mean AF |
| \mathbf{u} = \mathbf{U}\mathbf{y} | AF-free OLS unmix of the event |
| V_d(\mu) | Noise model of detector d at signal \mu (Noise modelling page) |
| \boldsymbol{\Sigma}^{\mathrm{SS}} | Spillover spread, source \times target |

### The library

Each AF spectrum splits into the part the fluorophores can produce and
the part they cannot:

\mathbf{v}\_j = \mathbf{U}\mathbf{a}\_j, \qquad \mathbf{r}\_j =
\mathbf{a}\_j - \mathbf{S}^\top\mathbf{v}\_j .

\mathbf{v}\_j (length F) is what one unit of AF j adds to the unmixed
fluorophores; \mathbf{r}\_j (length D) is orthogonal to every
fluorophore spectrum. The amount of AF j in the event is read from
\mathbf{r}\_j alone,

k_j = \max\\\left(0,\\ \frac{\mathbf{r}\_j^\top\mathbf{y}}{D_j}\right),
\qquad D_j = \max\\\left(\lVert\mathbf{r}\_j\rVert^2,\\ 0.01\\\max_i
\lVert\mathbf{r}\_i\rVert^2\right),

the floor stopping a spectrum that lies almost inside the fluorophore
span from receiving an exploding amount. With AF j at amount k, the
fluorophores are (Frisch-Waugh-Lovell)

\mathbf{x} = \mathbf{u} - k\\\mathbf{v}\_j .

The fluorophore weights come from the library’s own variability carried
into fluorophore space: w_f =
\sqrt{\left\[\mathbf{U}\\\mathrm{Cov}(\mathbf{a})\\\mathbf{U}^\top\right\]\_{ff}}.

### The envelope

On the stored unstained subsample, each event is unmixed with the mean
AF removed, \mathbf{x}^{(0)} = \mathbf{u} - k_1\mathbf{v}\_1. In 20
quantile bins of k_1, the squared normalised MAD of every fluorophore is
fitted, by non-negative least squares on the relative error, as

\mathrm{var}^{\mathrm{env}}\_f(k) = c\_{0f} + c\_{1f}\\k + c\_{2f}\\k^2
,

with c\_{0f} floored at 5% of the overall squared MAD. The linear term
is AF photon noise, the quadratic term AF shape varying more than the
library resolves.

### Positivity-weighted choice

At the mean-AF position \mathbf{x}^{(0)}, fluorophore f is judged
against

\mathrm{var}\_f = \mathrm{var}^{\mathrm{env}}\_f(k_1) + \sum\_{g}
\Sigma^{\mathrm{SS}}\_{gf}\\\max\\\left(x^{(0)}\_g, 0\right), \qquad p_f
= \mathrm{erf}\\\left(\frac{\max(x^{(0)}\_f,
0)}{\sqrt{2\\\mathrm{var}\_f}}\right),

so p_f \approx 0 for a reading inside its negative and p_f \to 1 for a
clear positive. Each candidate j is scored by two proportional errors,

e^{\mathrm{fluor}}\_j = \frac{\sum_f w_f\\(1 - p_f)\\(u_f - k_j
v\_{jf})^2}{\sum_f w_f\\(1 - p_f)\\u_f^2}, \qquad e^{\mathrm{resid}}\_j
= \frac{\lVert \mathbf{e}\_0 - k_j\\\mathbf{r}\_j\rVert^2}{\lVert
\mathbf{e}\_0\rVert^2},

with \mathbf{e}\_0 = \mathbf{y} - \mathbf{S}^\top\max(\mathbf{u}, 0) the
raw residual before AF, and the event takes

j^\ast = \arg\min_j \left\[\log e^{\mathrm{fluor}}\_j + \log
e^{\mathrm{resid}}\_j\right\]

(ties to the lower row). Without an envelope, p_f = 0 for every f, which
is the joint covariance-weighted L2 score of
[`assign.af.joint.cov.l2()`](https://drcytometer.github.io/AutoSpectral/reference/assign.af.joint.cov.l2.md).
Both errors are quadratic in k_j, so every candidate is scored for every
event with a few matrix products.

### Noise-aware AF amount

For the chosen spectrum the unclamped reading is \hat{k} =
\mathbf{r}\_{j^\ast}^\top\mathbf{y} / D\_{j^\ast}, with sampling
variance

s^2 = \frac{\sum_d r\_{j^\ast d}^2\\V_d(\mu_d)}{D\_{j^\ast}^2}, \qquad
\boldsymbol{\mu} = \mathbf{S}^\top\max(\mathbf{u}, 0) +
k\_{\mathrm{typ}}\\\mathbf{a}\_{j^\ast},

k\_{\mathrm{typ}} the sample’s median reading. Choosing among many
spectra fits part of each event’s noise, so s^2 is scaled by a choice
shrinkage c \in \[0.05, 1\]: the robust variance of \hat{k} on the
chosen spectra over that on the mean spectrum.

The prior is a two-component mixture, truncated at zero:

k \sim (1 - \pi)\\\mathcal{N}(m, \tau^2) + \pi\\\mathcal{N}(m + \delta,
\tau^2\_{\mathrm{b}}), \qquad m = \beta_0 + \beta_1 \log \mathrm{SSC},

the core fitted by median regression on residuals standardised by
\sqrt{\tau^2 + c\\s^2} (with \tau^2 set so the median standardised
squared residual is 0.4549, its value for a normal), the broad component
by EM. For each component with prior variance v, the posterior is normal
with

\omega = \frac{v}{v + c\\s^2}, \qquad \mu\_{\mathrm{p}} = m' +
\omega\\(\hat{k} - m'), \qquad \sigma\_{\mathrm{p}}^2 = \omega\\c\\s^2,

and the reported AF is the posterior mean of the part above zero, the
two components weighted by their prior weight, \mathcal{N}(\hat{k};\\
m', v + c\\s^2) and their posterior mass above zero. When c\\s^2 \ll v
the result is close to \hat{k}; when c\\s^2 \gg v it is close to the
prior.

### AF shape bend

**Learning.** On 50,000 unsaturated unstained events unmixed with
per-cell AF, each event has spectrum \mathbf{a}\_j, amount k and
leftover \mathbf{d} = \mathbf{y} - k\\\mathbf{a}\_j. The shapes
\mathbf{E} (L \times D, L \le 6, unit rows) are the library’s principal
directions, then those of the noise-scaled leftover of the top 10% AF
events with each event’s own spectrum direction removed; each is
orthogonalised against those kept, and kept only if its participation 1
/ \sum_d e_d^4 is at least 4 and every library spectrum stays at least
10^{-3} outside the span of \mathbf{E}.

Each event’s unpenalised bend \hat{\mathbf{c}} is the least-squares fit
of \mathbf{d} on its unit spectrum and \mathbf{E}, with noise variance
n_l under V(\mu). In AF percentile bins (0, 50, 80, 90, 95, 99, 100),

\sigma^2_l = \max\\\left(0,\\ \frac{\mathrm{median}(\hat{c}\_l^2 /
k^2)}{0.4549} - \mathrm{median}(n_l / k^2)\right),

interpolated in \log k. The prior variance of event i’s bend along shape
l is

T\_{il} = \left(r(k_i)\\k_i\\\sigma_l(k_i)\right)^2, \qquad r(k) =
\min\\\left(1, \max\\\left(0, \frac{\log k - \log k\_{70}}{\log
k\_{90} - \log k\_{70}}\right)\right),

k\_{70}, k\_{90} the 70th and 90th percentiles of AF in the unstained
sample.

**Per-cell AF.** For an event above k\_{70}, with \mathbf{W} =
\mathrm{diag}(1/V(\boldsymbol{\mu})) and \mathbf{Q}\_W the
\mathbf{W}-weighted projection off the fluorophore spectra, the outside
term is \mathbf{A} = \mathbf{E}\mathbf{Q}\_W\mathbf{E}^\top, \mathbf{b}
= \mathbf{E}\mathbf{Q}\_W\mathbf{d} (with two passes of Huber
down-weighting, z = 4, of detectors far from zero after the bend). The
fluorophore term uses \mathbf{g} = \mathbf{E}\mathbf{U}^\top (L \times
F, each shape’s effect on the fluorophores) and weights for fluorophores
that should read zero,

\Omega\_{ff} = \frac{\mathrm{erfc}\\\left(\max(u_f - 2\\\mathrm{sd}\_f,
0) / (\sqrt{2}\\\mathrm{sd}\_f)\right)}{\mathrm{sd}\_f^2},

\mathrm{sd}\_f^2 the fluorophore’s noise variance (through \mathbf{U}^2)
plus the spillover spread at \mathbf{u}. Under the prior \mathbf{c} \sim
\mathcal{N}(\mathbf{0}, \mathbf{T}),

\mathbf{c} = \left(\mathbf{A} +
\mathbf{g}\boldsymbol{\Omega}\mathbf{g}^\top +
\mathbf{T}^{-1}\right)^{-1}\left(\mathbf{b} +
\mathbf{g}\boldsymbol{\Omega}\mathbf{u}\right),

and fluorophore f is reported with the bend estimated without its own
term (a rank-one downdate),

x_f = u_f - \frac{\mathbf{g}\_f^\top\mathbf{c} -
\Omega\_{ff}\\u_f\\q_f}{1 - \Omega\_{ff}\\q_f}, \qquad q_f =
\mathbf{g}\_f^\top\left(\mathbf{A} +
\mathbf{g}\boldsymbol{\Omega}\mathbf{g}^\top +
\mathbf{T}^{-1}\right)^{-1}\mathbf{g}\_f .

**M2pg.** The bend is not estimated; it is integrated out of the
detector covariance, \mathbf{V} + \mathbf{E}^\top\mathbf{T}\mathbf{E},
and the weighted fit uses its inverse through the Woodbury identity (see
the [Noise
Modelling](https://drcytometer.github.io/AutoSpectral/articles/18_Weighted_Least_Squares.md)
page).

### References

- Ferrer-Font L, Small SJ, Lewer B, Pilkington KR, Johnston LK, Park LM,
  Lannigan J, Jaimes MC, Price KM (2021). Panel optimization for
  high-dimensional immunophenotyping assays using full-spectrum flow
  cytometry. *Curr Protoc* 1(9):e222.
  [doi:10.1002/cpz1.222](https://doi.org/10.1002/cpz1.222)
- Jameson VJ, Luke T, Yan Y, Hind A, Evrard M, Man K, Mackay LK, Kallies
  A, Villadangos JA, McWilliam HEG, Perez-Gonzalez A (2022). Unlocking
  autofluorescence in the era of full spectrum analysis: Implications
  for immunophenotype discovery projects. *Cytometry A* 101(11):922-941.
  [doi:10.1002/cyto.a.24555](https://doi.org/10.1002/cyto.a.24555)
- Kharraz Y, Lukesova V, Serrano AL, Davison A, Munoz-Canoves P (2022).
  Full spectrum cytometry improves the resolution of highly
  autofluorescent biological samples: Identification of myeloid cells in
  regenerating skeletal muscles. *Cytometry A* 101(10):862-876.
  [doi:10.1002/cyto.a.24568](https://doi.org/10.1002/cyto.a.24568)
- Kohonen T (1995). *Self-organizing maps*. Springer.
- Niewold P, Ashhurst TM, Smith AL, King NJC (2020). Evaluating spectral
  cytometry for immune profiling in viral disease. *Cytometry A*
  97(11):1165-1179.
  [doi:10.1002/cyto.a.24211](https://doi.org/10.1002/cyto.a.24211)
- Pilkington KR (2024). Autofluorescence: From burden to benefit.
  *Cytometry A* 105(8):563-567.
  [doi:10.1002/cyto.a.24885](https://doi.org/10.1002/cyto.a.24885)
- Roet JEG, Mikula AM, de Kok M, Chadick CH, Garcia Vallejo JJ, Roest
  HP, van der Laan LJW, de Winde CM, Mebius RE (2024). Unbiased method
  for spectral analysis of cells with great diversity of
  autofluorescence spectra. *Cytometry A* 105(8):595-606.
  [doi:10.1002/cyto.a.24856](https://doi.org/10.1002/cyto.a.24856)
- Van Gassen S, Callebaut B, Van Helden MJ, Lambrecht BN, Demeester P,
  Dhaene T, Saeys Y (2015). FlowSOM: Using self-organizing maps for
  visualization and interpretation of cytometry data. *Cytometry A*
  87(7):636-645.
  [doi:10.1002/cyto.a.22625](https://doi.org/10.1002/cyto.a.22625)
- Wanner N, Barnhart J, Apostolakis N, Zlojutro V, Asosingh K (2022).
  Using the Autofluorescence Finder on the Sony ID7000 Spectral Cell
  Analyzer to identify and unmix multiple highly autofluorescent murine
  lung populations. *Front Bioeng Biotechnol* 10:827987.
  [doi:10.3389/fbioe.2022.827987](https://doi.org/10.3389/fbioe.2022.827987)
