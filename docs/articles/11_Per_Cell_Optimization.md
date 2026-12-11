# 11 Spectral Variation: Variant Terms

Unmixing assumes each dye has one spectrum. It does not, quite. A vial
of PE-Cy7 holds molecules with different amounts of tandem breakdown, so
some cells carry more PE-like light than others. A Brilliant Ultraviolet
polymer such as BUV661 is excited a little by the red laser, and how
much varies from cell to cell. Conjugation and the cell’s own
environment add more variation. In a cell that is bright for such a dye,
the part of its light that differs from the reference spectrum has to go
somewhere, and unmixing credits it to whichever other fluorophores it
resembles. The negatives of those fluorophores widen beside the dye, and
the widening grows with the dye’s brightness.

This is one source of spillover spread, alongside photon noise. Photon
noise is handled by the noise model (see the [Noise
Modelling](https://drcytometer.github.io/AutoSpectral/articles/18_Weighted_Least_Squares.md)
page). This page is about the other part: the dye’s spectrum itself
varying.

Here is what that variation looks like for BUV661 (anti-mouse CD19) and
PE-Vio770 (anti-ACSA-2, essentially PE-Cy7). The dark trace is the
reference spectrum, the shaded band the range of spectra found among the
brightest cells of the control:

![BUV661 variability](figures/BUV661_variants.jpg)

BUV661 variability

BUV661 varies mainly in the red-laser detectors R1 and R2: direct
excitation of its acceptor by the red laser.

In 2.0, the same information is shown as the dye’s learnt variant term
(see below). Here is BUV661 again, from a different, 47-colour panel:
the spectrum above, and below, for each detector, the noise the noise
model predicts (yellow) and the spread the learnt term allows (red),
both at the brightness of the 99th percentile of the dye’s positive
cells (87,800), as a fraction of the spectrum’s peak. Detector noise
there is about 0.5% of the peak everywhere. The term allows several
times more: up to 8% of the peak in the violet-laser detectors V4 to
V10, 3 to 5% in the blue-laser detectors B2 to B6 and the red-laser
detectors R1 to R3, and very little in the UV detectors where BUV661 is
brightest.

Most of the violet part is not BUV661 at all. The violet detectors are
where cellular AF varies most, and the cells bright for BUV661 bring
their AF variation with them. A term is learnt from the cells of the
control, so it describes how the light of a dye-bright cell varies, AF
included, not the dye in isolation. For unmixing that is what matters:
the variation is allowed for in exactly the cells that carry it.

![BUV661: detector noise and learnt variant term, 7C
panel](figures/Variants/BUV661_variant_term_7C.png)

BUV661: detector noise and learnt variant term, 7C panel

![PE-Vio770 variation](figures/PE-Vio770_variants.jpg)

PE-Vio770 variation

PE-Vio770 varies around YG1, where the PE donor emits: tandem breakdown,
a range of species in the vial.

## From picking variants to variant terms

AutoSpectral 1.x dealt with this by **picking**: it built a set of
variant spectra for each dye from the control and, for each cell, chose
the variants that best explained that cell. That is still available in
the `joint` and `legacy` pipelines (see the [Legacy
pipelines](https://drcytometer.github.io/AutoSpectral/articles/Legacy_Pipelines.html)
page).

Version 2.0 does it differently. For each dye, it **learns how the
spectrum varies** from the dye’s single-stained control: in which
directions, and by how much at a given brightness. This description is
the dye’s **variant term**. When a sample is unmixed with the terms, no
variant is picked and no spectrum is changed. Instead, the
noise-weighted fit (M2pg) is told that, in a cell bright for the dye,
the dye’s spectrum may differ along the term’s directions by an amount
that grows with the cell’s brightness, and it gives less weight to
whatever part of the cell’s light such a difference could explain.

The effect is that the dye’s own variability is no longer taken as
evidence for other fluorophores. It is the same idea as the AF shape
bend (see the [Per-Cell
Autofluorescence](https://drcytometer.github.io/AutoSpectral/articles/10_Single_Cell_AutoFluorescence.md)
page), applied to dyes rather than AF: describe how a spectrum is
allowed to vary, then let the weighting absorb it.

Picking variants per cell is a discrete choice for every cell and every
dye, which is slow and can make discontinuities between cells that pick
different variants. The terms are continuous and add one weighting pass.

## How the terms are learnt

[`learn.variant.terms()`](https://drcytometer.github.io/AutoSpectral/reference/learn.variant.terms.md)
reads each fluorophore’s single-stained control (the whole file, without
saturated events, up to 40,000 events) together with its universal
negative. In cell controls, the AF of the cells is accounted for with
the mean AF of the noise model’s unstained cell sample; that AF profile
is extracted on the way if the model does not hold it yet.

**Cell controls.** The positive cells (above the 99.5th percentile of
the negatives) are split into 6 brightness bins. In each bin, the
covariance of the cells’ spectra around the reference is measured, with
the detector noise the noise model predicts taken off. Variation that
belongs to the dye grows with the dye’s brightness squared; variation
that does not (the cells’ own AF differences, a mismatch with the
negatives) stays the same in every bin. A straight line through the bins
against brightness squared separates the two: its slope is the dye’s own
variation, its intercept the rest, which is dropped.

**Bead controls.** Beads have one brightness, so the dye’s variation is
the excess of the positive beads’ covariance over the negative beads’,
divided by their brightness squared. When there are 3 or more bead
controls, the variation all of them share is removed first: it belongs
to the beads, not to any dye.

**Only what replicates.** The events are split into two halves. The
directions of variation are found in the first half and measured in the
second. A direction counts only if its size in the second half is at
least half its size in the first, stands out from the noise among all
directions (more than 5 times their robust spread), and matters at the
control’s own brightness. Of those, the 3 that carry the most variance
into other fluorophores become the term’s shapes.

**Only what matters.** A term is kept when, at the 99th percentile of
the dye’s positive cells, it would add at least 5 times the negatives’
variance to the fluorophore it affects most (`rho.q99` of 5 or more).
Dyes below that get no term; they are listed with the reason.

For every dye, whether or not it keeps a term, `var.angle` reports the
size of its variation beyond detector noise as an angle in degrees
between the reference spectrum and a typical cell’s spectrum at unit
brightness, using only the part of the variation that is not along the
reference itself. It does not depend on the other dyes in the panel. For
a cell control it also includes the AF variation that comes with the
dye-bright cells, which weighs most for dim dyes, so compare it between
controls made on the same kind of cells.

## Using the terms

The terms are learnt by default but not used: `variants = TRUE` in
[`prepare.unmixing()`](https://drcytometer.github.io/AutoSpectral/reference/prepare.unmixing.md)
and
[`run.autospectral()`](https://drcytometer.github.io/AutoSpectral/reference/run.autospectral.md)
learns them, and `use.variants = TRUE` in
[`unmix.fcs()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.fcs.md),
[`unmix.folder()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.folder.md)
and
[`run.autospectral()`](https://drcytometer.github.io/AutoSpectral/reference/run.autospectral.md)
uses them. In the app, “Learn spectral variant terms” is ticked on the
Run page and “Use the variant terms when unmixing” is not. With
`use.variants = TRUE`, a file is unmixed with the terms when the model
holds current terms and the file’s AF is fixed before the fluorophores
are fitted; otherwise (no terms learnt, or data clamped at zero, as on
the Attune Xenith and Bigfoot) it is unmixed without them, without a
warning.

When used, M2pg runs a second pass. Each event that is bright for a dye
with a term (above the dye’s positivity threshold) gets that term’s
allowance, scaled by the event’s first-pass abundance of the dye. The
allowance is brought in gradually: from nothing where the term would add
a tenth of the negatives’ variance, to its full size where it would add
as much as the negatives’ variance. Dim events are unmixed as without
terms.

The terms act only where each event’s AF is fixed before the
fluorophores are fitted, which is the case with the noise-aware AF
amount (the default) and for samples without AF (beads).

Using the terms narrows the negatives beside some dyes with strong
variation, but because the fit gives less weight to the directions a
term describes, fluorophores whose spectra lie along those directions
lose precision in cells bright for the dye, and their negatives widen.
How these balance depends on the panel and the sample. We measured it in
six samples from three panels: a stained buffy coat from a 40-colour
ID7000 panel, spleen, lung and liver from a 47-colour Aurora panel, and
spleen and liver from a second Aurora panel. Over the dye pairs in each
sample where one dye at least doubles the spread of another’s negatives,
the median change in that spread with the terms ranged from 5% narrower
(spleen, second Aurora panel) to 8% wider (liver, 47-colour panel), and
was 4% wider in the buffy coat. In five of the six samples some pairs
narrowed to less than half, and in all six some widened more than
twofold, most of all between dyes with similar spectra (KIRAVIA Blue 520
into BB515 in lung, 7.5-fold). This is why the terms are off by default.
Compare a run with `use.variants = TRUE` on your own panel, looking at
the pairs that matter to you, before using them.

![Variant terms off and on, bright
dyes](figures/Variant_terms/variant_terms_bright.jpg)

Variant terms off and on, bright dyes

Two pairs of bright dyes in spleen stained with a 47-colour Aurora
panel, unmixed with the variant terms off (left) and on (right). In the
cells in the top 2% for BB515 that are negative for BV605, the spread of
BV605 narrows from 3,064 to 1,226; in those bright for SBV515, the
spread of BV650 narrows from 2,361 to 875 (robust SD; lower is better).
Elsewhere in the same panel, between dyes with similar spectra, the
terms can widen the negatives instead (see above).

## Reviewing the terms

The app’s Review page shows the terms of a run: a table with one row per
dye (`events`, `shapes`, `rho.q99`, `var.angle`, whether it kept a term
and why not), and for each fluorophore its reference spectrum with the
detector noise and the learnt term’s spread at the dye’s brightness, in
the same layout as
[`spectral.mismatch.plot()`](https://drcytometer.github.io/AutoSpectral/reference/spectral.mismatch.plot.md).

From R:

``` r

model <- readRDS( "AutoSpectral_run/autospectral_model.rds" )
terms <- model$variant.terms
terms$dyes[ , c( "fluorophore", "particle", "shapes", "rho.q99", "var.angle", "term", "reason" ) ]
```

On beads, a large `var.angle` on a tandem is a hint of breakdown in the
control or the vial; on cells, check first whether the variation sits
where AF does. A large one on a polymer dye usually reflects direct
excitation of its acceptor by a second laser.

## Running it

With the app or
[`run.autospectral()`](https://drcytometer.github.io/AutoSpectral/reference/run.autospectral.md)
the terms are learnt and used as part of the run. With your own model:

``` r

model <- set.model.variant.terms( model, control.dir = "./SSC",
                                  control.def.file = "fcs_control_file.csv",
                                  asp = asp )

unmix.folder( fcs.dir = "./Fully stained", asp = asp, model = model,
              pipeline = "noise" )
```

Stored terms stay in use while the noise model, the AF row they were
learnt with and the control file are unchanged. If one of those changes,
the model stops using them, with a warning, until
[`set.model.variant.terms()`](https://drcytometer.github.io/AutoSpectral/reference/set.model.variant.terms.md)
is run again.

## Limits of this version

- Each control, negative and unstained sample is read whole, not inside
  a scatter gate.
- Terms are learnt against the base spectra; a sample unmixed with
  corrected spectra uses them unchanged.
- A bead-learnt term is applied to cell samples with the thresholds and
  negatives of the noise model’s unstained cell sample.
- Positive and negative beads within one control are not separated; the
  positives are those above the negatives’ 99.5th percentile.
- Viability dyes are treated like any other dye.

## Mathematical formulation

### Notation

| Symbol | Meaning |
|----|----|
| \mathbf{s}\_f | Reference spectrum of dye f, length D |
| a | An event’s abundance of dye f |
| \boldsymbol{\delta} | Deviation of the event’s dye spectrum from \mathbf{s}\_f |
| \mathbf{C}\_f | Covariance of the dye’s spectrum per unit abundance squared, D \times D |
| \mathbf{P} | Least-squares unmixing of the control’s design (spectra, and the mean AF row for cells) |
| \tau^2_g | Variance of fluorophore g in the negatives |
| V(\boldsymbol{\mu}) | Detector noise model at signal \boldsymbol{\mu} |

### The model

An event bright for dye f carries a\\(\mathbf{s}\_f +
\boldsymbol{\delta}) in place of a\\\mathbf{s}\_f, with

\mathrm{E}\[\boldsymbol{\delta}\] = \mathbf{0}, \qquad
\mathrm{Cov}(a\\\boldsymbol{\delta}) = a^2\\\mathbf{C}\_f .

So the spectral variation adds a covariance that grows with a^2, on top
of the detector noise \mathrm{diag}\\V(\boldsymbol{\mu}), which grows
with a.

### Estimating \mathbf{C}\_f

**Cell controls.** In 6 quantile bins b of a, with the reference and its
linear trend in a removed, the 0.1% most extreme events trimmed and the
predicted noise taken off,

\widehat{\mathrm{Cov}}\_b - \overline{\mathrm{diag}\\V}\_b =
\mathbf{B} + \overline{a^2}\_b\\\mathbf{C}\_f + \text{error},

fitted element-wise across bins; \mathbf{B} (AF differences, negative
mismatch) does not grow with the dye and is discarded.

**Bead controls.** \mathbf{C}\_f = \left(\widehat{\mathrm{Cov}}\_{+} -
\widehat{\mathrm{Cov}}\_{-} - \Delta\overline{\mathrm{diag}\\V}\right) /
\overline{a^2}\_{+}. With three or more bead controls, their
element-wise median is subtracted first.

### Replication and selection

Split the events into halves h = 1, 2. Eigenvectors \mathbf{e}\_i
(eigenvalues \lambda_i) of \mathbf{C}^{(1)}\_f are sized in the second
half, \eta_i = \mathbf{e}\_i^\top\mathbf{C}^{(2)}\_f\mathbf{e}\_i.
Direction i counts when

\lambda_i \> 0, \qquad \eta_i \ge 0.5\\\lambda_i, \qquad \eta_i \> 5
\times 1.4826\\\mathrm{MAD}(\boldsymbol{\eta}),

and its ramp starts below the control’s mean a^2 (below). Of these, up
to 3 with the largest carried variance \eta_i \sum\_{g \ne f}
(\mathbf{P}\_g\mathbf{e}\_i)^2 form the shapes \mathbf{E}\_f (L \times
D) with sizes \boldsymbol{\eta}\_f, so \mathbf{C}\_f \approx
\mathbf{E}\_f^\top\mathrm{diag}(\boldsymbol{\eta}\_f)\\\mathbf{E}\_f.

The variance the term adds to fluorophore g at abundance a is
a^2\\\ell_g, with \ell_g =
\left\[\mathbf{P}\\\mathbf{E}\_f^\top\mathrm{diag}(\boldsymbol{\eta}\_f)\\\mathbf{E}\_f\\\mathbf{P}^\top\right\]\_{gg}.
The abundances at which it adds 0.1 and 1 times the negatives’ variance
to the fluorophore it reaches most are

a\_{\mathrm{from}} = \sqrt{0.1}\\a_1, \qquad a\_{\mathrm{full}} = a_1,
\qquad a_1 = \min\_{g \ne f} \sqrt{\tau^2_g / \ell_g},

and the term is kept when

\rho\_{q99} = \left(\frac{a\_{q99}}{a_1}\right)^2 \ge 5,

a\_{q99} the 99th percentile of the dye’s positives.

The spectral angle reported for every dye is

\theta_f =
\arctan\frac{\sqrt{\mathrm{tr}\left(\mathbf{Q}\\\bar{\mathbf{C}}\_f\\\mathbf{Q}\right)}}{\lVert\mathbf{s}\_f\rVert},
\qquad \mathbf{Q} = \mathbf{I} -
\frac{\mathbf{s}\_f\mathbf{s}\_f^\top}{\lVert\mathbf{s}\_f\rVert^2},

\bar{\mathbf{C}}\_f the mean of the two halves’ estimates; 0 when
\mathrm{tr}(\mathbf{Q}\bar{\mathbf{C}}\_f\mathbf{Q}) \le 0.

### Use in M2pg

After the first pass gives abundances \hat{x}\_f, each event gets, for
every dye with a term and \hat{x}\_f above its threshold, a prior
variance along its shapes

\mathbf{T}\_f =
\left(r_f(\hat{x}\_f)\\\hat{x}\_f\right)^2\mathrm{diag}(\boldsymbol{\eta}\_f),
\qquad r_f(x) = \min\\\left(1, \max\\\left(0, \frac{\log x - \log
a\_{\mathrm{from}}}{\log a\_{\mathrm{full}} - \log
a\_{\mathrm{from}}}\right)\right).

The shapes of all such dyes are stacked under the AF shape bend’s,
\mathbf{E} = \[\mathbf{E}\_{\mathrm{AF}};\\ \mathbf{E}\_{f_1};\\
\dots\], \mathbf{T} = \mathrm{blockdiag}(\mathbf{T}\_{\mathrm{AF}},
\mathbf{T}\_{f_1}, \dots), and integrated out of the detector
covariance,

\mathbf{V}\_{\mathrm{eff}} = \mathrm{diag}\\V(\boldsymbol{\mu}) +
\mathbf{E}^\top\mathbf{T}\mathbf{E}.

The second pass solves the penalised weighted fit with \mathbf{W} =
\mathbf{V}\_{\mathrm{eff}}^{-1}, computed by the Woodbury identity,

\mathbf{V}\_{\mathrm{eff}}^{-1} = \mathbf{V}^{-1} -
\mathbf{V}^{-1}\mathbf{E}^\top\left(\mathbf{T}^{-1} +
\mathbf{E}\mathbf{V}^{-1}\mathbf{E}^\top\right)^{-1}\mathbf{E}\mathbf{V}^{-1},

so only an L \times L system per event is added. Directions along
\mathbf{E} count less in the fit in proportion to how much the allowed
variation exceeds the detector noise there; see the [Noise
Modelling](https://drcytometer.github.io/AutoSpectral/articles/18_Weighted_Least_Squares.md)
page for the rest of M2pg.

### References

- Kmet R, Novo D (2025). Reducing spreading: removing the impact of
  irrelevant dyes improves unmixed flow cytometry data. *Cytometry A*.
  [doi:10.1002/cyto.a.24957](https://doi.org/10.1002/cyto.a.24957)
- Mage PL, Konecny AJ, Mair F (2026). Measurement and prediction of
  unmixing-dependent spreading due to collinearity in spectral flow
  cytometry. *Cytometry A* 109(6):436-455.
  [doi:10.1002/cyto.a.70044](https://doi.org/10.1002/cyto.a.70044)
- Novo D (2022). A comparison of spectral unmixing to conventional
  compensation for the calculation of fluorochrome abundances from flow
  cytometric data. *Cytometry A* 101(11):885-891.
  [doi:10.1002/cyto.a.24669](https://doi.org/10.1002/cyto.a.24669)
- Roederer M (2016). Distributions of autofluorescence after
  compensation: Be panglossian, fret not. *Cytometry A* 89(4):398-402.
  [doi:10.1002/cyto.a.22820](https://doi.org/10.1002/cyto.a.22820)
