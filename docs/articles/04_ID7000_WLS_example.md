# 04 ID7000 Example

The Sony ID7000 has up to 147 detectors and a very low noise floor,
which makes it a natural fit for noise-weighted unmixing. In
AutoSpectral 1.x, the recommendation for the ID7000 was weighted least
squares (WLS). In 2.0, the noise pipeline replaces it: it measures how
noisy each of the 147 detectors actually is, rather than assuming, and
adds per-cell autofluorescence (AF) on top.

This example is a 40-colour panel on human blood (buffy coat) acquired
on a 5-laser ID7000 at KU Leuven, with single-stained controls on cells.
The data are on Mendeley Data: [AutoSpectral: 40-colour ID7000
dataset](https://data.mendeley.com/datasets/2kvc98hc65/2). It follows
the [Scripted
Workflow](https://drcytometer.github.io/AutoSpectral/articles/01_Automated_Spectral_Workflow.md);
look there for what each step does.

``` r

library( AutoSpectral )
asp <- get.autospectral.param( cytometer = "id7000", figures = TRUE )

control.dir <- "./Raw/Cell controls"
sample.dir  <- "./Raw/Samples"
```

## The control file

``` r

create.control.file( control.dir, asp )
control.file <- "fcs_control_file.csv"
check.control.file( control.dir, control.file, asp )
```

For this panel, the draft control file is complete as created: all 40
fluorophores are matched from the file names, each gets its peak channel
on the ID7000 (`355CH1-A` for BUV395 through `637CH32-A` for APC-Fire
810), the unstained cells (`A01 Unstained cells Raw.fcs`) become the
`AF` row and every control’s universal negative, and the Zombie NIR
control is recognised as a viability dye. The only warnings are for the
empty `marker` column. Markers are optional: without them, the unmixed
parameters are named by fluorophore only.

## Running it

With only one unstained sample, there is one AF profile, and every
sample uses it, so no `af.assignment` is needed:

``` r

run.autospectral(
  control.dir      = control.dir,
  control.def.file = control.file,
  fcs.dir          = sample.dir,
  asp              = asp,
  output.dir       = "AutoSpectral_run"
)
```

The run took 6.6 minutes on a MacBook Air with AutoSpectralRcpp. Most of
that is preparation, done once per set of controls; unmixing the three
samples (4.6 million events) took 35 seconds.

| Stage                                 | Seconds |
|---------------------------------------|---------|
| `spectra`                             | 89.3    |
| `af.profile: A01 Unstained cells Raw` | 10.3    |
| `spread`                              | 35.7    |
| `noise.model`                         | 71.0    |
| `variant.terms`                       | 27.5    |
| `settled.spread`                      | 124.8   |
| `af.bend`                             | 2.8     |
| `unmix`                               | 35.1    |

The unmixed files are named with the method in place of the ID7000’s
`Raw`: `H12 IC-083 Raw.fcs` becomes `H12 IC-083 AutoSpectral.fcs`.

## What the run tells you

The run keeps every step’s warnings in its stage table
(`read.run.status( "AutoSpectral_run" )$stages`, or the Review page of
the app). For this panel they are worth reading.

**Spectra against the library.** The ID7000 can be set up with almost
any voltages, so its spectra vary between machines more than on other
instruments, and AutoSpectral’s library spectra are a looser guide. Six
fluorophores fell below the cosine threshold against the library and
were re-run with the legacy pipeline; for three of them (BUV496,
PerCP-eFluor 710 and APC-Fire 810) the legacy spectrum was closer to the
library and was kept. APC-Fire 810 is the one to look at: its automated
spectrum had a cosine similarity of 0.003 with the library, which means
the automated extraction did not find the dye at all. Check its spectral
QC plot before trusting that channel.

**Similar spectra.** SBV515 and BV510 have a cosine similarity of 0.954.
That is two distinct dyes, not a duplicated control, but it is a pair to
watch for spread.

**Few clean events in some controls.** To fit the noise model, each
control’s spectral variation is found again on its training events,
keeping only events whose spectra are close to the reference. For seven
controls (BUV737, BV605, BV711, SBB675, PerCP-eFluor 710, PE-Fire 810
and Alexa Fluor 647) that check was relaxed to keep at least 20 events;
for BV785 and APC-Fire 810, too few events passed even then, and the
reference spectrum was used alone. These are the dim or AF-like controls
of the panel, and they affect only how that control’s leftover is
measured in the noise fit.

## The noise model on the ID7000

The noise model of this experiment:

|  |  |
|----|----|
| Noise floor (\sigma_0), median | 50 raw units (5th to 95th percentile: 20 to 112) |
| Photoelectrons per raw unit (\kappa), median | 0.026 |
| Cross-over (\sigma_0^2\kappa), median | 66 raw units |
| Flagged detectors | 0 of 147 |
| Held-out calibration in band | 96.8% (controls 96.7%) |

The cross-over of 66 raw units means that almost any real signal on this
instrument is limited by photon noise, not the floor: a detector reading
a few hundred units already carries more photon noise than electronic
noise. That is why weighting matters so much on the ID7000, and why
weights built from the noise model do better than WLS’s weights of one
over the mean signal, which ignore the floor and use one set of weights
for every cell. See [Noise
Modelling](https://drcytometer.github.io/AutoSpectral/articles/18_Weighted_Least_Squares.md).

## Compared with WLS

The same samples unmixed by WLS, as recommended for the ID7000 in 1.x:

``` r

model <- readRDS( "AutoSpectral_run/autospectral_model.rds" )
flow.control <- reload.flow.control( control.dir, control.file, asp )
unmix.folder( fcs.dir = sample.dir, spectra = model$spectra, asp = asp,
              flow.control = flow.control, method = "WLS", output.dir = "WLS_unmixed" )
```

BV510 against BV480, two violet dyes with overlapping spectra, on buffy
coat D4. WLS above, AutoSpectral below:

![WLS](figures/ID7000/Leuven_WLS_BV510_BV480.jpg)

WLS

![AutoSpectral](figures/ID7000/Leuven_AutoSpectral_BV510_BV480.jpg)

AutoSpectral

Under WLS, the BV480-positive cells spread widely into BV510 and the
BV510-positive cells into BV480, giving a broad “L”. With noise weights
and per-cell AF, both arms of the “L” are narrower, and the
BV480-negative, BV510-negative cells sit tighter at zero.

SBV570 against PE, a violet polymer dye that also emits in the
yellow-green detectors where PE peaks:

![WLS](figures/ID7000/Leuven_WLS_SBV570_PE.jpg)

WLS

![AutoSpectral](figures/ID7000/Leuven_AutoSpectral_SBV570_PE.jpg)

AutoSpectral

Under WLS, the double negatives form a broad, tilted cluster at zero,
and the SBV570-positive cells spread both up and down in PE as they get
brighter. With noise weights and per-cell AF, the double negatives are a
tight spot, and the SBV570-positive cells stay closer to zero in PE.

`method = "WLS"` remains available, along with the other 1.x methods;
see the [Legacy
pipelines](https://drcytometer.github.io/AutoSpectral/articles/Legacy_Pipelines.html)
page.
