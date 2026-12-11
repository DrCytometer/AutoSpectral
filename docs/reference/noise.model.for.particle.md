# The Noise Model One Particle Type Uses

From a model of
[`estimate.noise.model.multi()`](https://drcytometer.github.io/AutoSpectral/reference/estimate.noise.model.multi.md),
the model a particle type's controls use: the reference cells' sigma0 as
the `"cells"` class and this particle type's sigma0 as the `"beads"`
class, with kappa shared. For a bead particle type the unstained cell
sample is cleared, since it lies in the reference folder.

The negatives' variances without AF (unmixed by OLS) depend on the
spectra, so they are measured again under this particle type's `spectra`
(the cells' kept as fitted when `spectra` are the fit's own): the cells'
from the kept unstained cells, the beads' from this particle type's own
kept bead negatives (none for the reference). The model is then stamped
with `spectra`, so
[`autospectral.model()`](https://drcytometer.github.io/AutoSpectral/reference/autospectral.model.md)
accepts it.

## Usage

``` r
noise.model.for.particle(noise.model, particle, spectra)
```

## Arguments

- noise.model:

  A model from
  [`estimate.noise.model.multi()`](https://drcytometer.github.io/AutoSpectral/reference/estimate.noise.model.multi.md).

- particle:

  Character, a name in `noise.model$particles`.

- spectra:

  Fluorophore spectra of this particle type's controls (fluorophores x
  detectors; an `AF` row is dropped).

## Value

A noise model with classes `"cells"` and `"beads"`.
