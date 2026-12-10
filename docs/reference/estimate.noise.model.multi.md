# Estimate One Detector Noise Model From Several Particle Types

Fits one noise model per cytometer from single-stained controls on
several particle types acquired with the same detector settings: a
reference folder of cell controls (with its unstained cells) and any
number of bead folders. Kappa (counts per unit) is a detector property
and is shared; sigma0 is fitted per particle type, since its level
depends on the particle (e.g. SpectraComp beads about 1.2-1.4 times
cells).

Each bead folder's groups are built as
[`estimate.noise.model()`](https://drcytometer.github.io/AutoSpectral/reference/estimate.noise.model.md)
builds them for a fit from bead controls alone (its controls' positives,
its bead negatives), labelled with the folder's particle type and fitted
jointly with the reference folder's groups. Particle types in
`kappa.exclude` are kept out of the kappa fit: the model is fitted
without them, then their sigma0 and per-control c_g are fitted with
kappa held at that fit.

Use
[`noise.model.for.particle()`](https://drcytometer.github.io/AutoSpectral/reference/noise.model.for.particle.md)
to get the model one particle type's controls should use (its sigma0 as
the `"beads"` class, its spectra).

Simplifications: a bead folder that also holds unstained cells or cell
controls contributes only its bead groups; the held-out calibration of
the result covers every folder together.

## Usage

``` r
estimate.noise.model.multi(
  particles,
  asp,
  reference = "Cells",
  kappa.exclude = NULL,
  output.dir = NULL,
  save = FALSE,
  verbose = TRUE,
  ...
)
```

## Arguments

- particles:

  Named list, one entry per particle type, each a list with
  `control.dir`, `control.def.file`, `spectra` and (optional)
  `spectral.variants`, as for
  [`estimate.noise.model()`](https://drcytometer.github.io/AutoSpectral/reference/estimate.noise.model.md).
  All must have the same detectors.

- asp:

  The AutoSpectral parameter list.

- reference:

  Character, the name in `particles` of the cell folder (with unstained
  cells). Default `"Cells"`.

- kappa.exclude:

  Character vector or `NULL` (default), particle types kept out of the
  kappa fit.

- output.dir, save:

  As
  [`estimate.noise.model()`](https://drcytometer.github.io/AutoSpectral/reference/estimate.noise.model.md).
  `save` defaults to `FALSE`.

- verbose:

  Logical. Default `TRUE`.

- ...:

  Other arguments of
  [`estimate.noise.model()`](https://drcytometer.github.io/AutoSpectral/reference/estimate.noise.model.md)
  (e.g. `bead.af.rows`, `laser.split`, `per.control.quadratic`), used
  for every folder.

## Value

The noise model of
[`estimate.noise.model()`](https://drcytometer.github.io/AutoSpectral/reference/estimate.noise.model.md),
with `by.class` holding one entry per particle type (`"cells"` for the
reference, else the particle name), plus `particles` (the particle
types), `kappa.excluded` and `particle.negatives` (up to 5000 held-out
bead negatives per bead particle type).
