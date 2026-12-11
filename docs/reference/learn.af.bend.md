# Learn the AF Shape Bend of an AF Profile

Learns, on the unstained sample an AF profile was extracted from, how
the AF spectrum of high-AF cells may bend away from the profile's
spectra.
[`unmix.per.cell.af()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.per.cell.af.md)
and
[`unmix.m2pg()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.m2pg.md)
use it with the noise-aware AF abundance (`af.shape.bend = TRUE`).

In plain terms: per-cell AF gives each cell the closest AF spectrum in
the profile, scaled to the cell. In cells with a lot of AF (lung and
liver macrophages, dead cells, the high-AF tail of most tissues) the
real AF spectrum still differs a little from every profile spectrum, and
at high AF a small difference in shape leaves a large error in the
fluorophores whose spectra resemble AF (BUV395, BUV496, BV421, BV510 and
their neighbours), so their spread widens with AF. The bend lets each
high-AF cell's AF change shape along a few shapes learnt here, by about
as much as AF of that brightness varies in this sample, and no more.
Cells below the sample's 70th AF percentile are not bent at all; from
there to the 90th percentile the bend allowed grows gradually to its
full size. The AF abundance and AF Index never change.

The maths. On a seeded subsample of unsaturated events (50,000) unmixed
with the sample's noise-aware per-cell AF, each event has a variant a_j,
AF k, leftover d = y - k a_j, fluorophores u and fitted signal mu = k
a_j + max(u, 0) S; V(mu) = sigma0^2 + g mu + c mu^2 is the noise model.

- Shapes E (unit rows): the profile's principal directions (singular
  values above 1e-6 of the largest), then the principal directions of
  the noise-scaled leftover of the top 10% AF events with each event's
  own variant direction removed; each orthogonalised against those kept
  and kept only if it spreads over at least 4 detectors (1 / sum e^4)
  and leaves every variant at least 1e-3 outside the shapes' span; up to
  3 from each source.

- Bend size by AF: each event's unpenalised bend c_hat is the least
  squares fit of d on its unit variant and E, with noise variance n
  under V(mu). In AF percentile bins (0, 50, 80, 90, 95, 99, 100),
  sigma_l^2 = median(c_hat_l^2 / k^2) / 0.4549 - median(n_l / k^2),
  floored at 0.

- Threshold and full bend at the 70th and 90th percentiles of k.

## Usage

``` r
learn.af.bend(
  fcs.file,
  model,
  af.profile = NULL,
  asp,
  af.prior = NULL,
  n.events = .BEND.LEARN.EVENTS,
  seed = .BEND.LEARN.SEED,
  verbose = TRUE
)
```

## Arguments

- fcs.file:

  Path of the AF profile's unstained FCS file.

- model:

  An `autospectral.model` with the AF profile and the noise model.

- af.profile:

  Character, the AF profile, or several combined (separated by `";"`).
  Default: the model's only profile.

- asp:

  The AutoSpectral parameter list (`asp$expr.data.max`, the scatter
  parameter for SSC).

- af.prior:

  Optional `autospectral.af.prior` of `fcs.file`. Default: the model's
  stored prior for the file, fitted when missing or stale.

- n.events:

  Integer, events in the seeded subsample. Default `50000`.

- seed:

  Integer, seed of the subsample. Default `11`.

- verbose:

  Logical. Default `TRUE`.

## Value

An `autospectral.af.bend`: `shapes` (shapes x detectors), `log.k` and
`sigma2` (per AF bin), `from.k`, `full.k`, and what it was learnt from.
A bend with no shapes changes nothing.

## See also

[`set.model.af.bend()`](https://drcytometer.github.io/AutoSpectral/reference/set.model.af.bend.md),
[`unmix.per.cell.af()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.per.cell.af.md),
[`unmix.m2pg()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.m2pg.md)
