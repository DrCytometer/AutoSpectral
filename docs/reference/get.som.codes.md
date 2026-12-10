# Cluster Data with a Self-Organizing Map

Batch self-organizing map used as the clustering engine behind
[`get.af.spectra()`](https://drcytometer.github.io/AutoSpectral/reference/get.af.spectra.md)
and
[`get.fluor.variants()`](https://drcytometer.github.io/AutoSpectral/reference/get.fluor.variants.md).
Uses the OpenMP-accelerated trainer (`som_train_batch_cpp()`) from
AutoSpectralRcpp when available and otherwise runs the same batch
algorithm in base R, so a plain `AutoSpectral` install gives the same
codebook as one with AutoSpectralRcpp, only more slowly. Both paths
share the seeded initial codebook and radius schedule.

Each epoch assigns every event to its nearest code, then moves each code
to the mean of all events weighted by the neighbourhood kernel
`exp(-d^2 / radius^2)` between the code and each event's nearest code,
where `d` is their distance on the SOM grid.

## Usage

``` r
get.som.codes(
  data,
  som.dim,
  rlen = 10L,
  radius = NULL,
  dist = 4L,
  seed = 1337L,
  threads = 0L,
  unit.norm = FALSE
)
```

## Arguments

- data:

  Numeric matrix, training events x features. Must have colnames.

- som.dim:

  Integer, side length of the square SOM grid.

- rlen:

  Integer, number of epochs (full passes over the data). Default `10`.

- radius:

  Length-2 numeric vector, start/end neighbourhood radius. Default
  `NULL`, which derives both ends from the grid's own neighbour
  distances (67th percentile down to a small non-zero floor). The radius
  decreases linearly from the first value to the second over `rlen`
  epochs.

- dist:

  Integer 1:4, distance function (1 manhattan, 2 euclidean, 3 chebyshev,
  4 cosine). Default `4`.

- seed:

  Integer, RNG seed for the initial codebook sample. Callers should pass
  `asp$bird.seed`.

- threads:

  Integer, OpenMP threads for the accelerated path. Default `0` (all
  available cores). Ignored on the base R path, which uses whatever
  threading the linked BLAS provides for the euclidean and cosine
  distance searches.

- unit.norm:

  Logical, default `FALSE`. Scale every training row to unit L2 length
  before training. Appropriate with `dist = 4` (cosine), where the
  distortion-minimising code is the mean of unit event vectors rather
  than the mean of raw ones; without it, bright events dominate each
  node's code. Leaves cosine distances, and therefore node assignments,
  unchanged. Has no principled justification under `dist = 2` and is
  left off by default so existing callers are unaffected. Note that the
  returned codes are then on the unit-normalised scale.

## Value

A list with `codes` (matrix, SOM nodes x features), `grid`, and
`nNodes`.
