# Directional Concordance of Laser-Space Shifts Across Cytometers

Measures whether the laser-space shift of a fluorophore (from
[`laser.space.shift()`](https://drcytometer.github.io/AutoSpectral/reference/laser.space.shift.md))
points in the same direction on different cytometers. The statistic is
the mean pairwise cosine similarity of the cytometers' shift vectors.
Its null distribution is obtained by permuting the laser labels
independently within each cytometer. P = (1 + number of permutations
with a mean cosine at least the observed value) / (1 + `n.perm`), so the
smallest attainable P is 1 / (1 + `n.perm`).

## Usage

``` r
laser.shift.concordance(shift.matrix, n.perm = 10000, seed = 42)
```

## Arguments

- shift.matrix:

  Numeric matrix, cytometers (rows, named) by lasers (columns).

- n.perm:

  Number of random permutations. Default `10000`.

- seed:

  Random seed, set with
  [`set.seed()`](https://rdrr.io/r/base/Random.html) before permuting.
  Default `42`.

## Value

A list with `pairwise` (cosine matrix), `mean.cosine`, `p.value`,
`n.perm`, `leave.one.out` (cosine of each cytometer's shift with the
mean shift of the others) and `null` (the permutation distribution).

## See also

[`laser.space.shift()`](https://drcytometer.github.io/AutoSpectral/reference/laser.space.shift.md)
