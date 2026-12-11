# Rank Replacement Fluorophores by Condition Number

Removes `remove` from `panel.fluors` and tries every combination of the
same number of fluorophores from `candidates`, returning the
combinations that give the lowest condition number
([`calculate.condition.number()`](https://drcytometer.github.io/AutoSpectral/reference/calculate.condition.number.md)).

## Usage

``` r
suggest.panel.swaps(
  spectra.pool,
  panel.fluors,
  remove,
  candidates = NULL,
  avoid = NULL,
  extra = NULL,
  n.top = 10
)
```

## Arguments

- spectra.pool:

  Matrix of available spectra (fluorophores x detectors).

- panel.fluors:

  Character vector, the current panel (row names of `spectra.pool`).

- remove:

  Character vector of fluorophores to take out.

- candidates:

  Fluorophores that may be added. Default `NULL`: every fluorophore in
  `spectra.pool` that is not in the panel, not in `avoid` and not
  `"AF"`.

- avoid:

  Fluorophores never added (e.g. a group of mutually collinear dyes).

- extra:

  Optional matrix of extra rows included in every matrix (e.g. an
  autofluorescence spectrum).

- n.top:

  Number of combinations returned. Default `10`.

## Value

A data frame with columns `Remove`, `Add` and `Condition.number`, best
first. Attribute `"original"`: the condition number of the unchanged
panel (with `extra`).
