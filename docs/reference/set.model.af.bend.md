# Learn and Store the AF Shape Bends of a Model

Learns the AF shape bend of each AF profile in the model (or of the ones
named) on the unstained sample its envelope records, with that sample's
AF prior, and stores them in the model's `af.bend` part, keyed by
profile. A combination of profiles that a sample of the model's sample
table is given (separated by `";"`) has a bend of its own, learnt with
the combined library on the unstained sample of the first of its
profiles that records one, as Honeychrome does. A stored bend is kept
while its profile, the unstained file, the spread and the noise model
are unchanged. See
[`learn.af.bend()`](https://drcytometer.github.io/AutoSpectral/reference/learn.af.bend.md).

## Usage

``` r
set.model.af.bend(model, asp, af.profile = NULL, refit = FALSE, verbose = TRUE)
```

## Arguments

- model:

  An `autospectral.model`.

- asp:

  The AutoSpectral parameter list.

- af.profile:

  Optional character, the profiles (or combinations, separated by `";"`)
  to learn. Default: every profile and every combination in the sample
  table.

- refit:

  Logical, learn every bend again. Default `FALSE`.

- verbose:

  Logical. Default `TRUE`.

## Value

The model with its `af.bend` part updated.

## See also

[`learn.af.bend()`](https://drcytometer.github.io/AutoSpectral/reference/learn.af.bend.md)
