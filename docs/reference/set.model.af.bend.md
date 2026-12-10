# Learn and Store the AF Shape Bends of a Model

Learns the AF shape bend of each AF profile in the model (or of the one
named) on the unstained sample its envelope records, with that sample's
AF prior, and stores them in the model's `af.bend` part, keyed by
profile. A stored bend is kept while its profile, the unstained file,
the spread and the noise model are unchanged. See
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

  Optional character, the profiles to learn. Default: all.

- refit:

  Logical, learn every bend again. Default `FALSE`.

- verbose:

  Logical. Default `TRUE`.

## Value

The model with its `af.bend` part updated.

## See also

[`learn.af.bend()`](https://drcytometer.github.io/AutoSpectral/reference/learn.af.bend.md)
