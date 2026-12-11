# Tick or Untick a Corrected Row

Sets whether a corrected fluorophore of a correction group is used when
the group's files are unmixed. An inactive row keeps its base spectrum.

## Usage

``` r
set.correction.active(model, group, fluorophore, active = TRUE)
```

## Arguments

- model:

  An `autospectral.model` holding corrections.

- group:

  Character, the correction group.

- fluorophore:

  Character, one or more corrected fluorophores.

- active:

  Logical. Default `TRUE`.

## Value

The model.
