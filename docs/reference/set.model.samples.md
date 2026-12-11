# Set the Per-Sample Table of an AutoSpectral Model

Checks a per-sample table (see
[`define.sample.table()`](https://drcytometer.github.io/AutoSpectral/reference/define.sample.table.md))
and stores it in the model: each file's AF profile must be one the model
holds, several of them separated by `";"` (combined into one AF library,
as for a sample with lymphocytes and monocytes), `"auto"`, or `NA` (no
AF), and its particle type `"cells"` or `"beads"`.

## Usage

``` r
set.model.samples(model, samples)
```

## Arguments

- model:

  An `autospectral.model`.

- samples:

  Data frame with columns `file`, `particle`, `af.profile` and
  optionally `correction.group`.

## Value

The model with `samples` set.
