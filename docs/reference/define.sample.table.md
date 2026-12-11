# Define the Per-Sample Table

Makes the table of per-sample choices the noise-model unmixing uses: one
row per FCS file, with the AF profile it is unmixed with, whether it
holds cells or beads, and its correction group. Edit the table (in R or
in a spreadsheet) and add it to the model with
[`set.model.samples()`](https://drcytometer.github.io/AutoSpectral/reference/set.model.samples.md).

Particle type from the file name: a file whose name (not its folders)
contains "bead" and not "cells" is `"beads"`; everything else is
`"cells"`.

AF profile: the model's only AF profile when it holds one; otherwise
`"auto"` (chosen per file by scatter matching when unmixing). Bead files
get `NA` (no AF).

## Usage

``` r
define.sample.table(
  files,
  model = NULL,
  af.profile = NULL,
  correction.group = NA_character_
)
```

## Arguments

- files:

  Character, FCS file paths, or a folder whose FCS files are listed.

- model:

  Optional `autospectral.model`, for its AF profile names.

- af.profile:

  Optional character, one AF profile name for every cell file (overrides
  the default above).

- correction.group:

  Optional character, a correction group per file (recycled). Default
  `NA` (none).

## Value

A data frame: `file`, `particle` (`"cells"` or `"beads"`), `af.profile`
(a profile name, several separated by `";"`, `"auto"`, or `NA` for no
AF) and `correction.group`.
