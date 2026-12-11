# Check an AutoSpectral Model

Checks that every part of an `autospectral.model` still belongs with its
spectra: the stored spectra are fingerprinted again, and each part's
`built.from` record is compared with them. Optionally checks the model
against a spectra matrix, for example the one about to be used for
unmixing.

## Usage

``` r
check.autospectral.model(
  model,
  spectra = NULL,
  parts = NULL,
  stop.on.problem = TRUE
)
```

## Arguments

- model:

  An `autospectral.model`.

- spectra:

  Optional spectra matrix the model must match.

- parts:

  Character, the parts that must be present. Default `NULL` (none
  required).

- stop.on.problem:

  Logical, stop with the steps to run again when a part is missing or
  does not match. Default `TRUE`.

## Value

Invisibly, a data frame with one row per part: `part`, `status` (`"ok"`,
`"absent"`, `"stale"`, `"unchecked"`), `step` (the step that builds it)
and `built` (when it was built, if recorded).
