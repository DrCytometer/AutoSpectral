# Fit or Refresh the AF Priors Held in a Model

Makes sure the model holds a current AF prior (see
[`fit.af.prior()`](https://drcytometer.github.io/AutoSpectral/reference/fit.af.prior.md))
for each file, fitting the ones that are missing or no longer match what
they were fitted from (the file, its AF profile and envelope, the
spillover spread or the noise model changed). Priors are held in the
model's `af.priors` part, keyed by file name.

A file with too few usable events (for example a small sample, or one
that is mostly saturated) takes the prior of the unstained sample its AF
profile was extracted from, fitted with the same AF profile, as
Honeychrome does. That needs the unstained file's path, which
[`get.af.spectra()`](https://drcytometer.github.io/AutoSpectral/reference/get.af.spectra.md)
and
[`add.af.envelope()`](https://drcytometer.github.io/AutoSpectral/reference/add.af.envelope.md)
store with the envelope. Without either, the file has no prior and its
AF abundance is clamped.

## Usage

``` r
set.model.af.priors(
  model,
  asp,
  files = NULL,
  af.profile = NULL,
  refit = FALSE,
  verbose = TRUE
)
```

## Arguments

- model:

  An `autospectral.model` with AF profiles, spillover spread and noise
  model.

- asp:

  The AutoSpectral parameter list.

- files:

  Character, FCS file paths. Default: every cell file in the model's
  sample table with a named AF profile (files set to `"auto"` are
  skipped until their profile is chosen; bead files and files without AF
  have no prior).

- af.profile:

  Character, the AF profile for `files` not listed in the sample table.
  Default: the model's only profile.

- refit:

  Logical, fit every prior again. Default `FALSE`.

- verbose:

  Logical. Default `TRUE`.

## Value

The model with its `af.priors` part updated. Each entry is named by the
file it is used for; an entry taken from the unstained sample keeps that
sample in its `source`.

## See also

[`fit.af.prior()`](https://drcytometer.github.io/AutoSpectral/reference/fit.af.prior.md),
[`define.sample.table()`](https://drcytometer.github.io/AutoSpectral/reference/define.sample.table.md)
