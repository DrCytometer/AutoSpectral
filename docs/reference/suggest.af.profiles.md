# Suggest AF Profiles for Samples From Their Scatter

Suggests which AF profile each sample should be unmixed with, by
matching the sample's forward and side scatter to the scatter of the
unstained samples the AF profiles were extracted from. Cells of a tissue
have a typical size and granularity, so a sample whose FSC/SSC looks
like the unstained spleen sample is likely to have spleen-like
autofluorescence.

How it works: the scatter of each unstained reference (log FSC against
log SSC) is described by a mixture of up to six two-dimensional normal
distributions, the number chosen by BIC (the Bayesian information
criterion, which rewards fit and penalises extra components). For each
sample, the likelihood of its events under each reference description is
computed, and the reference that explains them best is suggested. With
`max.references` above 1, a mixture of up to that many references is
also tried, and kept only when each reference explains at least
`min.weight` of the events and the BIC improves.

The suggestion is a starting point to review, not a decision: samples
whose scatter falls largely outside every reference (`outside` at 5% or
more) are flagged with `poor.fit`. Bead samples should not be passed.

## Usage

``` r
suggest.af.profiles(
  samples,
  references,
  asp,
  max.references = 1L,
  min.weight = 0.3,
  max.events = 20000L,
  seed = 0L,
  progress = NULL
)
```

## Arguments

- samples:

  Character, the sample FCS files to suggest profiles for.

- references:

  Named character vector: the unstained FCS file each AF profile was
  extracted from, named by profile. Profiles sharing a file share a
  reference.

- asp:

  The AutoSpectral parameter list, for the scatter channels and their
  ceilings.

- max.references:

  Integer, the most references (AF profiles) a sample may be given.
  Default `1`: AutoSpectral unmixes a sample with one AF profile.

- min.weight:

  Numeric, the smallest share of a sample's events a second or third
  reference must explain. Default `0.30`.

- max.events:

  Integer, events read per file (a seeded random subsample). Default
  `20000`.

- seed:

  Integer, seed for the subsample and the mixture fits. Default `0`.

- progress:

  Optional function taking a status text, called as each file is read.

## Value

A list:

- `suggestions`: data frame with one row per sample scored: `file`,
  `af.profile` (the suggested profile; the first one when the chosen
  reference holds several), `af.profiles` (every profile of the chosen
  references, separated by ";"), `references`, `weights`, `n.events`,
  `delta.bic` (BIC of the best single reference minus that of the
  choice; 0 when one reference is chosen), `outside` (share of events
  outside every chosen reference) and `poor.fit`.

- `skipped`: named character, reason per sample not scored.

- `unused.references`: named character, reason per reference file not
  used.

## See also

[`define.sample.table()`](https://drcytometer.github.io/AutoSpectral/reference/define.sample.table.md),
[`set.model.samples()`](https://drcytometer.github.io/AutoSpectral/reference/set.model.samples.md)
