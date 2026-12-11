# Add the Negative Envelope to an Existing AF Profile

Adds the negative envelope that the `"noise"` pipeline's per-cell AF
choice needs to an AF profile extracted without one (for example a CSV
saved by AutoSpectral 1.9.x), from the unstained sample the profile was
extracted from. The AF spectra themselves, and with them the AF Index
numbering, are not changed.

In plain terms: the envelope records how wide each fluorophore's
negative is on the unstained cells once the mean AF is taken out, as a
function of how much AF a cell has, so the per-cell AF choice can tell a
channel that is only off zero because of AF and noise from one that is
stained. It is measured exactly as
[`get.af.spectra()`](https://drcytometer.github.io/AutoSpectral/reference/get.af.spectra.md)
measures it: on the unstained events left after the same contaminant
filter, from a seeded 5,000-event subsample that is stored with it.

The maths: see
[`get.af.spectra()`](https://drcytometer.github.io/AutoSpectral/reference/get.af.spectra.md),
argument `envelope`. The first row of `af.spectra` must be the mean AF
spectrum, as
[`get.af.spectra()`](https://drcytometer.github.io/AutoSpectral/reference/get.af.spectra.md)
orders the library.

## Usage

``` r
add.af.envelope(
  af.spectra,
  unstained.sample,
  spectra,
  remove.contaminants = TRUE,
  contaminant.threshold = 0.99,
  verbose = TRUE
)
```

## Arguments

- af.spectra:

  AF spectra matrix (variants x detectors), or the path of a CSV file
  saved by
  [`get.af.spectra()`](https://drcytometer.github.io/AutoSpectral/reference/get.af.spectra.md).

- unstained.sample:

  Path of the unstained FCS file the profile was extracted from.

- spectra:

  Fluorophore spectra, fluorophores x detectors.

- remove.contaminants:

  Logical, apply
  [`get.af.spectra()`](https://drcytometer.github.io/AutoSpectral/reference/get.af.spectra.md)'s
  contaminant filter before measuring. Default `TRUE`; use the setting
  the profile was extracted with.

- contaminant.threshold:

  Numeric, the filter's cosine similarity threshold. Default `0.99`.

- verbose:

  Logical. Default `TRUE`.

## Value

`af.spectra` with an `"af.envelope"` attribute and a `"built.from"`
record, ready for
[`set.model.part()`](https://drcytometer.github.io/AutoSpectral/reference/set.model.part.md).

## See also

[`get.af.spectra()`](https://drcytometer.github.io/AutoSpectral/reference/get.af.spectra.md),
[`unmix.per.cell.af()`](https://drcytometer.github.io/AutoSpectral/reference/unmix.per.cell.af.md)
