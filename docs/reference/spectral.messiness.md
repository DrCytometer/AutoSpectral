# Spectral Messiness of a Fluorophore

Scores how evenly a spectrum's signal is spread across the detectors,
from \\1/n\\ (all signal in one detector) to 1 (equal signal in every
detector), where \\n\\ is the number of detectors. Negative values
(background-subtracted noise) are set to 0 first.

Treating the spectrum as a distribution over detectors, \\p_i = x_i /
\sum_j x_j\\, both scores are Hill numbers (the "effective number" of
detectors; Hill, 1973) divided by \\n\\:

- PR:

  \\(\sum x)^2 / (n \sum x^2) = (1 / \sum p_i^2) / n\\: the Hill number
  of order 2 (the inverse Simpson index; Simpson, 1949), also known as
  the participation ratio. Each detector contributes in proportion to
  its squared signal, so many low, noisy detectors carry little weight.

- Linf:

  \\\\x\\\_1 / (n \\x\\\_\infty) = (1 / \max_i p_i) / n\\: the Hill
  number of order infinity (the inverse Berger-Parker index), i.e. the
  sum of the peak-normalised spectrum divided by \\n\\.

## Usage

``` r
spectral.messiness(x)
```

## Arguments

- x:

  Numeric vector: one spectrum over all detectors.

## Value

Named numeric vector `c(Linf = , PR = )`; `NA` for both if the spectrum
has no positive value.

## References

Hill MO (1973). Diversity and evenness: a unifying notation and its
consequences. Ecology 54(2):427-432.
[doi:10.2307/1934352](https://doi.org/10.2307/1934352)

Simpson EH (1949). Measurement of diversity. Nature 163:688.
[doi:10.1038/163688a0](https://doi.org/10.1038/163688a0)
