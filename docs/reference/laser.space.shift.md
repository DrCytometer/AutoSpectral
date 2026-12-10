# Cell-to-Bead Spectral Shift in Laser Space

Describes the change between two spectra of the same fluorophore (for
example, measured on cells and on compensation beads) per excitation
laser, so that cytometers with different detectors can be compared.

1.  Both spectra are restricted to the detectors on `lasers` and
    normalised to unit Euclidean (L2) norm over those detectors.

2.  The bank norm of laser \\L\\ is \\n_L = \\s_L\\\_2\\, the L2 norm of
    the spectrum over the detectors of that laser. Because the spectrum
    has unit norm, \\\sum_L n_L^2 = 1\\, so the bank norms form a unit
    vector in laser space.

3.  The shift per laser is either the centred log2 ratio
    (`metric = "clr"`), \\\log_2(n\_{L,beads} / n\_{L,cells})\\ minus
    its mean over lasers, or the difference \\n\_{L,beads} -
    n\_{L,cells}\\ (`metric = "delta"`). A gain applied to a whole laser
    bank multiplies the cell and bead bank norms alike and cancels in
    the ratio, and any common scaling cancels in the centring, so "clr"
    shifts can be compared between cytometers. The centred log ratio is
    the standard transform for compositional data (Aitchison, 1986).

The spectral angle between the two unit spectra is decomposed into the
angle between the two laser-space vectors (`angle.between`;
redistribution of signal between lasers, at most `angle.total` by the
Cauchy-Schwarz inequality) and, per laser, the angle between the two
bank sub-spectra (`angle.within`; change of shape within a laser's
emission profile).

## Usage

``` r
laser.space.shift(
  cells,
  beads,
  detector.lasers = NULL,
  lasers,
  metric = c("clr", "delta"),
  asp = NULL
)
```

## Arguments

- cells, beads:

  Named numeric vectors or one-row matrices over the same detectors: the
  reference spectrum (`cells`) and the test spectrum (`beads`).

- detector.lasers:

  Detector-to-laser assignment: a named character vector (names =
  detectors) or a data frame with columns `Detector` and `Laser`. If
  `NULL` (default), the lasers are looked up in `cytometer_database.csv`
  for the cytometer in `asp`.

- lasers:

  Character vector of the lasers to use (the axes), in display order.
  Every laser must have at least one detector.

- metric:

  `"clr"` (centred log2 ratio, default) or `"delta"`.

- asp:

  AutoSpectral parameter list, used only when `detector.lasers` is
  `NULL`.

## Value

A list with `shift` (named by laser), `cell.norms`, `bead.norms`,
`angle.total`, `angle.between` (degrees) and `angle.within` (degrees,
named by laser).

## References

Aitchison J (1986). The Statistical Analysis of Compositional Data.
Chapman and Hall, London.

## See also

[`laser.shift.concordance()`](https://drcytometer.github.io/AutoSpectral/reference/laser.shift.concordance.md),
[`assess.mismatch.angle()`](https://drcytometer.github.io/AutoSpectral/reference/assess.mismatch.angle.md)
