# Spectral Mismatch Plot

Produces a two-panel diagnostic figure comparing one or more test
spectra with a reference spectrum. The upper panel overlays the
normalised spectral traces across all detectors. The lower panel,
directly below it on the same detector axis, shows the per-detector
spectral difference (reference minus test) as a bar chart, making it
easy to identify channels where the spectra diverge. With several test
spectra the bars are grouped by detector and coloured like the traces.

By default the combined figure is saved as a JPEG to `plot.dir` and
returned invisibly as a `ggplot` / cowplot object so it can be embedded
in downstream reports or further modified. Optional arguments normalise
the spectra, hide the detectors of some lasers, print the cosine
similarity, thin the detector labels, add a laser colour key and skip
saving, so the figure can be used directly as a manuscript panel.

## Usage

``` r
spectral.mismatch.plot(
  ref.spectrum,
  test.spectrum,
  ref.label = NULL,
  test.label = NULL,
  title = "Spectral comparison",
  bar.color = "lightblue",
  fluorophore.colors = c("black", "red"),
  plot.dir = NULL,
  line.width = 1,
  point.size = 1,
  color.palette = NULL,
  show.legend = TRUE,
  plot.width = NULL,
  plot.height = NULL,
  color.by.laser = TRUE,
  asp = NULL,
  normalization = c("none", "max", "L2"),
  exclude.lasers = NULL,
  show.cosine = FALSE,
  cosine.on.plotted = FALSE,
  cosine.digits = 3,
  show.angle = FALSE,
  angle.digits = 1,
  label.every = 1,
  label.angle = 45,
  trace.labels = FALSE,
  panel.heights = NULL,
  y.label = NULL,
  diff.label = NULL,
  diff.limits = NULL,
  legend.position = "bottom",
  legend.title = "Fluorophore",
  bar.line.width = 0.5,
  show.laser.key = FALSE,
  base.size = 11,
  axis.text.size = NULL,
  save = TRUE
)
```

## Arguments

- ref.spectrum:

  A named numeric vector (or single-row matrix) of normalised spectral
  intensities for the reference spectrum. Names must correspond to
  detector channel names.

- test.spectrum:

  A named numeric vector of normalised spectral intensities for the test
  spectrum, or a matrix with one test spectrum per row. Must have the
  same (column) names as `ref.spectrum`.

- ref.label:

  Character string used as the legend label for the reference spectrum.
  If `NULL` (default), the
  [`rownames()`](https://rdrr.io/r/base/colnames.html) of `ref.spectrum`
  is used (`"Reference"` for a vector).

- test.label:

  Character vector of legend labels, one per test spectrum. If `NULL`
  (default), the [`rownames()`](https://rdrr.io/r/base/colnames.html) of
  `test.spectrum` are used (`"Test"` for a vector).

- title:

  Character string used as both the plot title and the JPEG filename
  stem. Default is `"Spectral comparison"`.

- bar.color:

  Fill color for the spectral-difference bar chart with one test
  spectrum. Default is `"lightblue"`. With several, the bars take the
  colors of the traces.

- fluorophore.colors:

  Character vector giving the line colors for the reference and then
  each test spectrum. Overrides `color.palette` when non-`NULL`. Default
  is `c("black", "red")`, continued with further colors when there is
  more than one test spectrum.

- plot.dir:

  Directory to save the JPEG file. If `NULL` (default), the current
  working directory is used. Created automatically if absent.

- line.width:

  Numeric. Line width for the spectral traces. Default `1`.

- point.size:

  Numeric. Point size for the spectral traces. Default `1`.

- color.palette:

  Optional viridis palette name (e.g., `"viridis"`, `"plasma"`) used
  when `fluorophore.colors` is `NULL`. Ignored when `fluorophore.colors`
  is set. Default is `NULL`.

- show.legend:

  Logical. Whether to display the color legend on the upper panel.
  Default is `TRUE`.

- plot.width:

  Numeric. Width of the saved figure in inches. If `NULL` (default), an
  automatic width is derived from the number of detectors (approximately
  12 inches per 64 channels, minimum 3 inches).

- plot.height:

  Numeric. Height of the saved figure in inches. If `NULL` (default), an
  automatic height is derived from the number of spectra rows.

- color.by.laser:

  Logical, default `TRUE`. Colour the detector axis labels by excitation
  laser (from `cytometer_database.csv`). Falls back to black labels if
  the detectors do not all map to the instrument's detectors.

- asp:

  Optional AutoSpectral parameter list, used to identify the cytometer
  for the laser of each detector (`color.by.laser`, `exclude.lasers`,
  `show.laser.key`). If `NULL` (default), the cytometer is identified
  from the detector names.

- normalization:

  How both spectra are scaled before plotting and before the difference
  is taken, always over all detectors (before `exclude.lasers`):
  `"none"` (default; as supplied), `"max"` (peak = 1) or `"L2"` (unit
  Euclidean norm).

- exclude.lasers:

  Optional character vector of lasers (as named in
  `cytometer_database.csv`, e.g. `"DeepUV"`) whose detectors are left
  out of the display. Normalisation, and by default the cosine
  similarity, still use all detectors. Default `NULL`.

- show.cosine:

  Logical, default `FALSE`. Print the cosine similarity of the reference
  and each test spectrum in the upper panel.

- cosine.on.plotted:

  Logical, default `FALSE`. Calculate the cosine similarity on the
  displayed detectors only (otherwise on all detectors).

- cosine.digits:

  Integer, default `3`. Decimal places of the printed cosine similarity.

- show.angle:

  Logical, default `FALSE`. Print the spectral angle (degrees,
  [`acos()`](https://rdrr.io/r/base/Trig.html) of the cosine similarity,
  as in
  [`assess.mismatch.angle()`](https://drcytometer.github.io/AutoSpectral/reference/assess.mismatch.angle.md))
  in the upper panel. Uses the same detectors as the cosine similarity
  (`cosine.on.plotted`).

- angle.digits:

  Integer, default `1`. Decimal places of the printed spectral angle.

- label.every:

  Show every n-th detector label. Default `1` (every label); `NULL`
  chooses n so that at most about 70 labels are shown.

- label.angle:

  Numeric, default `45`. Angle of the detector labels (`90` for vertical
  labels).

- trace.labels:

  Logical, default `FALSE`: the detectors are labelled once, under the
  difference panel. `TRUE` repeats the labels under the upper panel,
  which moves the difference panel further down.

- panel.heights:

  Optional numeric vector of length 2, the relative heights of the upper
  and the difference panel (including their axis labels). Default
  `NULL`: `c( 1.5, 1 )`, or `c( 2, 1 )` with `trace.labels = TRUE`.

- y.label:

  Optional title of the upper panel's y axis. Default `NULL`:
  `"Intensity (L2-normalized)"` with `normalization = "L2"`, otherwise
  `"Normalized Intensity"`.

- diff.label:

  Optional title of the difference panel's y axis. Default `NULL`:
  `"Spectral Difference (ref - test)"`.

- diff.limits:

  Optional numeric vector of length 2 giving fixed y-axis limits for the
  difference panel, e.g. `c( -0.2, 0.2 )`, so that several figures share
  one scale. Default `NULL`: limits fitted to the data.

- legend.position:

  Position of the trace legend. Default `"bottom"`, below the difference
  panel (below the upper panel with `trace.labels = TRUE`).

- legend.title:

  Title of the trace legend. Default `"Fluorophore"`; `NULL` for none.

- bar.line.width:

  Numeric, default `0.5`. Outline width of the difference bars (thinner
  outlines suit instruments with many detectors).

- show.laser.key:

  Logical, default `FALSE`. Add a one-row key of the laser colours under
  the figure.

- base.size:

  Numeric, default `11`. Base font size (points).

- axis.text.size:

  Numeric. Detector label size in points. Default `NULL`:
  `0.8 * base.size`.

- save:

  Logical, default `TRUE`. Save the figure as `<plot.dir>/<title>.jpg`.
  `FALSE` only returns it.

## Value

The combined cowplot object is returned invisibly, with the cosine
similarity as `attr(x, "cosine.similarity")`, the spectral angle in
degrees as `attr(x, "spectral.angle")` (both named by test label when
there are several test spectra) and the lasers of the displayed
detectors as `attr(x, "lasers")` (`NULL` if the lasers could not be
assigned). With `save = TRUE` (default) the figure is also saved to disk
as `<plot.dir>/<title>.jpg`.
