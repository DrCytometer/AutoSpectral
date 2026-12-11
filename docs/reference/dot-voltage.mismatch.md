# Flag Voltage/Gain Differences Beyond Tolerance

Internal helper. Compares reference and current detector voltage/gain
values channel by channel and flags those whose relative difference,
\|current - reference\| / reference, exceeds
`.voltage.tolerance( asp )`. Daily instrument QC nudges detector
settings to keep signal constant, so small differences are expected and
not flagged. Values that cannot be read as numbers are flagged whenever
they are not identical; a value present in one file but missing in the
other is always flagged.

## Usage

``` r
.voltage.mismatch(ref.voltages, curr.voltages, asp)
```

## Arguments

- ref.voltages:

  Character or numeric vector of reference values.

- curr.voltages:

  Character or numeric vector of current values, in the same channel
  order as `ref.voltages`.

- asp:

  The AutoSpectral parameter list.

## Value

A list with `mismatch` (logical, one per channel) and `percent.change`
(numeric relative difference in percent, `NA` where not numeric).
