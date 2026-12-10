# Biexponential Axis Breaks, Minor Ticks and Labels

Internal helper shared by every plot in the package that draws a
biexponential (logicle) fluorescence axis, so that all of them carry the
same log-style tick marks. Starting from the cytometer profile's
`asp$ribbon.breaks`, it returns, in untransformed data units:

- major breaks: the profile breaks plus every whole decade (+/-10^n)
  from the smallest positive profile break outwards, restricted to the
  axis limits;

- minor breaks: +/-k x 10^n for k = 2 to 9, from the decade of the
  smallest positive profile break outwards, restricted to the axis
  limits (on the Aurora profile: +/-2000 to 9000 in steps of 1000, then
  +/-20000 to 90000 in steps of 10000, and so on);

- labels: "0" at zero and a power of ten (with a minus sign on the
  negative side) on every other major break, except the breaks at +/-
  the smallest positive profile break (+/-10^3 on the Aurora profile).
  Those keep their tick but get no label: at the default width basis of
  -1000 they sit 3-5% of the axis span from zero, so their labels would
  overprint the "0".

Transform the returned `breaks` and `minor.breaks` with the plot's own
biexponential transform, pass them to `scale_x_continuous()` or
`scale_y_continuous()` together with
`guide = ggplot2::guide_axis( minor.ticks = TRUE )`, and set
`axis.minor.ticks.length = ggplot2::rel( 0.55 )` in the plot theme so
the minor ticks are 55% of the major tick length.

## Usage

``` r
.biexp.axis.breaks(breaks, limits)
```

## Arguments

- breaks:

  Numeric vector of major break values in data units, normally
  `asp$ribbon.breaks`. If `NULL` or without a positive value, decades
  from 10^3 are used.

- limits:

  Numeric vector of length 2, the untransformed axis limits.

## Value

A list with `breaks` and `minor.breaks` (numeric, data units) and
`labels` (an expression vector the same length as `breaks`).
