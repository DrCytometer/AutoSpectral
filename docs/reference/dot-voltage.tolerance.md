# Voltage/Gain Tolerance

Internal helper. Returns the largest relative detector voltage/gain
difference accepted between files, `asp$voltage.tolerance`, falling back
to 0.02 for parameter lists created before that setting existed.

## Usage

``` r
.voltage.tolerance(asp)
```

## Arguments

- asp:

  The AutoSpectral parameter list.
