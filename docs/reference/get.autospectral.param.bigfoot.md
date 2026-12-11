# Get Autospectral Parameters for the Bigfoot Cytometer

Returns parameters for running a calculation of unmixing with
AutoSpectral on the Thermo Fisher Bigfoot spectral cell sorter, without
creating any figures or tables. The scatter channels (`FSC07-A`,
`SSC58-A`), the data ceiling (100,000) and the channels left out of the
spectral detectors are those Honeychrome uses for the Bigfoot. The 51
spectral detectors (`FL04-A` to `FL55-A`, six lasers) are listed with
their lasers and filters in the `Bigfoot` columns of
`cytometer_database.csv`. Bigfoot exports can be clamped at zero (no
negative values); the noise model detects this and unmixes such files
with its weights for clamped data.

## Usage

``` r
get.autospectral.param.bigfoot(autosp.param)
```

## Arguments

- autosp.param:

  A list of initial AutoSpectral parameters.

## Value

A list of AutoSpectral parameters specific to the Bigfoot.
