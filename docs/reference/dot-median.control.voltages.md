# Median Control Voltages/Gains

Internal helper. Reads the detector voltage/gain of each spectral
channel from every single-stained control file and returns the
per-channel median. Controls are often acquired over more than one day,
each with its own small daily-QC adjustment, so the median is a steadier
reference than any single file. Channels whose values cannot be read as
numbers keep the value from the first file; all values are `NA` when the
cytometer exposes no usable voltage/gain keyword.

## Usage

``` r
.median.control.voltages(control.dir, filenames, spectral.channel, asp)
```

## Arguments

- control.dir:

  File path to the single-stained control FCS files.

- filenames:

  Character vector of filenames for the FCS files.

- spectral.channel:

  Character vector of spectral detector/channel names.

- asp:

  The AutoSpectral parameter list.

## Value

Named character vector of reference voltages/gains, one per spectral
channel.
