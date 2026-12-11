# Match Markers

This function matches control filenames to markers in the marker
database, including synonyms, and returns the matched markers. A marker
joined to its neighbours by hyphens (e.g., "AU1" in "transfer-AU1-A647")
is matched only when no marker matches with hyphens treated as part of
the name.

## Usage

``` r
match.markers(control.filenames, marker.database, verbose = TRUE)
```

## Arguments

- control.filenames:

  Vector of control filenames.

- marker.database:

  Data frame containing marker information.

- verbose:

  Logical. Whether to print progress messages. Default `TRUE`.

## Value

A named vector of matched markers for each control filename.
