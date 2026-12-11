# Read FCS File

A light weight FCS file binary reader based on `flowstate`. Lower memory
usage and faster than `flowCore`.

## Usage

``` r
readFCS(
  fcs.path,
  return.keywords = FALSE,
  start.row = NULL,
  end.row = NULL,
  columns = NULL,
  rows = NULL,
  block.rows = 100000L
)
```

## Arguments

- fcs.path:

  A character string specifying the file path (directory and file name)
  for the .fcs file to be read.

- return.keywords:

  Logical, default `FALSE`. Controls whether keywords are returned as
  well as the expression data matrix (useful for writing a new file).

- start.row:

  Optional numeric specifying the row to begin reading on. Can be useful
  for reading in just the metadata or for chunking files. Default is
  `NULL`, which will read the whole file.

- end.row:

  Optional numeric specifying the row to end reading on. Can be useful
  for reading in just the metadata or for chunking files. Default is
  `NULL`, which will read the whole file.

- columns:

  Optional character vector of `$PnN` channel names to read. Default
  `NULL` reads and returns every channel (unchanged behaviour).
  Supplying a subset avoids decoding and materializing columns that will
  be discarded immediately afterward – useful for wide panels (e.g.
  ID7000, Xenith) where only spectral + a few passthrough channels are
  actually needed.

- rows:

  Optional integer vector of event (row) indices to read, in any order,
  for example a seeded random subsample of the file. Default `NULL`. The
  file is read in blocks of `block.rows` events around the requested
  rows, so memory stays bounded however large the file is, and the rows
  are returned in the order given. Cannot be combined with `start.row`
  or `end.row`.

- block.rows:

  Integer, events per block for `rows`. Default `100000`.

## Value

If `return.keywords = TRUE`, a list containing two elements:

1.  the expression data in a matrix, and 2) the keywords. If
    `return.keywords = FALSE`, only the expression data is returned as a
    matrix.

## References

Laniewski, Nathan. *flowstate*.
<https://github.com/nlaniewski/flowstate>

Ellis B, Haaland P, Hahne F, Le Meur N, Gopalakrishnan N, Spidlen J,
Jiang M, Finak G (2025). *flowCore: Basic structures for flow cytometry
data*.
[doi:10.18129/B9.bioc.flowCore](https://doi.org/10.18129/B9.bioc.flowCore)

## See also

[`flowCore::read.FCS()`](https://rdrr.io/pkg/flowCore/man/read.FCS.html)
