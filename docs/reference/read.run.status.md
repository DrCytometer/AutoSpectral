# Read the Status of an AutoSpectral Run

Reads the stage table and the table of unmixed files that
[`prepare.unmixing()`](https://drcytometer.github.io/AutoSpectral/reference/prepare.unmixing.md)
and
[`run.autospectral()`](https://drcytometer.github.io/AutoSpectral/reference/run.autospectral.md)
keep in their output folder. The tables are written after every stage
and every file, so they can be read while a run is going on, for example
from another R session.

Stage status: `"running"` (started; a run that was killed leaves this),
`"done"` (built in the call that wrote the row), `"reused"` (its inputs
were unchanged, so the earlier result was kept), `"skipped"` (not
wanted, e.g. variant terms with `variants = FALSE`), `"failed"` (stopped
with an error; `messages` holds it) and `"stopped"` (interrupted).

## Usage

``` r
read.run.status(output.dir)
```

## Arguments

- output.dir:

  Character, the run's output folder.

## Value

A list: `stages` (data frame: `stage`, `status`, `fingerprint`,
`seconds`, `started`, `finished`, `messages`), `files` (data frame, one
row per sample file: `file`, `folder`, `output`, `status`,
`fingerprint`, `events`, `seconds`, `finished`, `messages`; `NULL`
before the unmixing starts) and `model` (path of the saved model, `NA`
when none has been saved yet).

## See also

[`run.autospectral()`](https://drcytometer.github.io/AutoSpectral/reference/run.autospectral.md),
[`prepare.unmixing()`](https://drcytometer.github.io/AutoSpectral/reference/prepare.unmixing.md)
