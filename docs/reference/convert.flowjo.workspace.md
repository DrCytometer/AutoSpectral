# Convert FlowJo Workspace

Rewrites the parameter names in a FlowJo workspace (`.wsp`) or template
(`.wspt`) so that its gates, plots, statistics and table columns match
the parameter names in an AutoSpectral-unmixed FCS file. Instrument
software and AutoSpectral name unmixed parameters differently (e.g.
"StarBright Violet 440-A" versus "SBV440-A"), so a gating template built
on instrument-unmixed files does not apply to AutoSpectral output
without this conversion.

Each parameter referenced in the workspace is matched to a parameter in
`fcs.file` in this order:

1.  an entry in `name.map`;

2.  an identical parameter name (e.g. scatter and time);

3.  the same fluorophore, resolved through the synonyms in
    `fluorophore_database.csv`, ignoring a trailing "-A" and differences
    in case, spacing and punctuation.

Parameters that cannot be matched, or match more than one parameter, are
left unchanged and reported in a warning; supply them via `name.map`.

FlowJo prefixes compensated parameters (by default with "Comp-"). A
compensated reference keeps the prefix only if the new parameter is
listed in the `$SPILLOVER` keyword of `fcs.file`, since FlowJo creates
compensated parameters only for those. Table Editor columns ("name ::
marker") are given the new name and the marker (`$PnS`) from `fcs.file`.

Samples in a `.wsp` refer to the original FCS files, so they are
removed, together with their acquisition-defined compensation matrices.
Group-level gating is retained; add the AutoSpectral-unmixed files to
the groups in FlowJo to apply it.

Gate coordinates are not altered. They remain appropriate only if the
AutoSpectral-unmixed data are on the same scale as the original data.

## Usage

``` r
convert.flowjo.workspace(
  workspace.file,
  fcs.file,
  output.file = NULL,
  name.map = NULL,
  comp.prefix = "Comp-",
  verbose = TRUE
)
```

## Arguments

- workspace.file:

  File path to the FlowJo workspace (`.wsp`) or template (`.wspt`) to
  convert.

- fcs.file:

  File path to an AutoSpectral-unmixed FCS file (an unmixed sample or
  control) providing the target parameter names.

- output.file:

  File path for the converted workspace. Default `NULL` writes
  `<workspace name>_AutoSpectral.wsp` next to `workspace.file`.

- name.map:

  Optional named character vector of manual matches, with workspace
  parameter names as names and `fcs.file` parameter names as values,
  e.g. `c("AF-A" = "AF Abundance")`. Use names without the compensation
  prefix. Takes precedence over automatic matching.

- comp.prefix:

  The prefix FlowJo uses for compensated parameters. Default `"Comp-"`.

- verbose:

  Logical. Whether to print progress messages. Default `TRUE`.

## Value

Invisibly, a data frame with one row per parameter referenced in the
workspace: `workspace.name`, `fcs.name` (`NA` if unmatched), `marker`
(the `$PnS` in `fcs.file`) and `match` (how it was matched).
