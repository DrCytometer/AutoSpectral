# Add a Part to an AutoSpectral Model

Adds one part to an `autospectral.model`, after checking that it was
built with the model's spectra and detectors. A part built with other
spectra is refused, naming the step to run again.

AF profiles are added one at a time under a name (usually the unstained
sample they came from); they must have the model's detectors. Every
other part must carry the `built.from` record its step attaches.

## Usage

``` r
set.model.part(model, part, value, name = NULL)
```

## Arguments

- model:

  An `autospectral.model`.

- part:

  Character, one of `"af.profiles"`, `"spread"`, `"noise.model"`,
  `"af.priors"`, `"af.bend"`, `"variant.terms"`, `"settled.spread"`,
  `"corrections"`.

- value:

  The part. `NULL` removes it (or, for `"af.profiles"` and `"af.priors"`
  with a `name`, that entry).

- name:

  Character, the AF profile's name, or for `"af.priors"` the file name
  the prior is used for. Required for those two parts.

## Value

The model with the part set.
