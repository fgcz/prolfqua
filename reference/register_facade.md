# Register a contrast facade class

Adds an entry to the prolfqua facade registry so that
[`lookup_facade`](https://fgcz.github.io/prolfqua/reference/lookup_facade.md)
(and downstream consumers such as
`prolfquapp::R6_DEAnalyse$build_facade()`) can resolve it by short name.
Intended for downstream packages that ship additional modelling backends
(e.g. `prolfquasaint`) and want to plug into the same dispatch path as
the built-in facades.

## Usage

``` r
register_facade(
  name,
  class,
  needs,
  package = "prolfqua",
  needs_saint_annotation = FALSE,
  needs_log = TRUE,
  ...,
  label = name,
  description = "",
  standard_contrasts = TRUE
)
```

## Arguments

- name:

  short method name, e.g. `"saint"`; the names of the built-in methods
  (`"lm"`, `"limma"`, ...) are refused.

- class:

  character; R6 facade class name to instantiate.

- needs:

  the input the facade takes: `"aggregated"` (input at the level of the
  contrasts, `feature_id` equal to the hierarchy keys, *e.g.* protein
  -\> protein FC, peptide -\> peptide FC) or `"nested"` (child-level
  input, parent-level contrasts, *e.g.* peptide -\> protein FC). Any
  other value is an error; the facade checks its input shape against it.

- package:

  package the facade class lives in. Defaults to `"prolfqua"`.

- needs_saint_annotation:

  `TRUE` if the backend requires annotation reading in SAINT mode (bait
  / control columns). Default `FALSE`.

- needs_log:

  `TRUE` (default) if the method models intensities and needs a
  log-transformed response;
  [`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md)
  then stops on untransformed data. `FALSE` for methods on detection or
  counts.

- ...:

  additional fields stored on the registry entry, available to consumers
  via
  [`lookup_facade`](https://fgcz.github.io/prolfqua/reference/lookup_facade.md).

- label:

  Human-readable method name. Defaults to its identifier.

- description:

  Short explanation of the method for interactive clients.

- standard_contrasts:

  Whether the method returns standard differential-expression contrasts
  with estimate, p-value and FDR columns.

## Value

The registered entry (invisibly).

## See also

Other modelling:
[`ContrastsComparison`](https://fgcz.github.io/prolfqua/reference/ContrastsComparison.md),
[`ContrastsFacadeBase`](https://fgcz.github.io/prolfqua/reference/ContrastsFacadeBase.md),
[`ContrastsPlotter`](https://fgcz.github.io/prolfqua/reference/ContrastsPlotter.md),
[`INTERNAL_FUNCTIONS_BY_FAMILY`](https://fgcz.github.io/prolfqua/reference/INTERNAL_FUNCTIONS_BY_FAMILY.md),
[`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md),
[`build_model()`](https://fgcz.github.io/prolfqua/reference/build_model.md),
[`contrasts_difference()`](https://fgcz.github.io/prolfqua/reference/contrasts_difference.md),
[`contrasts_table()`](https://fgcz.github.io/prolfqua/reference/contrasts_table.md),
[`correct_by_parent()`](https://fgcz.github.io/prolfqua/reference/correct_by_parent.md),
[`impute_from_model()`](https://fgcz.github.io/prolfqua/reference/impute_from_model.md),
[`list_facades()`](https://fgcz.github.io/prolfqua/reference/list_facades.md),
[`lookup_facade()`](https://fgcz.github.io/prolfqua/reference/lookup_facade.md),
[`merge_contrasts_results()`](https://fgcz.github.io/prolfqua/reference/merge_contrasts_results.md),
[`nested_model_test()`](https://fgcz.github.io/prolfqua/reference/nested_model_test.md),
[`prolfqua_analysis_methods`](https://fgcz.github.io/prolfqua/reference/prolfqua_analysis_methods.md)

## Examples

``` r
lookup_facade("lm")$class
#> [1] "ContrastsLMFacade"
# downstream packages call this from .onLoad():
# prolfqua::register_facade("saint", class = "ContrastsSAINTFacade",
#                           needs = "aggregated", package = "prolfquasaint",
#                           needs_saint_annotation = TRUE)
```
