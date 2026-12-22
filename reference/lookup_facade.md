# Look up a contrast facade by short name

Returns the registry entry of a method of
[`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md),
including the input it needs (`"aggregated"` or `"nested"`).

## Usage

``` r
lookup_facade(name)
```

## Arguments

- name:

  short method name (e.g. `"lm"`, `"saint"`).

## Value

Registry entry list with at least `class`, `needs`, `package`,
`needs_saint_annotation`, `needs_log`; or `NULL` if no entry exists.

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
[`merge_contrasts_results()`](https://fgcz.github.io/prolfqua/reference/merge_contrasts_results.md),
[`nested_model_test()`](https://fgcz.github.io/prolfqua/reference/nested_model_test.md),
[`prolfqua_analysis_methods`](https://fgcz.github.io/prolfqua/reference/prolfqua_analysis_methods.md),
[`register_facade()`](https://fgcz.github.io/prolfqua/reference/register_facade.md)

## Examples

``` r
lookup_facade("lm")$class
#> [1] "ContrastsLMFacade"
is.null(lookup_facade("does-not-exist"))
#> [1] TRUE
```
