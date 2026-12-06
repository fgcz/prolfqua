# List currently registered contrast facades

The methods
[`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md)
accepts: the built-in ones and those added by downstream packages with
[`register_facade()`](https://fgcz.github.io/prolfqua/reference/register_facade.md).

## Usage

``` r
list_facades()
```

## Value

A list mirroring
[`FACADE_REGISTRY`](https://fgcz.github.io/prolfqua/reference/FACADE_REGISTRY.md)
but reflecting any entries added via
[`register_facade`](https://fgcz.github.io/prolfqua/reference/register_facade.md)
from downstream packages.

## See also

Other modelling:
[`ContrastsComparison`](https://fgcz.github.io/prolfqua/reference/ContrastsComparison.md),
[`ContrastsFacadeBase`](https://fgcz.github.io/prolfqua/reference/ContrastsFacadeBase.md),
[`ContrastsPlotter`](https://fgcz.github.io/prolfqua/reference/ContrastsPlotter.md),
[`INTERNAL_FUNCTIONS_BY_FAMILY`](https://fgcz.github.io/prolfqua/reference/INTERNAL_FUNCTIONS_BY_FAMILY.md),
[`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md),
[`build_model()`](https://fgcz.github.io/prolfqua/reference/build_model.md),
[`contrasts_table()`](https://fgcz.github.io/prolfqua/reference/contrasts_table.md),
[`impute_from_model()`](https://fgcz.github.io/prolfqua/reference/impute_from_model.md),
[`lookup_facade()`](https://fgcz.github.io/prolfqua/reference/lookup_facade.md),
[`merge_contrasts_results()`](https://fgcz.github.io/prolfqua/reference/merge_contrasts_results.md),
[`nested_model_test()`](https://fgcz.github.io/prolfqua/reference/nested_model_test.md),
[`pivot_model_contrasts_to_wide()`](https://fgcz.github.io/prolfqua/reference/pivot_model_contrasts_to_wide.md),
[`prolfqua_analysis_methods`](https://fgcz.github.io/prolfqua/reference/prolfqua_analysis_methods.md),
[`register_facade()`](https://fgcz.github.io/prolfqua/reference/register_facade.md)

## Examples

``` r
head(names(list_facades()))
#> [1] "binomial_firth_nested" "binomial_nested"       "deqms"                
#> [4] "deqms_voom"            "firth"                 "hurdle_nested"        
```
