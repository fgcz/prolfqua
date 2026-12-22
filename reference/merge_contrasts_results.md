# Merge contrast results coming from two different model.

Typically used to fill proteins missing from `Contrasts` with estimates
from another model, e.g. the LOD-imputed refits of
`build_contrast_analysis(method = "lm_impute")`

## Usage

``` r
merge_contrasts_results(prefer, add)
```

## Arguments

- prefer:

  contrasts to use preferentially

- add:

  contrasts to add from if missing in prefer

## Value

A `ContrastsTable` with all contrasts of `prefer` plus those of `add`
for features missing from `prefer`; its `model_name` column says which
input each row comes from, and its
[`settings()`](https://fgcz.github.io/prolfqua/reference/settings.md)
holds the steps of both inputs plus a `merge_contrasts_results` step.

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
[`nested_model_test()`](https://fgcz.github.io/prolfqua/reference/nested_model_test.md),
[`prolfqua_analysis_methods`](https://fgcz.github.io/prolfqua/reference/prolfqua_analysis_methods.md),
[`register_facade()`](https://fgcz.github.io/prolfqua/reference/register_facade.md)

## Examples

``` r
prefer_df <- data.frame(
  protein_Id = c("P1", "P2"),
  contrast = "A_vs_B",
  model_name = "prefer",
  estimate = c(1, 2),
  p.value = c(0.01, 0.2),
  FDR = c(0.02, 0.2),
  statistic = c(3, NA)
)
add_df <- data.frame(
  protein_Id = c("P1", "P2"),
  contrast = "A_vs_B",
  model_name = "add",
  estimate = c(1.1, 2.1),
  p.value = c(0.02, 0.03),
  FDR = c(0.03, 0.04),
  statistic = c(2.8, 2.5)
)
prefer <- contrasts_table(prefer_df, feature_id = "protein_Id", model_name = "prefer")
add <- contrasts_table(add_df, feature_id = "protein_Id", model_name = "add")
merged <- merge_contrasts_results(prefer, add)
merged$get_contrasts()
#>   protein_Id contrast model_name estimate p.value  FDR statistic
#> 1         P1   A_vs_B     prefer      1.0    0.01 0.02       3.0
#> 2         P2   A_vs_B        add      2.1    0.03 0.04       2.5
```
