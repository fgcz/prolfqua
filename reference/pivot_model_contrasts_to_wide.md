# Pivot long-format model contrasts to wide format

Turns a contrast table with one row per subject and contrast into one
row per subject, as used by the `to_wide()` method of the contrast
classes.

## Usage

``` r
pivot_model_contrasts_to_wide(
  model_interaction_contrasts,
  subject_id = "protein_Id",
  columns = c("estimate", "p.value", "p.value.adjusted"),
  contrast = "lhs"
)
```

## Arguments

- model_interaction_contrasts:

  data.frame with contrast results in long format

- subject_id:

  column name(s) identifying subjects (e.g. protein_Id)

- columns:

  character vector of value columns to pivot wide

- contrast:

  column name containing contrast labels

## Value

A tibble with one row per subject and one column per value column and
contrast, named `<column>.<contrast>`.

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
[`list_facades()`](https://fgcz.github.io/prolfqua/reference/list_facades.md),
[`lookup_facade()`](https://fgcz.github.io/prolfqua/reference/lookup_facade.md),
[`merge_contrasts_results()`](https://fgcz.github.io/prolfqua/reference/merge_contrasts_results.md),
[`nested_model_test()`](https://fgcz.github.io/prolfqua/reference/nested_model_test.md),
[`prolfqua_analysis_methods`](https://fgcz.github.io/prolfqua/reference/prolfqua_analysis_methods.md),
[`register_facade()`](https://fgcz.github.io/prolfqua/reference/register_facade.md)

## Examples

``` r
# this function is used by the contrast classes to implement the to wide method
contrast_df <- data.frame(
  protein_Id = c("P1", "P1", "P2", "P2"),
  lhs = c("A_vs_B", "C_vs_D", "A_vs_B", "C_vs_D"),
  estimate = c(1.0, 0.5, -0.2, 0.7),
  p.value = c(0.01, 0.2, 0.4, 0.05),
  p.value.adjusted = c(0.02, 0.25, 0.4, 0.08)
)
pivot_model_contrasts_to_wide(contrast_df)
#> # A tibble: 2 × 7
#>   protein_Id estimate.A_vs_B estimate.C_vs_D p.value.A_vs_B p.value.C_vs_D
#>   <chr>                <dbl>           <dbl>          <dbl>          <dbl>
#> 1 P1                     1               0.5           0.01           0.2 
#> 2 P2                    -0.2             0.7           0.4            0.05
#> # ℹ 2 more variables: p.value.adjusted.A_vs_B <dbl>,
#> #   p.value.adjusted.C_vs_D <dbl>
```
