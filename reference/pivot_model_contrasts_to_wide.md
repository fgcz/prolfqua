# Pivot long-format model contrasts to wide format (deprecated)

Deprecated: use the `to_wide()` method of the contrast objects.

## Usage

``` r
pivot_model_contrasts_to_wide(
  model_interaction_contrasts,
  feature_id = "protein_Id",
  columns = c("estimate", "p.value", "FDR"),
  contrast = "contrast"
)
```

## Arguments

- model_interaction_contrasts:

  data.frame with contrast results in long format

- feature_id:

  column name(s) identifying features (e.g. protein_Id)

- columns:

  character vector of value columns to pivot wide

- contrast:

  column name containing contrast labels

## Value

A tibble with one row per feature and one column per value column and
contrast, named `<column>.<contrast>`.
