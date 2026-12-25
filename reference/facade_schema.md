# JSON Schema for a contrast method

Describes the named-list form of the `method` argument of
[`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md).
Parameter names and default choices come from the registered facade.
Omitting `weights` uses the data's child count column. An explicit JSON
null requests an unweighted fit. The fitting method checks the names
inside `control` and the availability of data columns.

## Usage

``` r
facade_schema(name)
```

## Arguments

- name:

  A method name from
  [`list_facades()`](https://fgcz.github.io/prolfqua/reference/list_facades.md).

## Value

A list representing a draft-07 JSON Schema. Serialize it with
`jsonlite::toJSON(schema, auto_unbox = TRUE, null = "null")`.

## Examples

``` r
schema <- facade_schema("lm_impute")
schema$properties$lod_weight
#> $type
#> [1] "string"
#> 
#> $enum
#> $enum[[1]]
#> [1] "rescue"
#> 
#> $enum[[2]]
#> [1] "rescue_empty"
#> 
#> $enum[[3]]
#> [1] "detection"
#> 
#> $enum[[4]]
#> [1] "detection_p0_sample"
#> 
#> $enum[[5]]
#> [1] "tobit"
#> 
#> $enum[[6]]
#> [1] "posterior"
#> 
#> 
#> $default
#> [1] "rescue"
#> 
```
