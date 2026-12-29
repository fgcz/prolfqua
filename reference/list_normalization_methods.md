# List the method names accepted by transform_lfqdata()

Includes transformations and reference-based corrections. Loading the
prolfquanormalization namespace makes its additional names available.
Calling this function does not load any optional package.

## Usage

``` r
list_normalization_methods()
```

## Value

A character vector of method names for
[`transform_lfqdata()`](https://fgcz.github.io/prolfqua/reference/transform_lfqdata.md).

## Examples

``` r
list_normalization_methods()
#> [1] "robscale"            "robscale_lowcv"      "vsn"                
#> [4] "log2"                "none"                "center_to_reference"
#> [7] "subtract_offsets"   
```
