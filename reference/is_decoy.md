# Detect decoy / reverse-database identifiers

Flags identifiers that look like decoy (reversed) database entries.
Built-in anchored default prefixes are always considered, unioned with
an optional configured `pattern`. An empty string or `NULL` pattern uses
the defaults only.

## Usage

``` r
is_decoy(ids, pattern = NULL)
```

## Arguments

- ids:

  character vector of (prefixed) identifiers

- pattern:

  optional additional decoy regex, unioned with the defaults

## Value

logical vector, `TRUE` where an id looks like a decoy

## See also

Other utilities:
[`INTERNAL_FUNCTIONS_BY_FAMILY`](https://fgcz.github.io/prolfqua/reference/INTERNAL_FUNCTIONS_BY_FAMILY.md),
[`format_table()`](https://fgcz.github.io/prolfqua/reference/format_table.md),
[`is_contaminant()`](https://fgcz.github.io/prolfqua/reference/is_contaminant.md)

## Examples

``` r
is_decoy(c("REV_sp|P1|X", "sp|P2|X", "decoy_3", "normalProtein"))
#> [1]  TRUE FALSE  TRUE FALSE
is_decoy(c("shuffled_1", "P2"), pattern = "^shuffled_")
#> [1]  TRUE FALSE
```
