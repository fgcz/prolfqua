# Format a table for reports (deprecated)

Deprecated: use
[`format_table()`](https://fgcz.github.io/prolfqua/reference/format_table.md).

## Usage

``` r
table_facade(df, caption, digits = getOption("digits"), kable = TRUE)
```

## Arguments

- df:

  data.frame to display

- caption:

  table caption

- digits:

  number of digits (default from options)

- kable:

  if TRUE use knitr::kable (requires knitr)

## Value

as
[`format_table()`](https://fgcz.github.io/prolfqua/reference/format_table.md)
