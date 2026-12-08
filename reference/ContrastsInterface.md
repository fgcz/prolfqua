# Base class for all Contrasts classes

Defines the methods every contrast class provides. Subclasses implement
`get_contrasts()`; the shared methods (`get_plotter()`, `to_wide()`,
`get_rank()`, `get_ora()`, `filter_significant()`, `get_missing()`)
build on it, so they behave the same for every modelling backend.
Contrast objects are usually obtained from
[`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md).

## Value

An R6 class generator.

## Public fields

- `config`:

  [`ContrastConfiguration`](https://fgcz.github.io/prolfqua/reference/ContrastConfiguration.md)
  describing the backend's column-role mapping and behaviour flags.
  Subclasses should populate this in `initialize()` so generic consumers
  can resolve column names without hard-coding them.

## Methods

### Public methods

- [`ContrastsInterface$get_record()`](#method-ContrastsInterface-get_record)

- [`ContrastsInterface$get_config()`](#method-ContrastsInterface-get_config)

- [`ContrastsInterface$get_contrast_sides()`](#method-ContrastsInterface-get_contrast_sides)

- [`ContrastsInterface$get_contrasts()`](#method-ContrastsInterface-get_contrasts)

- [`ContrastsInterface$get_plotter()`](#method-ContrastsInterface-get_plotter)

- [`ContrastsInterface$get_Plotter()`](#method-ContrastsInterface-get_Plotter)

- [`ContrastsInterface$to_wide()`](#method-ContrastsInterface-to_wide)

- [`ContrastsInterface$get_missing()`](#method-ContrastsInterface-get_missing)

- [`ContrastsInterface$get_rank()`](#method-ContrastsInterface-get_rank)

- [`ContrastsInterface$get_ora()`](#method-ContrastsInterface-get_ora)

- [`ContrastsInterface$filter_significant()`](#method-ContrastsInterface-filter_significant)

- [`ContrastsInterface$contrast_summary_table()`](#method-ContrastsInterface-contrast_summary_table)

- [`ContrastsInterface$extra_artifacts()`](#method-ContrastsInterface-extra_artifacts)

- [`ContrastsInterface$column_description()`](#method-ContrastsInterface-column_description)

- [`ContrastsInterface$clone()`](#method-ContrastsInterface-clone)

------------------------------------------------------------------------

### `ContrastsInterface$get_record()`

internal: the record of these contrasts, see
[`settings`](https://fgcz.github.io/prolfqua/reference/settings.md) and
[`provenance`](https://fgcz.github.io/prolfqua/reference/settings.md);
contrasts not produced by a prolfqua factory start with one step named
by their class

#### Usage

    ContrastsInterface$get_record()

#### Returns

Record object

------------------------------------------------------------------------

### `ContrastsInterface$get_config()`

Return the
[`ContrastConfiguration`](https://fgcz.github.io/prolfqua/reference/ContrastConfiguration.md),
constructing an LM-flavoured default on demand if a subclass has not set
one.

#### Usage

    ContrastsInterface$get_config()

------------------------------------------------------------------------

### `ContrastsInterface$get_contrast_sides()`

get table with sides of the contrast

#### Usage

    ContrastsInterface$get_contrast_sides()

------------------------------------------------------------------------

### `ContrastsInterface$get_contrasts()`

get table with contrast results (similar to limma topTable function)

#### Usage

    ContrastsInterface$get_contrasts(all = FALSE)

#### Arguments

- `all`:

  return all columns (TRUE) or the standard ones (FALSE)

------------------------------------------------------------------------

### `ContrastsInterface$get_plotter()`

return
[`ContrastsPlotter`](https://fgcz.github.io/prolfqua/reference/ContrastsPlotter.md)
for the contrast results

#### Usage

    ContrastsInterface$get_plotter(fc_threshold = 1, fdr_threshold = 0.1)

#### Arguments

- `fc_threshold`:

  fold change threshold to show in plots

- `fdr_threshold`:

  FDR threshold to show in plots

#### Returns

[`ContrastsPlotter`](https://fgcz.github.io/prolfqua/reference/ContrastsPlotter.md)

------------------------------------------------------------------------

### `ContrastsInterface$get_Plotter()`

deprecated, use `get_plotter()`

#### Usage

    ContrastsInterface$get_Plotter(...)

#### Arguments

- `...`:

  arguments of `get_plotter()`, whose defaults differ between contrast
  classes

------------------------------------------------------------------------

### `ContrastsInterface$to_wide()`

convert contrast results to wide format

#### Usage

    ContrastsInterface$to_wide(columns = c("p.value", "FDR", "statistic"))

#### Arguments

- `columns`:

  value columns to spread next to `estimate`

#### Returns

data.frame

------------------------------------------------------------------------

### `ContrastsInterface$get_missing()`

get protein x contrast pairs that could not be estimated. Returns a
data.frame with hierarchy columns and contrast, or 0 rows.

#### Usage

    ContrastsInterface$get_missing()

------------------------------------------------------------------------

### `ContrastsInterface$get_rank()`

get rank-list input table for enrichment tools.

If the backend's
[`ContrastConfiguration`](https://fgcz.github.io/prolfqua/reference/ContrastConfiguration.md)
has a p-value column the default rank score is signed
`sign(effect) * -log10(p.value)`. Otherwise the default is the effect
column itself.

#### Usage

    ContrastsInterface$get_rank(score = NULL)

#### Arguments

- `score`:

  column name to use as rank score, or `NULL` to pick from the config

#### Returns

data.frame with feature id, contrast, and score columns.

------------------------------------------------------------------------

### `ContrastsInterface$get_ora()`

get ORA input table - features passing the FDR and absolute effect-size
threshold in the requested direction.

#### Usage

    ContrastsInterface$get_ora(up = TRUE, FDR_threshold = 0.05, diff_threshold = 1)

#### Arguments

- `up`:

  if TRUE return positive effects, otherwise negative effects

- `FDR_threshold`:

  false discovery rate threshold

- `diff_threshold`:

  absolute effect-size threshold

#### Returns

filtered contrast data.frame for ORA input.

------------------------------------------------------------------------

### `ContrastsInterface$filter_significant()`

Filter contrast rows that pass the FDR and effect-size threshold.

By default this is symmetric on the effect column
(`|effect| > diff_threshold`). For backends whose
[`ContrastConfiguration`](https://fgcz.github.io/prolfqua/reference/ContrastConfiguration.md)
has `significance_directional = TRUE` (e.g. SAINTexpress, where only
positive enrichment is biologically meaningful), the filter is one-sided
(`effect > diff_threshold`).

#### Usage

    ContrastsInterface$filter_significant(FDR_threshold = 0.05, diff_threshold = 1)

#### Arguments

- `FDR_threshold`:

  false discovery rate threshold

- `diff_threshold`:

  effect-size threshold

#### Returns

filtered contrast data.frame.

------------------------------------------------------------------------

### `ContrastsInterface$contrast_summary_table()`

Per-feature summary table for downstream report grobs. Returns a small
data.frame with canonical column names `contrast`, `effect`, `score`,
`fdr` regardless of backend.

#### Usage

    ContrastsInterface$contrast_summary_table(rounded = TRUE, digits = 3)

#### Arguments

- `rounded`:

  if TRUE round numeric columns to `digits` significant digits

- `digits`:

  significant digits when `rounded` (default 3, the prolfquapp report
  convention)

------------------------------------------------------------------------

### `ContrastsInterface$extra_artifacts()`

Backend-specific extra artifacts that a report should carry along with
the contrast results (e.g. SAINT input tables). Default returns an empty
named list.

#### Usage

    ContrastsInterface$extra_artifacts()

------------------------------------------------------------------------

### `ContrastsInterface$column_description()`

column description

#### Usage

    ContrastsInterface$column_description()

------------------------------------------------------------------------

### `ContrastsInterface$clone()`

The objects of this class are cloneable with this method.

#### Usage

    ContrastsInterface$clone(deep = FALSE)

#### Arguments

- `deep`:

  Whether to make a deep clone.

## Examples

``` r
int <- ContrastsInterface$new()
# get_plotter / to_wide / get_rank / get_ora / filter_significant call get_contrasts()
# internally, which is not implemented on the bare interface, so they surface that error.
abstract <- c("get_contrast_sides", "get_contrasts", "get_missing", "get_plotter", "to_wide",
  "get_rank", "get_ora", "filter_significant")
for (m in abstract) {
  stopifnot(inherits(try(int[[m]](), silent = TRUE), "try-error"))
}
identical(int$extra_artifacts(), list())
#> [1] TRUE
int$column_description()
#>                                 column_name
#> model_name                       model_name
#> estimate_type                 estimate_type
#> contrast                           contrast
#> avg_abundance                 avg_abundance
#> estimate                           estimate
#> FDR                                     FDR
#> statistic                         statistic
#> std.error                         std.error
#> std.error.unmoderated std.error.unmoderated
#> df                                       df
#> df.unmoderated               df.unmoderated
#> p.value                             p.value
#> conf.low                           conf.low
#> conf.high                         conf.high
#> sigma                                 sigma
#>                                                                                                        description
#> model_name                                     selected analysis method / facade key (e.g. lm, rfit, limma_impute)
#> estimate_type                            how the estimate was produced: observed, lod_imputed, or missing_fallback
#> contrast                                                                  name of difference e.g. group1_vs_group2
#> avg_abundance                                                       mean abundance value of protein in all samples
#> estimate                                                                               difference among conditions
#> FDR                                                                                           false discovery rate
#> statistic                                                                                             t-statistics
#> std.error                                                                                           standard error
#> std.error.unmoderated                                    standard error before empirical-Bayes variance moderation
#> df                                                                                              degrees of freedom
#> df.unmoderated                        degrees of freedom before empirical-Bayes prior degrees of freedom are added
#> p.value                                                                                                    p-value
#> conf.low                                                                     lower value of 95 confidence interval
#> conf.high                                                                     high value of 95 confidence interval
#> sigma                 residual standard deviation of linear model (needed for empirical Bayes variance shrinkage).
```
