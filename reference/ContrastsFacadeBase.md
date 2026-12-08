# Base class for contrast analysis facades

The extension point for new modelling backends. Every method of
[`build_contrast_analysis`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md)
is a facade class that inherits from `ContrastsFacadeBase`; a package
adds a method by writing such a class and registering it with
[`register_facade`](https://fgcz.github.io/prolfqua/reference/register_facade.md)
(usually from its `.onLoad()`). The base class provides the uniform API:
`get_contrasts()` (stamped with the method name), `get_missing()`,
`get_plotter()`, `to_wide()` and `get_config()`.

A subclass implements
`initialize(lfqdata, modelstr, contrasts, <parameters>)`; the named
parameters with defaults after the first three are the method's
parameters, which
[`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md)
takes in its `method` list and
[`list_facades()`](https://fgcz.github.io/prolfqua/reference/list_facades.md)
lists:

- call the private `.setup(lfqdata, contrasts, key, modelstr)` first; it
  checks the input shape, the contrasts and the design, stores a copy of
  the input, records the parameters' values in the analysis record
  (resolve [`match.arg()`](https://rdrr.io/r/base/match.arg.html)
  choices before calling it), and returns the full model formula string

- set `self$model` to the fitted model and `self$contrast` to the
  contrast object the facade delegates to (e.g. `ContrastsModerated`)

- set the private field `.needs` to `"nested"` if the facade takes
  child-level input (e.g. peptides) and reports parent-level contrasts;
  the default is `"aggregated"`

The limma family, `lm`, `deqms` and `deqms_voom` additionally set
`self$.drop_na_diff <- TRUE` to drop rows whose fold change could not be
estimated; `get_missing()` lists them.

## Value

An R6 class generator.

## See also

[`register_facade`](https://fgcz.github.io/prolfqua/reference/register_facade.md),
[`list_facades`](https://fgcz.github.io/prolfqua/reference/list_facades.md)

Other modelling:
[`ContrastsComparison`](https://fgcz.github.io/prolfqua/reference/ContrastsComparison.md),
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

## Super class

[`ContrastsInterface`](https://fgcz.github.io/prolfqua/reference/ContrastsInterface.md)
-\> `ContrastsFacadeBase`

## Public fields

- `model`:

  fitted model object

- `contrast`:

  inner contrast object the facade delegates to

- `.lfqdata`:

  snapshot of the input LFQData (used by get_missing)

- `.contrast_names`:

  names of the requested contrasts

- `facade_name`:

  registry key stamped into the model_name column

- `.drop_na_diff`:

  drop rows with NA diff (limma family); default FALSE

## Methods

### Public methods

- [`ContrastsFacadeBase$get_config()`](#method-ContrastsFacadeBase-get_config)

- [`ContrastsFacadeBase$get_contrasts()`](#method-ContrastsFacadeBase-get_contrasts)

- [`ContrastsFacadeBase$get_missing()`](#method-ContrastsFacadeBase-get_missing)

- [`ContrastsFacadeBase$get_plotter()`](#method-ContrastsFacadeBase-get_plotter)

- [`ContrastsFacadeBase$to_wide()`](#method-ContrastsFacadeBase-to_wide)

- [`ContrastsFacadeBase$get_record()`](#method-ContrastsFacadeBase-get_record)

- [`ContrastsFacadeBase$clone()`](#method-ContrastsFacadeBase-clone)

Inherited methods

- [`ContrastsInterface$column_description()`](https://fgcz.github.io/prolfqua/reference/ContrastsInterface.html#method-column_description)
- [`ContrastsInterface$contrast_summary_table()`](https://fgcz.github.io/prolfqua/reference/ContrastsInterface.html#method-contrast_summary_table)
- [`ContrastsInterface$extra_artifacts()`](https://fgcz.github.io/prolfqua/reference/ContrastsInterface.html#method-extra_artifacts)
- [`ContrastsInterface$filter_significant()`](https://fgcz.github.io/prolfqua/reference/ContrastsInterface.html#method-filter_significant)
- [`ContrastsInterface$get_Plotter()`](https://fgcz.github.io/prolfqua/reference/ContrastsInterface.html#method-get_Plotter)
- [`ContrastsInterface$get_contrast_sides()`](https://fgcz.github.io/prolfqua/reference/ContrastsInterface.html#method-get_contrast_sides)
- [`ContrastsInterface$get_ora()`](https://fgcz.github.io/prolfqua/reference/ContrastsInterface.html#method-get_ora)
- [`ContrastsInterface$get_rank()`](https://fgcz.github.io/prolfqua/reference/ContrastsInterface.html#method-get_rank)

------------------------------------------------------------------------

### `ContrastsFacadeBase$get_config()`

get the
[`ContrastConfiguration`](https://fgcz.github.io/prolfqua/reference/ContrastConfiguration.md);
defaults to the inner contrast object's configuration

#### Usage

    ContrastsFacadeBase$get_config()

------------------------------------------------------------------------

### `ContrastsFacadeBase$get_contrasts()`

get contrast results, stamped with the facade key

#### Usage

    ContrastsFacadeBase$get_contrasts(...)

#### Arguments

- `...`:

  passed to the inner contrast object's get_contrasts

------------------------------------------------------------------------

### `ContrastsFacadeBase$get_missing()`

get feature x contrast pairs that could not be estimated

#### Usage

    ContrastsFacadeBase$get_missing()

------------------------------------------------------------------------

### `ContrastsFacadeBase$get_plotter()`

get
[`ContrastsPlotter`](https://fgcz.github.io/prolfqua/reference/ContrastsPlotter.md)

#### Usage

    ContrastsFacadeBase$get_plotter(...)

#### Arguments

- `...`:

  passed to the inner contrast object's get_plotter

------------------------------------------------------------------------

### `ContrastsFacadeBase$to_wide()`

convert results to wide format

#### Usage

    ContrastsFacadeBase$to_wide(...)

#### Arguments

- `...`:

  passed to the inner contrast object's to_wide

------------------------------------------------------------------------

### `ContrastsFacadeBase$get_record()`

internal: the record of this analysis: the steps of its input data and
model(s) plus one `build_contrast_analysis` step, and the problems
recorded on the way; see
[`settings`](https://fgcz.github.io/prolfqua/reference/settings.md) and
[`provenance`](https://fgcz.github.io/prolfqua/reference/settings.md),
which adds the features absent from the contrasts

#### Usage

    ContrastsFacadeBase$get_record()

#### Returns

Record object

------------------------------------------------------------------------

### `ContrastsFacadeBase$clone()`

The objects of this class are cloneable with this method.

#### Usage

    ContrastsFacadeBase$clone(deep = FALSE)

#### Arguments

- `deep`:

  Whether to make a deep clone.

## Examples

``` r
# a facade: unweighted linear model per protein, built on the lm method of build_contrast_analysis()
ContrastsUnweightedLMFacade <- R6::R6Class(
  "ContrastsUnweightedLMFacade",
  inherit = ContrastsFacadeBase,
  public = list(
    initialize = function(lfqdata, modelstr, contrasts) {
      private$.setup(lfqdata, contrasts, "lm_unweighted", modelstr)
      lm_fa <- build_contrast_analysis(lfqdata, modelstr, contrasts, method = list(name = "lm", weights = NULL))
      self$model <- lm_fa$model
      self$contrast <- lm_fa$contrast
    }
  )
)
istar <- sim_lfq_data(n_proteins = 10)
#> `protein_Id`: columns `proteinID`, `idtype2` united with separator '~'.
#> creating sampleName from file_name column
#> build_lfqdata: dropped 5 unconfigured columns: average_prot_abundance, sd, mean, N, Replicate.
#> build_lfqdata: added 16 rows with NA response for feature and sample combinations absent from the input.
lfqdata <- LFQData$new(istar$data, istar$config)
facade <- ContrastsUnweightedLMFacade$new(lfqdata, "~ group_", c(AvsCtrl = "group_A - group_Ctrl"))
#> build_model: 16 responses dropped (e.g. 0EfVhX~0087, 7cbcrd~5725, 9VUkAq~4703, BEJI92~5282, DoWup2~5896, ...): NA response (missing observation) left out of the fit
#> See provenance().
head(facade$get_contrasts())
#> # A tibble: 6 × 16
#>   model_name    estimate_type protein_Id  contrast estimate avg_abundance
#>   <chr>         <chr>         <chr>       <chr>       <dbl>         <dbl>
#> 1 lm_unweighted observed      0EfVhX~0087 AvsCtrl   -2.62            21.1
#> 2 lm_unweighted observed      7cbcrd~5725 AvsCtrl    2.80            20.7
#> 3 lm_unweighted observed      9VUkAq~4703 AvsCtrl    1.67            20.3
#> 4 lm_unweighted observed      BEJI92~5282 AvsCtrl    0.424           21.0
#> 5 lm_unweighted observed      CGzoYe~2147 AvsCtrl   -0.598           30.8
#> 6 lm_unweighted observed      Fl4JiV~8625 AvsCtrl   -0.0494          21.3
#> # ℹ 10 more variables: std.error.unmoderated <dbl>, df.unmoderated <int>,
#> #   std.error <dbl>, statistic <dbl>, df <dbl>, p.value <dbl>, conf.low <dbl>,
#> #   conf.high <dbl>, sigma <dbl>, FDR <dbl>
# registered from a package's .onLoad(), build_contrast_analysis() finds the method by name:
# register_facade("lm_unweighted", class = "ContrastsUnweightedLMFacade", needs = "aggregated",
#                 package = "mypackage")
```
