# LFQData R6 class

The data container of prolfqua: one table in long format, one row per
feature (for example peptide) and sample, plus an
[AnalysisConfiguration](https://fgcz.github.io/prolfqua/reference/AnalysisConfiguration.md)
that names the hierarchy, factor, sample and response columns.
[`transform_lfqdata()`](https://fgcz.github.io/prolfqua/reference/transform_lfqdata.md)
normalizes it; its decorators (`get_aggregator()`, `get_stats()`,
`get_plotter()`, `get_summariser()`) aggregate, summarise and plot the
data, and
[`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md)
fits models to it.

## Value

An R6 class generator.

## Missing Data Assumptions

The filtering and imputation methods in this package assume that missing
values are Missing Completely At Random (MCAR) or Missing At Random
(MAR). Abundance-dependent missingness (MNAR), which is common in DDA
proteomics, is not modelled. When low intensities are missing, fold
changes of down-regulated proteins shrink toward zero; LOD imputation
(the `_impute` methods) caps estimates at the LOD and does not remove
this bias. MNAR can also inflate false discovery rates. How `NA`, zero
and non-finite intensities are treated is described in
[`prolfqua-package`](https://fgcz.github.io/prolfqua/reference/prolfqua-package.md),
section "Missing and non-finite values".

## See also

Other LFQData:
[`AggregateLimpa`](https://fgcz.github.io/prolfqua/reference/AggregateLimpa.md),
[`AggregateLinearModel`](https://fgcz.github.io/prolfqua/reference/AggregateLinearModel.md),
[`AggregateMedpolish`](https://fgcz.github.io/prolfqua/reference/AggregateMedpolish.md),
[`AggregateTopN`](https://fgcz.github.io/prolfqua/reference/AggregateTopN.md),
[`AggregatorBase`](https://fgcz.github.io/prolfqua/reference/AggregatorBase.md),
[`LFQDataPlotter`](https://fgcz.github.io/prolfqua/reference/LFQDataPlotter.md),
[`LFQDataStats`](https://fgcz.github.io/prolfqua/reference/LFQDataStats.md),
[`LFQDataSummariser`](https://fgcz.github.io/prolfqua/reference/LFQDataSummariser.md),
[`lfqdata_to_summarized_experiment()`](https://fgcz.github.io/prolfqua/reference/lfqdata_to_summarized_experiment.md),
[`plot.LFQData()`](https://fgcz.github.io/prolfqua/reference/plot.LFQData.md),
[`transform_lfqdata()`](https://fgcz.github.io/prolfqua/reference/transform_lfqdata.md),
[`transform_response()`](https://fgcz.github.io/prolfqua/reference/transform_response.md)

## Public fields

- `prefix`:

  e.g. "peptide\_", "protein\_", "compound\_"

## Methods

### Public methods

- [`LFQData$new()`](#method-LFQData-initialize)

- [`LFQData$get_record()`](#method-LFQData-get_record)

- [`LFQData$print()`](#method-LFQData-print)

- [`LFQData$with_data()`](#method-LFQData-with_data)

- [`LFQData$get_config()`](#method-LFQData-get_config)

- [`LFQData$with_config()`](#method-LFQData-with_config)

- [`LFQData$get_copy()`](#method-LFQData-get_copy)

- [`LFQData$is_aggregatable()`](#method-LFQData-is_aggregatable)

- [`LFQData$get_sample()`](#method-LFQData-get_sample)

- [`LFQData$get_subset()`](#method-LFQData-get_subset)

- [`LFQData$feature_id()`](#method-LFQData-feature_id)

- [`LFQData$subject_id()`](#method-LFQData-subject_id)

- [`LFQData$is_transformed()`](#method-LFQData-is_transformed)

- [`LFQData$remove_small_intensities()`](#method-LFQData-remove_small_intensities)

- [`LFQData$filter_proteins_by_peptide_count()`](#method-LFQData-filter_proteins_by_peptide_count)

- [`LFQData$remove_decoys()`](#method-LFQData-remove_decoys)

- [`LFQData$remove_contaminants()`](#method-LFQData-remove_contaminants)

- [`LFQData$decoy_proportion()`](#method-LFQData-decoy_proportion)

- [`LFQData$complete_cases()`](#method-LFQData-complete_cases)

- [`LFQData$data_wide()`](#method-LFQData-data_wide)

- [`LFQData$factors()`](#method-LFQData-factors)

- [`LFQData$hierarchy()`](#method-LFQData-hierarchy)

- [`LFQData$response()`](#method-LFQData-response)

- [`LFQData$hierarchy_keys()`](#method-LFQData-hierarchy_keys)

- [`LFQData$relevant_hierarchy_keys()`](#method-LFQData-relevant_hierarchy_keys)

- [`LFQData$factor_keys()`](#method-LFQData-factor_keys)

- [`LFQData$relevant_factor_keys()`](#method-LFQData-relevant_factor_keys)

- [`LFQData$sample_name()`](#method-LFQData-sample_name)

- [`LFQData$file_name()`](#method-LFQData-file_name)

- [`LFQData$nr_children_col()`](#method-LFQData-nr_children_col)

- [`LFQData$data_long()`](#method-LFQData-data_long)

- [`LFQData$rename_response()`](#method-LFQData-rename_response)

- [`LFQData$hierarchy_counts()`](#method-LFQData-hierarchy_counts)

- [`LFQData$summarize_hierarchy()`](#method-LFQData-summarize_hierarchy)

- [`LFQData$get_Plotter()`](#method-LFQData-get_Plotter)

- [`LFQData$get_Summariser()`](#method-LFQData-get_Summariser)

- [`LFQData$get_Stats()`](#method-LFQData-get_Stats)

- [`LFQData$get_Aggregator()`](#method-LFQData-get_Aggregator)

- [`LFQData$get_plotter()`](#method-LFQData-get_plotter)

- [`LFQData$get_summariser()`](#method-LFQData-get_summariser)

- [`LFQData$get_stats()`](#method-LFQData-get_stats)

- [`LFQData$get_aggregator()`](#method-LFQData-get_aggregator)

- [`LFQData$clone()`](#method-LFQData-clone)

------------------------------------------------------------------------

### `LFQData$new()`

initialize

#### Usage

    LFQData$new(data, config, prefix = "ms_", record = NULL)

#### Arguments

- `data`:

  prepared long-format data.frame, tibble or data.table (one row per
  sample and hierarchy key; see
  [`build_lfqdata`](https://fgcz.github.io/prolfqua/reference/build_lfqdata.md)
  for raw input); stored as a tibble

- `config`:

  AnalysisConfiguration naming the column roles

- `prefix`:

  one character string, used as output prefix

- `record`:

  internal: record of the object this one continues; a copy is kept.
  NULL starts a new record with an `LFQData$new` step holding the
  configuration.

------------------------------------------------------------------------

### `LFQData$get_record()`

internal: the record of this data, see
[`settings`](https://fgcz.github.io/prolfqua/reference/settings.md) and
[`provenance`](https://fgcz.github.io/prolfqua/reference/settings.md)

#### Usage

    LFQData$get_record()

#### Returns

Record object

------------------------------------------------------------------------

### `LFQData$print()`

print samples, response, hierarchy counts, samples per factor level,
missing responses and provenance

#### Usage

    LFQData$print(digits = 3, ...)

#### Arguments

- `digits`:

  significant digits of printed numbers (default 3)

- `...`:

  unused

#### Returns

self (invisible)

------------------------------------------------------------------------

### `LFQData$with_data()`

the same configuration with other data, e.g. rows filtered or annotation
columns joined

#### Usage

    LFQData$with_data(new_data)

#### Arguments

- `new_data`:

  data frame with the columns the configuration names

#### Returns

new LFQData; this one is unchanged

------------------------------------------------------------------------

### `LFQData$get_config()`

a copy of the AnalysisConfiguration; changing it does not change this
`LFQData`, use `with_config()` for that

#### Usage

    LFQData$get_config()

#### Returns

AnalysisConfiguration

------------------------------------------------------------------------

### `LFQData$with_config()`

the same data with one configuration field changed, e.g.
`hierarchy_depth` or `is_response_transformed`

#### Usage

    LFQData$with_config(field, value)

#### Arguments

- `field`:

  configuration field name

- `value`:

  new value

#### Returns

new LFQData; this one is unchanged

------------------------------------------------------------------------

### `LFQData$get_copy()`

get deep copy

#### Usage

    LFQData$get_copy()

------------------------------------------------------------------------

### `LFQData$is_aggregatable()`

can the data be aggregated, i.e. is there a hierarchy level below the
modelled one (`hierarchy_depth`)

#### Usage

    LFQData$is_aggregatable()

#### Returns

logical

------------------------------------------------------------------------

### `LFQData$get_sample()`

samples subset of data

#### Usage

    LFQData$get_sample(size = 100, seed = NULL)

#### Arguments

- `size`:

  size of subset default 100

- `seed`:

  set seed

------------------------------------------------------------------------

### `LFQData$get_subset()`

get subset of data

#### Usage

    LFQData$get_subset(x)

#### Arguments

- `x`:

  data frame with columns containing feature_id

------------------------------------------------------------------------

### `LFQData$feature_id()`

get feature ID columns

#### Usage

    LFQData$feature_id()

------------------------------------------------------------------------

### `LFQData$subject_id()`

deprecated, use `feature_id()`

#### Usage

    LFQData$subject_id()

------------------------------------------------------------------------

### `LFQData$is_transformed()`

is the response transformed (e.g. log2); change it with
`with_config("is_response_transformed", TRUE)`

#### Usage

    LFQData$is_transformed()

#### Returns

logical

------------------------------------------------------------------------

### `LFQData$remove_small_intensities()`

set intensities below `threshold` to NA (some software reports missing
values as 0) and drop features left without any intensity

#### Usage

    LFQData$remove_small_intensities(threshold = 4)

#### Arguments

- `threshold`:

  default 4.

#### Returns

new LFQData; this one is unchanged

------------------------------------------------------------------------

### `LFQData$filter_proteins_by_peptide_count()`

remove parents (e.g. proteins) with fewer than `threshold` distinct
children (e.g. peptides) and add the count as a column. By default the
second hierarchy level is counted within the first, independent of
`hierarchy_depth`; a hierarchy with one level is an error.

#### Usage

    LFQData$filter_proteins_by_peptide_count(
      threshold = NULL,
      parent = NULL,
      child = NULL
    )

#### Arguments

- `threshold`:

  minimum number of children, default `config$min_peptides_protein`

- `parent`:

  parent key column, default the first hierarchy key

- `child`:

  child key column, default the second hierarchy key

#### Returns

new LFQData; this one is unchanged

------------------------------------------------------------------------

### `LFQData$remove_decoys()`

remove decoy / reverse-database entries (rows whose top-level hierarchy
id, e.g. protein_Id, is a decoy). Detection uses the configured
`pattern_decoys` unioned with the built-in defaults (see
[`is_decoy`](https://fgcz.github.io/prolfqua/reference/is_decoy.md));
decoys are always detectable even when no pattern is configured. Returns
a new decoy-free LFQData (self is not modified).

#### Usage

    LFQData$remove_decoys()

#### Returns

LFQData without decoys

------------------------------------------------------------------------

### `LFQData$remove_contaminants()`

remove contaminant entries (rows whose top-level hierarchy id, e.g.
protein_Id, is a contaminant). Detection uses the configured
`pattern_contaminants` unioned with the built-in defaults (see
[`is_contaminant`](https://fgcz.github.io/prolfqua/reference/is_contaminant.md)).
Returns a new contaminant-free LFQData (self is not modified).

#### Usage

    LFQData$remove_contaminants()

#### Returns

LFQData without contaminants

------------------------------------------------------------------------

### `LFQData$decoy_proportion()`

proportion of modelling-level keys (feature_id, e.g. protein or peptide
by `hierarchy_depth`) that are decoys - an empirical-FDR / target-decoy
QC signal. Decoy status derives from the top-level hierarchy id
(protein_Id).

#### Usage

    LFQData$decoy_proportion()

#### Returns

numeric in \[0, 1\]

------------------------------------------------------------------------

### `LFQData$complete_cases()`

add rows with NA response for every sample and hierarchy combination
absent from the data

#### Usage

    LFQData$complete_cases()

#### Returns

new LFQData; this one is unchanged

------------------------------------------------------------------------

### `LFQData$data_wide()`

converts the data to wide

#### Usage

    LFQData$data_wide(as.matrix = FALSE, value = NULL)

#### Arguments

- `as.matrix`:

  return as data.frame or matrix

- `value`:

  see possible lfqdata\$get_config()\$value_vars()

#### Returns

list with data, annotation, and configuration

------------------------------------------------------------------------

### `LFQData$factors()`

Annotation table

#### Usage

    LFQData$factors()

#### Returns

data.frame

------------------------------------------------------------------------

### `LFQData$hierarchy()`

Hierarchy table

#### Usage

    LFQData$hierarchy()

------------------------------------------------------------------------

### `LFQData$response()`

name of response variable

#### Usage

    LFQData$response()

#### Returns

data.frame

------------------------------------------------------------------------

### `LFQData$hierarchy_keys()`

return all hierarchy column names

#### Usage

    LFQData$hierarchy_keys()

------------------------------------------------------------------------

### `LFQData$relevant_hierarchy_keys()`

return hierarchy column names at current depth (alias for feature_id)

#### Usage

    LFQData$relevant_hierarchy_keys()

------------------------------------------------------------------------

### `LFQData$factor_keys()`

return all factor column names

#### Usage

    LFQData$factor_keys()

------------------------------------------------------------------------

### `LFQData$relevant_factor_keys()`

return factor column names at current depth

#### Usage

    LFQData$relevant_factor_keys()

------------------------------------------------------------------------

### `LFQData$sample_name()`

return sample name column

#### Usage

    LFQData$sample_name()

------------------------------------------------------------------------

### `LFQData$file_name()`

return file name column

#### Usage

    LFQData$file_name()

------------------------------------------------------------------------

### `LFQData$nr_children_col()`

return name of nr_children column

#### Usage

    LFQData$nr_children_col()

------------------------------------------------------------------------

### `LFQData$data_long()`

return the tidy (long-format) data frame

#### Usage

    LFQData$data_long(na.omit = FALSE)

#### Arguments

- `na.omit`:

  if TRUE, remove rows with NA in response column

------------------------------------------------------------------------

### `LFQData$rename_response()`

new name of response variable. Renaming to the current response name
changes nothing; renaming to another existing column is an error.

#### Usage

    LFQData$rename_response(newname = "Intensity")

#### Arguments

- `newname`:

  default Intensity

#### Returns

new LFQData; this one is unchanged

------------------------------------------------------------------------

### `LFQData$hierarchy_counts()`

deprecated, use `get_summariser()$hierarchy_counts()`

#### Usage

    LFQData$hierarchy_counts()

------------------------------------------------------------------------

### `LFQData$summarize_hierarchy()`

deprecated, use `get_summariser()$summarize_hierarchy()`

#### Usage

    LFQData$summarize_hierarchy()

#### Returns

data.frame

------------------------------------------------------------------------

### `LFQData$get_Plotter()`

deprecated, use `get_plotter()`

#### Usage

    LFQData$get_Plotter()

------------------------------------------------------------------------

### `LFQData$get_Summariser()`

deprecated, use `get_summariser()`

#### Usage

    LFQData$get_Summariser()

------------------------------------------------------------------------

### `LFQData$get_Stats()`

deprecated, use `get_stats()`

#### Usage

    LFQData$get_Stats(stats = c("everything", "interaction", "all"))

#### Arguments

- `stats`:

  as in `get_stats()`

------------------------------------------------------------------------

### `LFQData$get_Aggregator()`

deprecated, use `get_aggregator()`

#### Usage

    LFQData$get_Aggregator(method = "medpolish", ...)

#### Arguments

- `method, ...`:

  as in `get_aggregator()`

------------------------------------------------------------------------

### `LFQData$get_plotter()`

get Plotter

#### Usage

    LFQData$get_plotter()

#### Returns

LFQDataPlotter

------------------------------------------------------------------------

### `LFQData$get_summariser()`

get Summariser

#### Usage

    LFQData$get_summariser()

#### Returns

LFQDataSummariser

------------------------------------------------------------------------

### `LFQData$get_stats()`

Get
[`LFQDataStats`](https://fgcz.github.io/prolfqua/reference/LFQDataStats.md).
For more details see
[`LFQDataStats`](https://fgcz.github.io/prolfqua/reference/LFQDataStats.md).

#### Usage

    LFQData$get_stats(stats = c("everything", "interaction", "all"))

#### Arguments

- `stats`:

  default interaction, computes statistics within interaction.

#### Returns

LFQDataStats

------------------------------------------------------------------------

### `LFQData$get_aggregator()`

get Aggregator

#### Usage

    LFQData$get_aggregator(method = "medpolish", ...)

#### Arguments

- `method`:

  aggregation method: "medpolish", "rlm" or "lm"
  ([`AggregateLinearModel`](https://fgcz.github.io/prolfqua/reference/AggregateLinearModel.md)
  with that strategy), "topN", or "limpa"

- `...`:

  passed to aggregator constructor (e.g. prefix, N, func, dpc_slope)

#### Returns

AggregateMedpolish, AggregateLinearModel, AggregateTopN, or
AggregateLimpa

------------------------------------------------------------------------

### `LFQData$clone()`

The objects of this class are cloneable with this method.

#### Usage

    LFQData$clone(deep = FALSE)

#### Arguments

- `deep`:

  Whether to make a deep clone.

## Examples

``` r
istar <- sim_lfq_data(level = "peptide")
#> `protein_Id`: columns `proteinID`, `idtype2` united with separator '~'.
#> creating sampleName from file_name column
#> build_lfqdata: dropped 6 unconfigured columns: average_prot_abundance, sd, avg_peptide_abd, mean, N, Replicate.
#> build_lfqdata: added 30 rows with NA response for feature and sample combinations absent from the input.
lfqdata <- LFQData$new(istar$data, istar$config)
lfqdata <- lfqdata$filter_proteins_by_peptide_count()
#> filter_proteins_by_peptide_count: column added: nr_peptide_Id_IN_protein_Id
#> filter_proteins_by_peptide_count: 4 features removed (e.g. 7cbcrd~5725, 9VUkAq~4703, CGzoYe~2147, DoWup2~5896): protein_Id with fewer than 2 peptide_Id
#> See provenance().
tmp <- lfqdata$data_wide()
stopifnot(nrow(tmp$data) == nrow(tmp$rowdata))
stopifnot(ncol(tmp$data) == nrow(tmp$annotation) + ncol(tmp$rowdata))

stopifnot("data.frame" %in% class(tmp$data))
tmp <- lfqdata$data_wide(as.matrix = TRUE)
stopifnot("matrix" %in% class(tmp$data))
stopifnot(lfqdata$is_transformed())
lfqdata$summarize_hierarchy()
#> Warning: Method `$summarize_hierarchy()` of LFQData is deprecated; use `$get_summariser()$summarize_hierarchy()`.
#> # A tibble: 6 × 2
#>   protein_Id  peptide_Id_n
#>   <chr>              <int>
#> 1 0EfVhX~0087            3
#> 2 BEJI92~5282            2
#> 3 Fl4JiV~8625            4
#> 4 HvIpHG~9079            2
#> 5 JcKVfU~9653            7
#> 6 SGIVBl~5782            6

lfqdata$response()
#> [1] "abundance"
renamed <- lfqdata$rename_response("peptide.intensity")
renamed$response()
#> [1] "peptide.intensity"
lfqdata$response()
#> [1] "abundance"
stopifnot("LFQData" %in% class(lfqdata$get_copy()))
stopifnot("LFQDataStats" %in% class(lfqdata$get_stats()))
stopifnot("LFQDataSummariser" %in% class(lfqdata$get_summariser()))
stopifnot("LFQDataPlotter" %in% class(lfqdata$get_plotter()))
stopifnot("AggregateMedpolish" %in% class(lfqdata$get_aggregator("medpolish")))

tmp <-lfqdata$get_sample(5, seed = 4)
stopifnot(nrow(tmp$hierarchy()) == 5)
```
