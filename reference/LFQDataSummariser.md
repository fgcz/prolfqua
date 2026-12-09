# Summarize LFQData

Counts and summaries of an
[LFQData](https://fgcz.github.io/prolfqua/reference/LFQData.md) object:
features per hierarchy level overall and per sample, missing values per
protein and group, and the percentage abundance of proteins. Obtained
with `LFQData$get_summariser()`.

## Value

An R6 class generator.

## See also

Other LFQData:
[`AggregateLimpa`](https://fgcz.github.io/prolfqua/reference/AggregateLimpa.md),
[`AggregateLinearModel`](https://fgcz.github.io/prolfqua/reference/AggregateLinearModel.md),
[`AggregateMedpolish`](https://fgcz.github.io/prolfqua/reference/AggregateMedpolish.md),
[`AggregateTopN`](https://fgcz.github.io/prolfqua/reference/AggregateTopN.md),
[`AggregatorBase`](https://fgcz.github.io/prolfqua/reference/AggregatorBase.md),
[`LFQData`](https://fgcz.github.io/prolfqua/reference/LFQData.md),
[`LFQDataPlotter`](https://fgcz.github.io/prolfqua/reference/LFQDataPlotter.md),
[`LFQDataStats`](https://fgcz.github.io/prolfqua/reference/LFQDataStats.md),
[`lfqdata_to_summarized_experiment()`](https://fgcz.github.io/prolfqua/reference/lfqdata_to_summarized_experiment.md),
[`plot.LFQData()`](https://fgcz.github.io/prolfqua/reference/plot.LFQData.md),
[`transform_lfqdata()`](https://fgcz.github.io/prolfqua/reference/transform_lfqdata.md),
[`transform_response()`](https://fgcz.github.io/prolfqua/reference/transform_response.md)

## Public fields

- `lfq`:

  LFQData

## Methods

### Public methods

- [`LFQDataSummariser$new()`](#method-LFQDataSummariser-initialize)

- [`LFQDataSummariser$hierarchy_counts()`](#method-LFQDataSummariser-hierarchy_counts)

- [`LFQDataSummariser$summarize_hierarchy()`](#method-LFQDataSummariser-summarize_hierarchy)

- [`LFQDataSummariser$hierarchy_counts_sample()`](#method-LFQDataSummariser-hierarchy_counts_sample)

- [`LFQDataSummariser$plot_hierarchy_counts_sample()`](#method-LFQDataSummariser-plot_hierarchy_counts_sample)

- [`LFQDataSummariser$interaction_missing_stats()`](#method-LFQDataSummariser-interaction_missing_stats)

- [`LFQDataSummariser$upset_interaction_missing_stats()`](#method-LFQDataSummariser-upset_interaction_missing_stats)

- [`LFQDataSummariser$missingness_per_group()`](#method-LFQDataSummariser-missingness_per_group)

- [`LFQDataSummariser$missingness_per_group_cumsum()`](#method-LFQDataSummariser-missingness_per_group_cumsum)

- [`LFQDataSummariser$plot_missingness_per_group()`](#method-LFQDataSummariser-plot_missingness_per_group)

- [`LFQDataSummariser$plot_missingness_per_group_cumsum()`](#method-LFQDataSummariser-plot_missingness_per_group_cumsum)

- [`LFQDataSummariser$percentage_abundance()`](#method-LFQDataSummariser-percentage_abundance)

- [`LFQDataSummariser$clone()`](#method-LFQDataSummariser-clone)

------------------------------------------------------------------------

### `LFQDataSummariser$new()`

initialize

#### Usage

    LFQDataSummariser$new(lfqdata)

#### Arguments

- `lfqdata`:

  [LFQData](https://fgcz.github.io/prolfqua/reference/LFQData.md) object
  with the data and its configuration

------------------------------------------------------------------------

### `LFQDataSummariser$hierarchy_counts()`

number of distinct elements at each hierarchy level

#### Usage

    LFQDataSummariser$hierarchy_counts()

#### Returns

tibble with one column per hierarchy level

------------------------------------------------------------------------

### `LFQDataSummariser$summarize_hierarchy()`

one row per feature (e.g. protein): the number of distinct entries of
each deeper hierarchy level (`<level>_n`, observed or not), and
`nr_child_exp`, the largest number of observed children in any sample,
taken from the `nr_children` column, so also defined for protein-level
data

#### Usage

    LFQDataSummariser$summarize_hierarchy()

#### Returns

tibble with the feature columns, the `<level>_n` columns and
`nr_child_exp`

------------------------------------------------------------------------

### `LFQDataSummariser$hierarchy_counts_sample()`

number of elements at each level in every sample

#### Usage

    LFQDataSummariser$hierarchy_counts_sample(
      value = c("wide", "long"),
      nr_children = 1
    )

#### Arguments

- `value`:

  `"wide"` (one column per hierarchy level) or `"long"` format

- `nr_children`:

  get summary for 1,2 or more number of children

#### Returns

tibble of counts per sample and hierarchy level

------------------------------------------------------------------------

### `LFQDataSummariser$plot_hierarchy_counts_sample()`

barplot showing number of elements at each level in every sample

#### Usage

    LFQDataSummariser$plot_hierarchy_counts_sample(nr_children = 1)

#### Arguments

- `nr_children`:

  get summary for 1,2 or more number of children

------------------------------------------------------------------------

### `LFQDataSummariser$interaction_missing_stats()`

missing per condition and protein

#### Usage

    LFQDataSummariser$interaction_missing_stats()

------------------------------------------------------------------------

### `LFQDataSummariser$upset_interaction_missing_stats()`

upset plot with missing information per protein and condition

#### Usage

    LFQDataSummariser$upset_interaction_missing_stats(tr = 2)

#### Arguments

- `tr`:

  if less than tr observations in condition then missing

------------------------------------------------------------------------

### `LFQDataSummariser$missingness_per_group()`

missing stats per condition

#### Usage

    LFQDataSummariser$missingness_per_group()

------------------------------------------------------------------------

### `LFQDataSummariser$missingness_per_group_cumsum()`

missing stats per condition as cumulative sum

#### Usage

    LFQDataSummariser$missingness_per_group_cumsum()

------------------------------------------------------------------------

### `LFQDataSummariser$plot_missingness_per_group()`

barplot with number of features with 1,2, etc missing in condition

#### Usage

    LFQDataSummariser$plot_missingness_per_group()

#### Returns

ggplot

------------------------------------------------------------------------

### `LFQDataSummariser$plot_missingness_per_group_cumsum()`

barplot with cumulative sum of features with 1,2, etc missing in
condition

#### Usage

    LFQDataSummariser$plot_missingness_per_group_cumsum()

#### Returns

ggplot

------------------------------------------------------------------------

### `LFQDataSummariser$percentage_abundance()`

Does roll up to highest hierarchy and Computes the percent abundance of
proteins overall and within each group

#### Usage

    LFQDataSummariser$percentage_abundance()

#### Returns

data frame

------------------------------------------------------------------------

### `LFQDataSummariser$clone()`

The objects of this class are cloneable with this method.

#### Usage

    LFQDataSummariser$clone(deep = FALSE)

#### Arguments

- `deep`:

  Whether to make a deep clone.

## Examples

``` r
istar <- prolfqua::sim_lfq_data(level = "peptide")
#> `protein_Id`: columns `proteinID`, `idtype2` united with separator '~'.
#> creating sampleName from file_name column
#> build_lfqdata: dropped 6 unconfigured columns: average_prot_abundance, sd, avg_peptide_abd, mean, N, Replicate.
#> build_lfqdata: added 30 rows with NA response for feature and sample combinations absent from the input.

data <- istar$data
lfqdata <- LFQData$new(data, istar$config)
sum <- lfqdata$get_summariser()
sum
#> <LFQDataSummariser>
#>   Public:
#>     clone: function (deep = FALSE) 
#>     hierarchy_counts: function () 
#>     hierarchy_counts_sample: function (value = c("wide", "long"), nr_children = 1) 
#>     initialize: function (lfqdata) 
#>     interaction_missing_stats: function () 
#>     lfq: LFQData, R6
#>     missingness_per_group: function () 
#>     missingness_per_group_cumsum: function () 
#>     percentage_abundance: function () 
#>     plot_hierarchy_counts_sample: function (nr_children = 1) 
#>     plot_missingness_per_group: function () 
#>     plot_missingness_per_group_cumsum: function () 
#>     summarize_hierarchy: function () 
#>     upset_interaction_missing_stats: function (tr = 2) 
sum$hierarchy_counts()
#> # A tibble: 1 × 2
#>   protein_Id peptide_Id
#>        <int>      <int>
#> 1         10         28
sum$hierarchy_counts_sample("wide")
#> # A tibble: 12 × 3
#>    sampleName protein_Id peptide_Id
#>    <chr>           <int>      <int>
#>  1 A_V1                8         24
#>  2 A_V2               10         26
#>  3 A_V3               10         26
#>  4 A_V4                9         25
#>  5 B_V1               10         25
#>  6 B_V2               10         27
#>  7 B_V3                8         25
#>  8 B_V4                9         26
#>  9 Ctrl_V1             9         23
#> 10 Ctrl_V2             8         25
#> 11 Ctrl_V3            10         28
#> 12 Ctrl_V4             9         26
sum$hierarchy_counts_sample("long")
#> # A tibble: 24 × 3
#>    sampleName key           nr
#>    <chr>      <chr>      <int>
#>  1 A_V1       protein_Id     8
#>  2 A_V1       peptide_Id    24
#>  3 A_V2       protein_Id    10
#>  4 A_V2       peptide_Id    26
#>  5 A_V3       protein_Id    10
#>  6 A_V3       peptide_Id    26
#>  7 A_V4       protein_Id     9
#>  8 A_V4       peptide_Id    25
#>  9 B_V1       protein_Id    10
#> 10 B_V1       peptide_Id    25
#> # ℹ 14 more rows
sum$plot_hierarchy_counts_sample()

sum$plot_hierarchy_counts_sample()

tmp <- sum$interaction_missing_stats()

sum$missingness_per_group()
#> # A tibble: 3 × 5
#>   group_ nrReplicates   `0`   `1`   `2`
#>   <chr>         <int> <int> <int> <int>
#> 1 A                 4    18     9     1
#> 2 B                 4    21     5     2
#> 3 Ctrl              4    20     6     2
sum$missingness_per_group_cumsum()
#> # A tibble: 3 × 5
#>   group_ nrReplicates   `0`   `1`   `2`
#>   <chr>         <int> <int> <int> <int>
#> 1 A                 4    18    27    28
#> 2 B                 4    21    26    28
#> 3 Ctrl              4    20    26    28
sum$plot_missingness_per_group()

sum$plot_missingness_per_group_cumsum()

sum$upset_interaction_missing_stats()

sum$percentage_abundance()
#> # A tibble: 112 × 15
#>    protein_Id  peptide_Id group_ nrReplicates nrMeasured nrNAs    sd   var
#>    <chr>       <chr>      <chr>         <int>      <int> <int> <dbl> <dbl>
#>  1 7cbcrd~5725 D5dQ4nKk   All              12          8     4 2.29  5.24 
#>  2 SGIVBl~5782 gyTlZxnW   All              12         10     2 0.814 0.662
#>  3 BEJI92~5282 HBkZvdhT   All              12         11     1 0.865 0.748
#>  4 BEJI92~5282 qQ1GK8Un   All              12         10     2 0.948 0.899
#>  5 DoWup2~5896 KVUnZ6oZ   All              12          7     5 1.03  1.05 
#>  6 SGIVBl~5782 DkJUzQFD   All              12         10     2 1.23  1.51 
#>  7 Fl4JiV~8625 GsUIOl6Q   All              12          9     3 1.21  1.47 
#>  8 SGIVBl~5782 03kMlNn1   All              12         10     2 0.827 0.684
#>  9 HvIpHG~9079 lWjJPCzZ   All              12         11     1 1.96  3.84 
#> 10 Fl4JiV~8625 wajUl0YS   All              12         12     0 0.897 0.805
#> # ℹ 102 more rows
#> # ℹ 7 more variables: meanAbundance <dbl>, medianAbundance <dbl>,
#> #   interaction <chr>, id <int>, abundance_percent <dbl>,
#> #   abundance_percent_cumulative <dbl>, percent_prot <dbl>
```
