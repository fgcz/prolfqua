# Convert an LFQData object to a SummarizedExperiment

Builds a `SummarizedExperiment` with the response as the assay `LFQ`
(and the child counts as `nr_children` when present; features in rows,
samples in columns), the hierarchy keys as row data and the sample
annotation as column data, for use with Bioconductor packages.

## Usage

``` r
lfqdata_to_summarized_experiment(lfqdata)
```

## Arguments

- lfqdata:

  [LFQData](https://fgcz.github.io/prolfqua/reference/LFQData.md) object
  with the data and its configuration

## Value

SummarizedExperiment (bioconductor)

## Details

For compatibility with Bioconductor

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
[`LFQDataSummariser`](https://fgcz.github.io/prolfqua/reference/LFQDataSummariser.md),
[`plot.LFQData()`](https://fgcz.github.io/prolfqua/reference/plot.LFQData.md),
[`transform_lfqdata()`](https://fgcz.github.io/prolfqua/reference/transform_lfqdata.md),
[`transform_response()`](https://fgcz.github.io/prolfqua/reference/transform_response.md)

## Examples

``` r
istar <- prolfqua::sim_lfq_data(level = "peptide")
#> `protein_Id`: columns `proteinID`, `idtype2` united with separator '~'.
#> creating sampleName from file_name column
#> build_lfqdata: dropped 6 unconfigured columns: average_prot_abundance, sd, avg_peptide_abd, mean, N, Replicate.
#> build_lfqdata: added 30 rows with NA response for feature and sample combinations absent from the input.
data <- istar$data
lfqdata <- LFQData$new(data, istar$config)
lfqdata$data_wide()
#> $data
#> # A tibble: 28 × 14
#>    protein_Id peptide_Id  A_V1  A_V2  A_V3  A_V4  B_V1  B_V2  B_V3  B_V4 Ctrl_V1
#>    <chr>      <chr>      <dbl> <dbl> <dbl> <dbl> <dbl> <dbl> <dbl> <dbl>   <dbl>
#>  1 0EfVhX~00… ITLb4x1q    NA    22.7  20.2  22.9  28.8  28.7  29.5  28.1    NA  
#>  2 0EfVhX~00… ahQLlQY7    28.5  26.4  25.4  26.6  32.2  31.0  33.0  31.5    28.2
#>  3 0EfVhX~00… dJkdz7so    22.2  21.7  19.0  20.1  27.1  27.6  29.3  27.2    23.6
#>  4 7cbcrd~57… D5dQ4nKk    19.7  20.7  19.4  19.2  14.3  17.2  NA    NA      NA  
#>  5 9VUkAq~47… eIC06D7g    NA    25.5  23.8  25.3  25.8  25.6  25.3  28.1    24.5
#>  6 BEJI92~52… HBkZvdhT    19.9  20.0  18.3  NA    19.6  19.2  18.7  19.2    21.4
#>  7 BEJI92~52… qQ1GK8Un    19.9  18.3  NA    21.4  NA    20.2  20.2  20.1    20.8
#>  8 CGzoYe~21… mjHSHhoe    33.8  35.1  34.4  35.5  34.5  34.3  34.4  35.5    34.1
#>  9 DoWup2~58… KVUnZ6oZ    NA    19.7  21.3  NA    20.5  19.9  NA    18.2    21.0
#> 10 Fl4JiV~86… GsUIOl6Q    NA    21.0  21.1  24.0  21.0  20.9  NA    NA      19.6
#> # ℹ 18 more rows
#> # ℹ 3 more variables: Ctrl_V2 <dbl>, Ctrl_V3 <dbl>, Ctrl_V4 <dbl>
#> 
#> $annotation
#> # A tibble: 12 × 3
#>    sampleName sample  group_
#>    <chr>      <chr>   <chr> 
#>  1 A_V1       A_V1    A     
#>  2 A_V2       A_V2    A     
#>  3 A_V3       A_V3    A     
#>  4 A_V4       A_V4    A     
#>  5 B_V1       B_V1    B     
#>  6 B_V2       B_V2    B     
#>  7 B_V3       B_V3    B     
#>  8 B_V4       B_V4    B     
#>  9 Ctrl_V1    Ctrl_V1 Ctrl  
#> 10 Ctrl_V2    Ctrl_V2 Ctrl  
#> 11 Ctrl_V3    Ctrl_V3 Ctrl  
#> 12 Ctrl_V4    Ctrl_V4 Ctrl  
#> 
#> $rowdata
#> # A tibble: 28 × 2
#>    protein_Id  peptide_Id
#>    <chr>       <chr>     
#>  1 0EfVhX~0087 ITLb4x1q  
#>  2 0EfVhX~0087 ahQLlQY7  
#>  3 0EfVhX~0087 dJkdz7so  
#>  4 7cbcrd~5725 D5dQ4nKk  
#>  5 9VUkAq~4703 eIC06D7g  
#>  6 BEJI92~5282 HBkZvdhT  
#>  7 BEJI92~5282 qQ1GK8Un  
#>  8 CGzoYe~2147 mjHSHhoe  
#>  9 DoWup2~5896 KVUnZ6oZ  
#> 10 Fl4JiV~8625 GsUIOl6Q  
#> # ℹ 18 more rows
#> 
#> $config
#> <AnalysisConfiguration>
#>   Public:
#>     annotation_vars: function () 
#>     bin_resp: 
#>     clone: function (deep = FALSE) 
#>     factor_depth: 1
#>     factor_keys: function () 
#>     factor_keys_depth: function () 
#>     factors: list
#>     file_name: sample
#>     get_response: function () 
#>     hierarchy: list
#>     hierarchy_depth: 1
#>     hierarchy_keys: function () 
#>     hierarchy_keys_depth: function (names = TRUE) 
#>     id_vars: function () 
#>     ident_q_value: qValue
#>     ident_score: 
#>     is_response_transformed: TRUE
#>     min_peptides_protein: 2
#>     norm_value: NULL
#>     nr_children: nr_children
#>     opt_mz: 
#>     opt_rt: 
#>     opt_se: 
#>     pattern_contaminants: NULL
#>     pattern_decoys: NULL
#>     pop_response: function () 
#>     sample_name: sampleName
#>     sep: ~
#>     set_response: function (col_name) 
#>     value_vars: function () 
#>     work_intensity: abundance
#> 
if (requireNamespace("SummarizedExperiment", quietly = TRUE)) {
   tmp <- lfqdata_to_summarized_experiment(lfqdata)
}
```
