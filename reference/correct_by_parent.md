# Correct child abundances by the abundance of their parent

Subtracts from each child value (e.g. a modification site) the value of
its parent (e.g. the protein) in the same sample, on the log scale, and
adds back the sample's median parent value, so that the corrected value
stays on the abundance scale: \\y\_{corrected} = y\_{child} -
y\_{parent} + median_s(y\_{centre})\\. A child keeps only the change its
parent does not explain. Any facade of
[`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md)
can then fit the corrected values ("correct first").

## Usage

``` r
correct_by_parent(child, parent, by, centre = parent, response = "corrected")
```

## Arguments

- child:

  [LFQData](https://fgcz.github.io/prolfqua/reference/LFQData.md) of the
  child features

- parent:

  [LFQData](https://fgcz.github.io/prolfqua/reference/LFQData.md) of the
  parent features; its response is subtracted

- by:

  columns matching a child to its parent: a character vector, named by
  the child column where the names differ, e.g.
  `c(protein_Id = "protein_Id")`

- centre:

  [LFQData](https://fgcz.github.io/prolfqua/reference/LFQData.md) whose
  median response per sample is added back; by default `parent`. Pass
  the observed parent values when `parent` holds imputed ones.

- response:

  name of the corrected response column

## Value

[LFQData](https://fgcz.github.io/prolfqua/reference/LFQData.md) of the
child rows with a parent row in their sample, with `response` as its
response

## Details

A child row is kept when its parent has a row in the same sample; the
corrected value is `NA` when either value is missing. Samples are
matched on the `sample_name()` columns of the inputs.

## See also

Other modelling:
[`ContrastsComparison`](https://fgcz.github.io/prolfqua/reference/ContrastsComparison.md),
[`ContrastsFacadeBase`](https://fgcz.github.io/prolfqua/reference/ContrastsFacadeBase.md),
[`ContrastsPlotter`](https://fgcz.github.io/prolfqua/reference/ContrastsPlotter.md),
[`INTERNAL_FUNCTIONS_BY_FAMILY`](https://fgcz.github.io/prolfqua/reference/INTERNAL_FUNCTIONS_BY_FAMILY.md),
[`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md),
[`build_model()`](https://fgcz.github.io/prolfqua/reference/build_model.md),
[`contrasts_difference()`](https://fgcz.github.io/prolfqua/reference/contrasts_difference.md),
[`contrasts_table()`](https://fgcz.github.io/prolfqua/reference/contrasts_table.md),
[`impute_from_model()`](https://fgcz.github.io/prolfqua/reference/impute_from_model.md),
[`list_facades()`](https://fgcz.github.io/prolfqua/reference/list_facades.md),
[`lookup_facade()`](https://fgcz.github.io/prolfqua/reference/lookup_facade.md),
[`merge_contrasts_results()`](https://fgcz.github.io/prolfqua/reference/merge_contrasts_results.md),
[`nested_model_test()`](https://fgcz.github.io/prolfqua/reference/nested_model_test.md),
[`prolfqua_analysis_methods`](https://fgcz.github.io/prolfqua/reference/prolfqua_analysis_methods.md),
[`register_facade()`](https://fgcz.github.io/prolfqua/reference/register_facade.md)

## Examples

``` r
sim <- sim_lfq_data(level = "peptide", n_proteins = 10, seed = 1)
#> `protein_Id`: columns `proteinID`, `idtype2` united with separator '~'.
#> creating sampleName from file_name column
#> build_lfqdata: dropped 6 unconfigured columns: average_prot_abundance, sd, avg_peptide_abd, mean, N, Replicate.
#> build_lfqdata: added 49 rows with NA response for feature and sample combinations absent from the input.
lfq <- LFQData$new(sim$data, sim$config)
peptides <- lfq$with_config("hierarchy_depth", 2L)
proteins <- lfq$get_aggregator("medpolish")$aggregate()
corrected <- correct_by_parent(peptides, proteins, by = "protein_Id")
corrected$response()
#> [1] "corrected"
head(corrected$data_long())
#> # A tibble: 6 × 9
#>   sample sampleName group_ protein_Id  peptide_Id abundance qValue nr_children
#>   <chr>  <chr>      <chr>  <chr>       <chr>          <dbl>  <dbl>       <dbl>
#> 1 A_V1   A_V1       A      46JWfP~9962 Hap4hhSR        16.6      0           1
#> 2 A_V1   A_V1       A      46JWfP~9962 LeJL9eBx        33.8      0           1
#> 3 A_V1   A_V1       A      46JWfP~9962 UQYeyEEn        17.9      0           1
#> 4 A_V1   A_V1       A      46JWfP~9962 YvEDQKrA        21.9      0           1
#> 5 A_V1   A_V1       A      46JWfP~9962 p7x98vV9        24.8      0           1
#> 6 A_V1   A_V1       A      GN0NrL~6037 8yKVg673        14.8      0           1
#> # ℹ 1 more variable: corrected <dbl>
fa <- build_contrast_analysis(corrected, "~ group_", c(A_vs_Ctrl = "group_A - group_Ctrl"), method = "lm")
#> Warning: build_model: 1 fit failed (e.g. GN0NrL~6037~8yKVg673): Error in `contrasts<-`(`*tmp*`, value = contr.funs[1 + isOF[nn]]): contrasts can be applied only to factors with 2 or more levels
#> See provenance().
#> build_model: 1 fit singular (e.g. TbUBpf~8863~U5LycfJP): coefficients not estimable or fewer than 2 residual df
#> build_model: 39 responses dropped (e.g. 46JWfP~9962~Hap4hhSR, 46JWfP~9962~UQYeyEEn, 46JWfP~9962~YvEDQKrA, 46JWfP~9962~p7x98vV9, TbUBpf~8863~U5LycfJP, ...): NA response (missing observation) left out of the fit
#> See provenance().
head(fa$get_contrasts())
#> # A tibble: 6 × 17
#>   model_name estimate_type protein_Id peptide_Id contrast estimate avg_abundance
#>   <chr>      <chr>         <chr>      <chr>      <chr>       <dbl>         <dbl>
#> 1 lm         observed      46JWfP~99… Hap4hhSR   A_vs_Ct…  -0.694           19.8
#> 2 lm         observed      46JWfP~99… LeJL9eBx   A_vs_Ct…   0.0675          36.1
#> 3 lm         observed      46JWfP~99… UQYeyEEn   A_vs_Ct…  -1.12            20.6
#> 4 lm         observed      46JWfP~99… YvEDQKrA   A_vs_Ct…   0.154           23.8
#> 5 lm         observed      46JWfP~99… p7x98vV9   A_vs_Ct…   0.708           25.9
#> 6 lm         observed      GNZuCt~29… tIBsVsBl   A_vs_Ct…  -0.374           23.8
#> # ℹ 10 more variables: std.error.unmoderated <dbl>, df.unmoderated <int>,
#> #   std.error <dbl>, statistic <dbl>, df <dbl>, p.value <dbl>, conf.low <dbl>,
#> #   conf.high <dbl>, sigma <dbl>, FDR <dbl>
```
