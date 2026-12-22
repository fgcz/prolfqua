# Test the difference between child and parent contrasts

Pairs each contrast of a child feature (e.g. a modification site) with
the same contrast of its parent (e.g. the protein) and tests the
difference of the two estimates, e.g. the change of a site not explained
by its protein (differential PTM usage). The two estimates are treated
as independent: the standard error of the difference is \\\sqrt{se_c^2 +
se_p^2}\\. Its degrees of freedom are given by `df`:

## Usage

``` r
contrasts_difference(
  child,
  parent,
  by,
  df = c("welch", "minimum"),
  variance = c("moderated", "unmoderated")
)
```

## Arguments

- child, parent:

  contrast objects, e.g. from
  [`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md)
  or
  [`contrasts_table()`](https://fgcz.github.io/prolfqua/reference/contrasts_table.md),
  with `estimate` and the standard error and degrees of freedom of
  `variance`

- by:

  columns matching a child to its parent: a character vector, named by
  the child column where the names differ, e.g.
  `c(protein_Id = "protein_Id")`. The contrast is always matched.

- df:

  degrees-of-freedom rule, `"welch"` or `"minimum"`

- variance:

  `"moderated"` or `"unmoderated"`

## Value

a contrast object (see
[ContrastsInterface](https://fgcz.github.io/prolfqua/reference/ContrastsInterface.md))
with one row per child feature and contrast that has a parent;
`get_contrasts(all = TRUE)` adds every input column, suffixed `.child`
or `.parent`, and `get_missing()` lists the child features without a
parent

## Details

- `"welch"`: Welch-Satterthwaite, \\(se_c^2 + se_p^2)^2 / (se_c^4/df_c +
  se_p^4/df_p)\\

- `"minimum"`: the smaller of the two degrees of freedom; more
  conservative when the child's variance rests on few degrees of freedom

`variance = "moderated"` reads `std.error` and `df`, `"unmoderated"`
reads `std.error.unmoderated` and `df.unmoderated`; with the latter a
pair whose degrees of freedom are not finite and positive is not tested.
FDR is Benjamini-Hochberg within each contrast.

## See also

Other modelling:
[`ContrastsComparison`](https://fgcz.github.io/prolfqua/reference/ContrastsComparison.md),
[`ContrastsFacadeBase`](https://fgcz.github.io/prolfqua/reference/ContrastsFacadeBase.md),
[`ContrastsPlotter`](https://fgcz.github.io/prolfqua/reference/ContrastsPlotter.md),
[`INTERNAL_FUNCTIONS_BY_FAMILY`](https://fgcz.github.io/prolfqua/reference/INTERNAL_FUNCTIONS_BY_FAMILY.md),
[`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md),
[`build_model()`](https://fgcz.github.io/prolfqua/reference/build_model.md),
[`contrasts_table()`](https://fgcz.github.io/prolfqua/reference/contrasts_table.md),
[`correct_by_parent()`](https://fgcz.github.io/prolfqua/reference/correct_by_parent.md),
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
contrasts <- c(A_vs_Ctrl = "group_A - group_Ctrl")
child <- build_contrast_analysis(peptides, "~ group_", contrasts, method = "lm")
#> Warning: build_model: 1 fit failed (e.g. GN0NrL~6037~8yKVg673): Error in `contrasts<-`(`*tmp*`, value = contr.funs[1 + isOF[nn]]): contrasts can be applied only to factors with 2 or more levels
#> See provenance().
#> build_model: 1 fit singular (e.g. TbUBpf~8863~U5LycfJP): coefficients not estimable or fewer than 2 residual df
#> build_model: 39 responses dropped (e.g. 46JWfP~9962~Hap4hhSR, 46JWfP~9962~UQYeyEEn, 46JWfP~9962~YvEDQKrA, 46JWfP~9962~p7x98vV9, TbUBpf~8863~U5LycfJP, ...): NA response (missing observation) left out of the fit
#> See provenance().
parent <- build_contrast_analysis(proteins, "~ group_", contrasts, method = "lm")
#> Warning: build_model: 1 fit failed (e.g. GN0NrL~6037): Error in `contrasts<-`(`*tmp*`, value = contr.funs[1 + isOF[nn]]): contrasts can be applied only to factors with 2 or more levels
#> See provenance().
#> build_model: 4 responses dropped (e.g. mYWm1T~5086): NA response (missing observation) left out of the fit
#> See provenance().
usage <- contrasts_difference(child, parent, by = "protein_Id")
head(usage$get_contrasts())
#> # A tibble: 6 × 13
#>   model_name protein_Id  peptide_Id contrast  avg_abundance estimate std.error
#>   <chr>      <chr>       <chr>      <chr>             <dbl>    <dbl>     <dbl>
#> 1 difference 46JWfP~9962 Hap4hhSR   A_vs_Ctrl          17.9   -0.447     0.805
#> 2 difference 46JWfP~9962 LeJL9eBx   A_vs_Ctrl          34.1    0.315     0.804
#> 3 difference 46JWfP~9962 UQYeyEEn   A_vs_Ctrl          18.8   -0.895     1.06 
#> 4 difference 46JWfP~9962 YvEDQKrA   A_vs_Ctrl          21.5    1.02      0.941
#> 5 difference 46JWfP~9962 p7x98vV9   A_vs_Ctrl          23.8    1.20      0.852
#> 6 difference GNZuCt~2957 tIBsVsBl   A_vs_Ctrl          22.9    0         1.09 
#> # ℹ 6 more variables: df <dbl>, statistic <dbl>, p.value <dbl>, FDR <dbl>,
#> #   conf.low <dbl>, conf.high <dbl>
minimum <- contrasts_difference(child, parent, by = "protein_Id", df = "minimum")
stopifnot(all(minimum$get_contrasts()$df <= usage$get_contrasts()$df, na.rm = TRUE))
```
