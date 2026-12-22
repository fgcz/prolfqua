# Test nested models per feature

Compares two models from
[`build_model()`](https://fgcz.github.io/prolfqua/reference/build_model.md)
fitted on the same data, one nested in the other, for each feature (by
default each protein). This tests several coefficients at once, for
example whether a factor with several levels has any effect. The
argument order does not matter: the model whose fixed-effect design lies
in the column space of the other is the reduced model. Without a reduced
model, the complete model is compared with its intercept-only model.

## Usage

``` r
nested_model_test(
  complete,
  reduced = NULL,
  moderate = TRUE,
  p.adjust = adjust_p_values
)
```

## Arguments

- complete, reduced:

  models from
  [`build_model()`](https://fgcz.github.io/prolfqua/reference/build_model.md)
  with `method = "lm"` or `"lmer"`, fitted on the same data with the
  same weights. Without `reduced`, `complete` is compared with its
  intercept-only model, refitted to the same data with the same method,
  weights, controls and random effects: the test whether any fixed
  effect besides the intercept differs from zero. For a one-factor model
  this is the F-test of the factor.

- moderate:

  moderate the residual variance of the F-test with
  [`limma::squeezeVar()`](https://rdrr.io/pkg/limma/man/squeezeVar.html);
  ignored for the LRT

- p.adjust:

  function adjusting the p-values, called as
  `p.adjust(result, column = "p.value", group_by_col = character(0))`

## Value

a tibble with one row per feature: the feature columns, `test` (`"F"`,
`"LRT"` or `"LRT_boundary"`), `statistic`, `df1`, `df2` (`NA` for the
LRT), `p.value` and `FDR`, of class `prolfqua_nested_test`. Its last
step in
[`settings()`](https://fgcz.github.io/prolfqua/reference/settings.md)
lists the model names, the test and its reference distribution, whether
models were refitted by ML, the moderation prior (`df.prior`,
`var.prior`), the adjustment and the numbers of features tested and not
tested; the steps before it are those of both models.
[`provenance()`](https://fgcz.github.io/prolfqua/reference/settings.md)
lists the features not tested.

## Details

The test depends on the two models:

- `"lm"` and `"lm"`:

  F-test of the extra residual sum of squares, \\F = ((RSS_0 - RSS_1)
  / q) / s^2\\, with \\q\\ the difference in the number of estimable
  coefficients and \\s^2\\ the residual variance of the complete model,
  compared with \\F(q, n - p)\\. It gives the p-values of
  `anova(reduced, complete)`. With `moderate = TRUE`, \\s^2\\ is the
  posterior variance of
  [`limma::squeezeVar()`](https://rdrr.io/pkg/limma/man/squeezeVar.html)
  over all complete fits, and the reference is \\F(q, n - p + d_0)\\,
  the moderated F-test of limma; the p-values then differ from
  [`anova()`](https://rdrr.io/r/stats/anova.html).

- `"lmer"` and `"lmer"`, same random effects:

  likelihood ratio test (LRT) of the fixed effects. Both models are
  refitted by maximum likelihood (ML), \\LR = 2 (\ell_1 - \ell_0)\\ is
  compared with \\\chi^2(q)\\, as in
  [`anova()`](https://rdrr.io/r/stats/anova.html) of two `lmer` fits.
  The \\\chi^2\\ reference is asymptotic and anti-conservative with few
  samples.

- `"lm"` and `"lmer"`, same fixed effects, one variance component:

  LRT of the variance component. The variance is zero under the null
  hypothesis, on the boundary of its range, so \\LR\\ follows a 50:50
  mixture of \\\chi^2(0)\\ and \\\chi^2(1)\\: the p-value is half the
  \\\chi^2(1)\\ p-value (Self and Liang 1987).

Other pairs stop with an error: models that are not nested, `"lm"` and
`"lmer"` that also differ in fixed effects or by more than one variance
component, `"lmer"` with different random effects, and `"rlm"` or
`"rfit"` fits, which have neither a likelihood nor an F-test of nested
models.

Features present in one model only, without a fit in either model, or
with the same design in both models (for example when missing values
remove a factor level) are not tested; they are listed in
[`provenance()`](https://fgcz.github.io/prolfqua/reference/settings.md)
and reported in one message. Comparisons that fail keep their row with
`NA` and are reported in a warning.

## References

Self, S. G. and Liang, K.-Y. (1987). Asymptotic properties of maximum
likelihood estimators and likelihood ratio tests under nonstandard
conditions. Journal of the American Statistical Association, 82,
605-610.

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
[`correct_by_parent()`](https://fgcz.github.io/prolfqua/reference/correct_by_parent.md),
[`impute_from_model()`](https://fgcz.github.io/prolfqua/reference/impute_from_model.md),
[`list_facades()`](https://fgcz.github.io/prolfqua/reference/list_facades.md),
[`lookup_facade()`](https://fgcz.github.io/prolfqua/reference/lookup_facade.md),
[`merge_contrasts_results()`](https://fgcz.github.io/prolfqua/reference/merge_contrasts_results.md),
[`prolfqua_analysis_methods`](https://fgcz.github.io/prolfqua/reference/prolfqua_analysis_methods.md),
[`register_facade()`](https://fgcz.github.io/prolfqua/reference/register_facade.md)

## Examples

``` r
d2 <- sim_lfq_data(design = "two_factor", n_proteins = 50, with_missing = FALSE)
#> `protein_Id`: columns `proteinID`, `idtype2` united with separator '~'.
#> creating sampleName from file_name column
#> build_lfqdata: dropped 6 unconfigured columns: average_prot_abundance, sd, group, mean, N, Replicate.
lfq2 <- LFQData$new(d2$data, d2$config)
mod_both <- build_model(lfq2, "~ Treatment + Background", method = "lm")
mod_treatment <- build_model(lfq2, "~ Treatment", method = "lm")
res <- nested_model_test(mod_both, mod_treatment)
head(res)
#> # A tibble: 6 × 7
#> # Record:   4 steps; 0 failures and 0 other events; see settings() and
#> #   provenance()
#>   protein_Id  test  statistic   df1   df2 p.value   FDR
#>   <chr>       <chr>     <dbl> <dbl> <dbl>   <dbl> <dbl>
#> 1 0EfVhX~7161 F        0.123      1  27.7   0.729 0.911
#> 2 0m5WN4~3543 F        1.39       1  27.7   0.248 0.516
#> 3 76k03k~9735 F        0.0688     1  27.7   0.795 0.915
#> 4 7QuTub~5556 F        0.0320     1  27.7   0.859 0.915
#> 5 7cbcrd~0495 F        0.409      1  27.7   0.528 0.764
#> 6 7soopj~3451 F        0.978      1  27.7   0.331 0.614
utils::tail(settings(res), 1)$args[[1]]$reference
#> [1] "F(df1, df2), df2 = residual df + df.prior (moderated)"
# without `reduced`: does any fixed effect differ from zero?
head(nested_model_test(mod_both))
#> # A tibble: 6 × 7
#> # Record:   4 steps; 0 failures and 0 other events; see settings() and
#> #   provenance()
#>   protein_Id  test  statistic   df1   df2   p.value      FDR
#>   <chr>       <chr>     <dbl> <dbl> <dbl>     <dbl>    <dbl>
#> 1 0EfVhX~7161 F        0.501      2  27.7 0.611     0.711   
#> 2 0m5WN4~3543 F       17.2        2  27.7 0.0000142 0.000142
#> 3 76k03k~9735 F        0.0938     2  27.7 0.911     0.949   
#> 4 7QuTub~5556 F        1.38       2  27.7 0.268     0.429   
#> 5 7cbcrd~0495 F        1.39       2  27.7 0.267     0.429   
#> 6 7soopj~3451 F        0.527      2  27.7 0.596     0.710   
hist(res$p.value, breaks = 20)

# Does a random peptide effect improve the fit?
pep <- sim_lfq_data(level = "peptide", n_proteins = 10, with_missing = FALSE)
#> `protein_Id`: columns `proteinID`, `idtype2` united with separator '~'.
#> creating sampleName from file_name column
#> build_lfqdata: dropped 6 unconfigured columns: average_prot_abundance, sd, avg_peptide_abd, mean, N, Replicate.
lfq_pep <- LFQData$new(pep$data, pep$config)
mod_lmer <- build_model(lfq_pep, "~ group_ + (1 | peptide_Id)", method = "lmer")
#> Warning: build_model: 4 fit failed (e.g. 7cbcrd~5725, 9VUkAq~4703, CGzoYe~2147, DoWup2~5896): Error: grouping factors must have > 1 sampled level
#> See provenance().
mod_lm <- build_model(lfq_pep, "~ group_", method = "lm")
head(nested_model_test(mod_lmer, mod_lm))
#> nested_model_test: 4 features not tested (e.g. 7cbcrd~5725, 9VUkAq~4703, CGzoYe~2147, DoWup2~5896): one of the models has no fit
#> See provenance().
#> # A tibble: 6 × 7
#> # Record:   4 steps; 1 failures and 1 other events; see settings() and
#> #   provenance()
#>   protein_Id  test         statistic   df1   df2   p.value       FDR
#>   <chr>       <chr>            <dbl> <dbl> <dbl>     <dbl>     <dbl>
#> 1 0EfVhX~0087 LRT_boundary   51.9        1    NA  2.97e-13  4.46e-13
#> 2 7cbcrd~5725 LRT_boundary   NA         NA    NA NA        NA       
#> 3 9VUkAq~4703 LRT_boundary   NA         NA    NA NA        NA       
#> 4 BEJI92~5282 LRT_boundary    0.0206     1    NA  4.43e- 1  4.43e- 1
#> 5 CGzoYe~2147 LRT_boundary   NA         NA    NA NA        NA       
#> 6 DoWup2~5896 LRT_boundary   NA         NA    NA NA        NA       
```
