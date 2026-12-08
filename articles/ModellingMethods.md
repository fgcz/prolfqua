# All modelling methods at a glance

## Purpose

[`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md)
selects the model with its `method` argument. This vignette runs every
method listed by
[`list_facades()`](https://fgcz.github.io/prolfqua/reference/list_facades.md)
on one small simulated dataset and shows one line of output per method.
Plots and a discussion of the methods are in the article [Comparing
modelling methods on one
dataset](https://fgcz.github.io/prolfqua/articles/ComparingMethods.html).

![build_contrast_analysis() is a factory: the method key selects the
model, and every model rolls out with the same
interface.](../reference/figures/prolfqua_factory.png)

build_contrast_analysis() is a factory: the method key selects the
model, and every model rolls out with the same interface.

## Data

We simulate peptide intensities for 20 proteins in three groups and
compare group `A` with the control.

``` r
library(prolfqua)
sim <- sim_lfq_data(level = "peptide", n_proteins = 20, seed = 42)
lfq_peptide <- LFQData$new(sim$data, sim$config)
lfq_protein <- lfq_peptide$get_aggregator()$aggregate()
lfq_limpa <- lfq_peptide$get_aggregator("limpa", prefix = "protein")$aggregate()
contrasts <- c(A_vs_Ctrl = "group_A - group_Ctrl")
```

Each method declares the input it needs:

- `aggregated`: protein-level input, here `lfq_protein` aggregated with
  median polish. `limpa` takes `lfq_limpa`, aggregated by
  `AggregateLimpa`, which adds the per-protein standard errors it needs.
- `nested`: peptide-level input, `lfq_peptide`. The method models the
  peptides and reports protein-level contrasts.

## Fit all methods

``` r
facades <- list_facades()
input_for <- function(method) {
  if (method == "limpa") {
    return(lfq_limpa)
  }
  if (facades[[method]]$needs == "nested") lfq_peptide else lfq_protein
}
model_for <- function(method) {
  if (method == "lmer_nested") "~ group_ + (1 | peptide_Id) + (1 | sampleName)" else "~ group_"
}
analyses <- lapply(names(facades), function(method) {
  build_contrast_analysis(input_for(method), model_for(method), contrasts, method = method)
})
#> Warning: build_model: 8 fit failed (e.g. 2kfAGV~3196, f0Cvvj~0425, fylZqB~9801, GpgE28~7718, KVkccD~9390, ...): Error: grouping factors must have > 1 sampled level
#> See provenance().
#> Warning: build_model: 1 fit warning (e.g. joOg0p~8820): 'rlm' failed to converge in 20 steps
#> See provenance().
#> Warning: build_model: 1 fit failed (e.g. joOg0p~8820~zzRiJpQz): Error in `contrasts<-`(`*tmp*`, value = contr.funs[1 + isOF[nn]]): contrasts can be applied only to factors with 2 or more levels
#> See provenance().
#> build_model: 1 fit failed (e.g. joOg0p~8820~zzRiJpQz): Error in `contrasts<-`(`*tmp*`, value = contr.funs[1 + isOF[nn]]): contrasts can be applied only to factors with 2 or more levels
#> See provenance().
names(analyses) <- names(facades)
results <- lapply(analyses, function(fa) fa$get_contrasts())
#> Warning: moderated_p_deqms_long: condition messages in 1/1 groups.
#> contrast=A_vs_Ctrl (pseudoinverse used at -0.01585; neighborhood radius 1.6008;
#> reciprocal condition number 0; There are other near singularities as well. 1)
#> Warning: moderated_p_deqms_long: condition messages in 1/1 groups.
#> contrast=A_vs_Ctrl (pseudoinverse used at -0.01585; neighborhood radius 1.6008;
#> reciprocal condition number 0; There are other near singularities as well. 1)
```

The warnings come from single proteins: `lmer_nested` cannot fit a
protein with one peptide, because its random peptide effect needs at
least two; `rlm` stops at its iteration limit for one protein;
`ropeca_nested` cannot fit a peptide observed in one group only; and the
DEqMS moderation reports its note on the variance fit. Each analysis
keeps the other proteins and records the failures, which
[`provenance()`](https://fgcz.github.io/prolfqua/reference/settings.md)
lists:

``` r
provenance(analyses$lmer_nested)[, c("call", "event", "n", "reason")]
#> # A tibble: 4 × 4
#>   call                    event                   n reason                      
#>   <chr>                   <chr>               <int> <chr>                       
#> 1 build_model             fit failed              8 Error: grouping factors mus…
#> 2 build_model             fit singular           12 coefficients not estimable …
#> 3 build_model             responses dropped      84 NA response (missing observ…
#> 4 build_contrast_analysis features not tested     8 absent from contrast A_vs_C…
```

## One line per method

``` r
about <- c(
  lm = "linear model per protein",
  lm_impute = "lm; groups without observations imputed at the limit of detection (LOD)",
  rlm = "robust linear model (MASS::rlm)",
  rfit = "rank-based regression (Rfit)",
  rfit_impute = "rfit with LOD imputation",
  limma = "limma, empirical-Bayes moderated variances",
  limma_impute = "limma with LOD imputation",
  limma_voom = "limma with vooma precision weights",
  limma_voom_impute = "limma_voom with LOD imputation",
  deqms = "limma with DEqMS peptide-count variance moderation",
  deqms_voom = "deqms with vooma precision weights",
  limpa = "limma on limpa DPC-quantified proteins",
  limpa_nested = "limpa, DPC quantification from peptides",
  firth = "Firth logistic regression, protein detection",
  binomial_nested = "quasibinomial model, peptide detection counts",
  binomial_firth_nested = "binomial_nested with Firth bias reduction",
  hurdle_nested = "lm_impute intensity + binomial_firth_nested detection",
  lmer_nested = "mixed model, peptide and sample random effects",
  ropeca_nested = "peptide fold changes summarised per protein (ROPECA)",
  ropecaV2_nested = "ROPECA with an exact, correlation-aware null for the median peptide z-score"
)
overview <- data.frame(
  method = names(results),
  input = vapply(facades, function(x) x$needs, character(1)),
  proteins = vapply(results, nrow, integer(1)),
  FDR_lt_0.1 = vapply(results, function(x) sum(x$FDR < 0.1, na.rm = TRUE), integer(1)),
  model = about[names(results)]
)
knitr::kable(overview, row.names = FALSE)
```

| method | input | proteins | FDR_lt_0.1 | model |
|:---|:---|---:|---:|:---|
| binomial_firth_nested | nested | 20 | 0 | binomial_nested with Firth bias reduction |
| binomial_nested | nested | 20 | 0 | quasibinomial model, peptide detection counts |
| deqms | aggregated | 20 | 14 | limma with DEqMS peptide-count variance moderation |
| deqms_voom | aggregated | 20 | 13 | deqms with vooma precision weights |
| firth | aggregated | 20 | 0 | Firth logistic regression, protein detection |
| hurdle_nested | nested | 20 | 14 | lm_impute intensity + binomial_firth_nested detection |
| limma | aggregated | 20 | 14 | limma, empirical-Bayes moderated variances |
| limma_impute | aggregated | 20 | 14 | limma with LOD imputation |
| limma_voom | aggregated | 20 | 14 | limma with vooma precision weights |
| limma_voom_impute | aggregated | 20 | 14 | limma_voom with LOD imputation |
| limpa | aggregated | 20 | 12 | limma on limpa DPC-quantified proteins |
| limpa_nested | nested | 20 | 12 | limpa, DPC quantification from peptides |
| lm | aggregated | 20 | 14 | linear model per protein |
| lm_impute | aggregated | 20 | 14 | lm; groups without observations imputed at the limit of detection (LOD) |
| lmer_nested | nested | 12 | 5 | mixed model, peptide and sample random effects |
| rfit | aggregated | 20 | 14 | rank-based regression (Rfit) |
| rfit_impute | aggregated | 20 | 14 | rfit with LOD imputation |
| rlm | aggregated | 20 | 14 | robust linear model (MASS::rlm) |
| ropeca_nested | nested | 20 | 14 | peptide fold changes summarised per protein (ROPECA) |
| ropecaV2_nested | nested | 20 | 16 | ROPECA with an exact, correlation-aware null for the median peptide z-score |

The detection models (`firth`, `binomial_nested`,
`binomial_firth_nested`) test differences in how often a protein or its
peptides are observed. The simulated data has few missing values, so
they find little.

## Missing values

An `NA` intensity is a missing observation, and the method decides what
happens to it:

- dropped in each per-protein fit: `lm`, `rlm`, `rfit`, `limma`,
  `limma_voom`, `deqms`, `lmer_nested`, `ropeca_nested`
- imputed at the limit of detection where a whole group is missing: the
  `_impute` methods
- modelled as detection: `firth`, `binomial_nested`,
  `binomial_firth_nested`, and `hurdle_nested` together with the
  intensities
- filled from the fitted models after the analysis:
  [`impute_from_model()`](https://fgcz.github.io/prolfqua/reference/impute_from_model.md)

The [`log2()`](https://rdrr.io/r/base/Log.html) transform turns zero
intensities, which mean “not detected”, into `NA`. `Inf`, `-Inf` and
`NaN` intensities, and `NA` in protein, peptide, group or sample
columns, stop the analysis with a classed error.

What happened on the way is recorded:
[`provenance()`](https://fgcz.github.io/prolfqua/reference/settings.md)
of the analysis lists the values set to `NA`, removed rows, failed or
singular fits, missing responses dropped per fit, and the proteins
absent from a contrast with the reason.

## One protein, all methods

All methods return the same columns. Here is the protein with the
smallest `lm` p-value. For the detection models `estimate` is a log odds
ratio, not a log2 fold change. This protein is detected in every sample,
so the detection models report `estimate` 0 and a p-value of 1 or `NaN`.

``` r
top <- results$lm$protein_Id[which.min(results$lm$p.value)]
one <- lapply(results, function(x) x[x$protein_Id == top, c("estimate", "p.value", "FDR")])
one <- dplyr::bind_rows(one, .id = "method")
knitr::kable(one, digits = 3)
```

| method                | estimate | p.value |   FDR |
|:----------------------|---------:|--------:|------:|
| binomial_firth_nested |    0.000 |   1.000 | 1.000 |
| binomial_nested       |    0.000 |   1.000 | 1.000 |
| deqms                 |   -8.679 |   0.000 | 0.000 |
| deqms_voom            |   -8.679 |   0.000 | 0.000 |
| firth                 |    0.000 |   1.000 | 1.000 |
| hurdle_nested         |   -8.679 |   0.000 | 0.000 |
| limma                 |   -8.679 |   0.000 | 0.000 |
| limma_impute          |   -8.679 |   0.000 | 0.000 |
| limma_voom            |   -8.679 |   0.000 | 0.000 |
| limma_voom_impute     |   -8.679 |   0.000 | 0.000 |
| limpa                 |   -4.880 |   0.017 | 0.042 |
| limpa_nested          |   -4.880 |   0.017 | 0.042 |
| lm                    |   -8.679 |   0.000 | 0.000 |
| lm_impute             |   -8.679 |   0.000 | 0.000 |
| lmer_nested           |   -4.903 |   0.001 | 0.003 |
| rfit                  |   -8.535 |   0.000 | 0.000 |
| rfit_impute           |   -8.535 |   0.000 | 0.000 |
| rlm                   |   -8.679 |   0.000 | 0.000 |
| ropeca_nested         |   -9.572 |   0.000 | 0.000 |
| ropecaV2_nested       |   -9.572 |   0.000 | 0.000 |

## Comparing methods

`ContrastsComparison` aligns the results of several methods on protein
and contrast. It shows which protein and contrast pairs each method
estimates (`$coverage()`, `$upset()`) and where the methods contradict
each other at an FDR threshold (`$conflicts()`): significant in opposite
directions, significant in one method but not in another that tested the
pair, or significant in one method and not estimated by another. Results
of other tools can be compared too, as a
[`contrasts_table()`](https://fgcz.github.io/prolfqua/reference/contrasts_table.md)
with a `ContrastConfiguration` that names their columns.

Here one protein has no observations in group `A`: `lm` and `limma`
cannot estimate its contrast, the `_impute` methods estimate it at the
limit of detection.

``` r
protein_data <- lfq_protein$data_long()
gap <- sort(unique(protein_data$protein_Id))[1]
lfq_gap <- lfq_protein$with_data(protein_data[!(protein_data$protein_Id == gap & protein_data$group_ == "A"), ])
methods <- c("lm", "limma", "lm_impute", "limma_impute")
gap_analyses <- lapply(stats::setNames(methods, methods), function(method) {
  build_contrast_analysis(lfq_gap, "~ group_", contrasts, method = method)
})
comparison <- ContrastsComparison$new(gap_analyses, fdr_threshold = 0.1)
knitr::kable(comparison$coverage())
```

| estimated_by                          | pairs |
|:--------------------------------------|------:|
| lm & limma & lm_impute & limma_impute |    19 |
| lm_impute & limma_impute              |     1 |

``` r
conflicts <- comparison$conflicts()
flagged <- conflicts$sign_conflict | conflicts$significance_conflict | conflicts$coverage_conflict
knitr::kable(conflicts[flagged, ])
```

| protein_Id | contrast | up | down | not_significant | not_tested | not_estimated | sign_conflict | significance_conflict | coverage_conflict |
|:---|:---|---:|---:|---:|---:|---:|:---|:---|:---|
| 0CubNR~5740 | A_vs_Ctrl | 0 | 2 | 0 | 0 | 2 | FALSE | FALSE | TRUE |

## Inspecting a fitted analysis

The fitted analysis supports standard R methods.
[`print()`](https://rdrr.io/r/base/print.html) gives the model
specification, fit counts, a one-line record summary and a coefficient
preview without calculating contrasts.
[`summary()`](https://rdrr.io/r/base/summary.html) evaluates the
contrasts and counts estimated, missing and significant results; the
significance defaults are FDR \< 0.05 and absolute effect \> 1.

``` r
analysis <- build_contrast_analysis(lfq_protein, "~ group_", contrasts, method = "lm")
print(analysis)
#> prolfqua analysis: lm ( ContrastsLMFacade )
#> Formula: medpolish ~ group_ 
#> Contrasts: A_vs_Ctrl 
#> Input features: 20 
#> # A tibble: 1 × 6
#>   features fitted failed singular imputed not_converged
#>      <int>  <int>  <int>    <int>   <int>         <int>
#> 1       20     20      0        0       0             0
#> Record: 4 steps; 0 failures and 1 other events; see settings() and provenance() 
#> Coefficient preview:
#> # A tibble: 6 × 5
#>   protein_Id  term        estimate std.error    df
#>   <chr>       <chr>          <dbl>     <dbl> <dbl>
#> 1 0CubNR~5740 (Intercept)    25.2      1.02      9
#> 2 0CubNR~5740 group_B        -2.43     1.4       9
#> 3 0CubNR~5740 group_Ctrl      2.06     1.38      9
#> 4 2kfAGV~3196 (Intercept)    25.2      0.505     8
#> 5 2kfAGV~3196 group_B        -3.43     0.715     8
#> 6 2kfAGV~3196 group_Ctrl     -3.52     0.772     8
summary(analysis)
#> prolfqua analysis summary: lm 
#> Formula: medpolish ~ group_ 
#> # A tibble: 1 × 6
#>   features fitted failed singular imputed not_converged
#>      <int>  <int>  <int>    <int>   <int>         <int>
#> 1       20     20      0        0       0             0
#> # A tibble: 1 × 8
#>   contrast  estimated missing significant    up  down median_sigma median_df
#>   <chr>         <int>   <int>       <int> <int> <int>        <dbl>     <dbl>
#> 1 A_vs_Ctrl        20       0          13     8     5         1.04      12.6
#> Record: 4 steps; 0 failures and 1 other events; see settings() and provenance()
head(coef(analysis))
#> # A tibble: 6 × 5
#>   protein_Id  term        estimate std.error    df
#>   <chr>       <chr>          <dbl>     <dbl> <dbl>
#> 1 0CubNR~5740 (Intercept)    25.2      1.02      9
#> 2 0CubNR~5740 group_B        -2.43     1.40      9
#> 3 0CubNR~5740 group_Ctrl      2.06     1.38      9
#> 4 2kfAGV~3196 (Intercept)    25.2      0.505     8
#> 5 2kfAGV~3196 group_B        -3.43     0.715     8
#> 6 2kfAGV~3196 group_Ctrl     -3.52     0.772     8
head(vcov(analysis))
#> # A tibble: 6 × 4
#>   protein_Id  term        term2       covariance
#>   <chr>       <chr>       <chr>            <dbl>
#> 1 0CubNR~5740 (Intercept) (Intercept)       1.03
#> 2 0CubNR~5740 group_B     (Intercept)      -1.03
#> 3 0CubNR~5740 group_Ctrl  (Intercept)      -1.03
#> 4 0CubNR~5740 (Intercept) group_B          -1.03
#> 5 0CubNR~5740 group_B     group_B           1.97
#> 6 0CubNR~5740 group_Ctrl  group_B           1.03
head(confint(analysis))
#> # A tibble: 6 × 7
#>   protein_Id  term        estimate std.error    df conf.low conf.high
#>   <chr>       <chr>          <dbl>     <dbl> <dbl>    <dbl>     <dbl>
#> 1 0CubNR~5740 (Intercept)    25.2      1.02      9    23.0     27.5  
#> 2 0CubNR~5740 group_B        -2.43     1.40      9    -5.61     0.743
#> 3 0CubNR~5740 group_Ctrl      2.06     1.38      9    -1.05     5.17 
#> 4 2kfAGV~3196 (Intercept)    25.2      0.505     8    24.0     26.4  
#> 5 2kfAGV~3196 group_B        -3.43     0.715     8    -5.08    -1.78 
#> 6 2kfAGV~3196 group_Ctrl     -3.52     0.772     8    -5.30    -1.74
formula(analysis)
#> medpolish ~ group_
#> <environment: 0x6334e0c4f778>
head(nobs(analysis))
#> # A tibble: 6 × 2
#>   protein_Id   nobs
#>   <chr>       <dbl>
#> 1 0CubNR~5740    12
#> 2 2kfAGV~3196    11
#> 3 2yQxtd~5011    12
#> 4 5VOuRp~9970    12
#> 5 DOwxjj~3330    12
#> 6 DTCi0N~1198    12
head(fitted(analysis))
#> # A tibble: 6 × 6
#>   protein_Id  sampleName group_ response fitted imputed
#>   <chr>       <chr>      <chr>     <dbl>  <dbl> <lgl>  
#> 1 0CubNR~5740 A_V1       A          28.5   25.2 FALSE  
#> 2 0CubNR~5740 A_V2       A          25.0   25.2 FALSE  
#> 3 0CubNR~5740 A_V3       A          21.6   25.2 FALSE  
#> 4 0CubNR~5740 A_V4       A          27.9   25.2 FALSE  
#> 5 0CubNR~5740 B_V1       B          23.9   22.8 FALSE  
#> 6 0CubNR~5740 B_V2       B          24.2   22.8 FALSE
head(residuals(analysis))
#> # A tibble: 6 × 6
#>   protein_Id  sampleName group_ response residual imputed
#>   <chr>       <chr>      <chr>     <dbl>    <dbl> <lgl>  
#> 1 0CubNR~5740 A_V1       A          28.5    3.21  FALSE  
#> 2 0CubNR~5740 A_V2       A          25.0   -0.262 FALSE  
#> 3 0CubNR~5740 A_V3       A          21.6   -3.62  FALSE  
#> 4 0CubNR~5740 A_V4       A          27.9    2.60  FALSE  
#> 5 0CubNR~5740 B_V1       B          23.9    1.12  FALSE  
#> 6 0CubNR~5740 B_V2       B          24.2    1.39  FALSE
plot(analysis)
```

![](ModellingMethods_files/figure-html/inspect-analysis-1.png)

``` r
plot(analysis, type = "volcano")
```

![](ModellingMethods_files/figure-html/inspect-analysis-2.png)

## The record of an analysis

Every result keeps a record of how it was produced.
[`settings()`](https://fgcz.github.io/prolfqua/reference/settings.md)
lists the steps, one row per call from the data object on, with the
arguments and package versions;
[`provenance()`](https://fgcz.github.io/prolfqua/reference/settings.md)
lists the problems and dropped items, each with the step that recorded
it.
[`write_record()`](https://fgcz.github.io/prolfqua/reference/write_record.md)
writes both as JSON, in the format described by the schema in
`inst/schema/`.

``` r
settings(analysis)[, c("call", "args")]
#> # A tibble: 4 × 2
#>   call                    args            
#>   <chr>                   <list>          
#> 1 LFQData$new             <named list [2]>
#> 2 aggregate               <named list [2]>
#> 3 build_model             <named list [5]>
#> 4 build_contrast_analysis <named list [4]>
provenance(analysis)[, c("call", "event", "n", "reason")]
#> # A tibble: 1 × 4
#>   call        event                 n reason                                    
#>   <chr>       <chr>             <int> <chr>                                     
#> 1 build_model responses dropped    22 NA response (missing observation) left ou…
record_file <- write_record(analysis, tempfile(fileext = ".json"))
names(jsonlite::read_json(record_file))
#> [1] "schema_version" "steps"          "events"
```

Coefficient tables describe the fitted model; requested comparisons
remain available through `analysis$get_contrasts()`. Confidence
intervals are Wald t intervals, with moderated standard errors and
degrees of freedom for limma and normal Wald intervals for the Firth
logistic backend. ROPECA coefficient tables are keyed by protein and
peptide because those methods fit peptide-level models.

[`vcov()`](https://rdrr.io/r/stats/vcov.html) returns the coefficient
covariance as a long table keyed by feature, `term` and `term2`.
LOD-refitted models use their borrowed covariance; matrix models use the
moderated variance and each feature’s weighted design. The default plot
shows observed responses and fitted group means with confidence
intervals for the six features with the smallest FDR in the first
contrast. Select other features with
`plot(analysis, feature = top, level = 0.9)`. Points and intervals share
the modelled response scale; detection models show probabilities, and
mixed models use fixed-effect means with Satterthwaite intervals. For
multiple factors, the plotted means correspond to factor combinations.
ROPECA plots have one panel per peptide of each selected protein.
Volcano and MA plots remain available through `type = "volcano"` and
`type = "ma"`; combined hurdle analyses default to volcano and require
selecting an intensity or detection component for a fitted plot.

The modelling call retains its input, and the fitted-value and residual
accessors retain observed modelled responses. Internal child-feature
aggregation and detection encoding have no inverse. Preceding LFQData
transformations retain their original input columns; they are not
recorded as a new transformation-history object. See
[`?build_contrast_analysis`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md)
for the affected methods and output scales.

Fitted values and residuals retain sample, factor and available
child-feature identifiers. They include observed responses from
successful fits and a feature-level `imputed` flag; rows filled during
LOD imputation are excluded. The values use the fitting scale: log2
intensity here, and probabilities for detection models. Binomial
detection responses are the adjusted proportions used in fitting;
response residuals equal response minus fitted probability.
[`nobs()`](https://rdrr.io/r/stats/nobs.html) excludes imputed
observations.

Hurdle results combine two fitted models. Their print, summary and plot
methods describe the combined analysis; use
`analysis$contrast$intensity` or `analysis$contrast$detection` for
coefficients, formula, observation counts, fitted values and residuals.

## Session info

``` r
sessionInfo()
#> R version 4.6.2 (2026-10-29)
#> Platform: x86_64-pc-linux-gnu
#> Running under: Ubuntu 26.04.1 LTS
#> 
#> Matrix products: default
#> BLAS:   /usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3 
#> LAPACK: /usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.32.so;  LAPACK version 3.12.0
#> 
#> locale:
#>  [1] LC_CTYPE=C.UTF-8       LC_NUMERIC=C           LC_TIME=C.UTF-8       
#>  [4] LC_COLLATE=C.UTF-8     LC_MONETARY=C.UTF-8    LC_MESSAGES=C.UTF-8   
#>  [7] LC_PAPER=C.UTF-8       LC_NAME=C              LC_ADDRESS=C          
#> [10] LC_TELEPHONE=C         LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C   
#> 
#> time zone: UTC
#> tzcode source: system (glibc)
#> 
#> attached base packages:
#> [1] stats     graphics  grDevices utils     datasets  methods   base     
#> 
#> other attached packages:
#> [1] prolfqua_1.17.1  BiocStyle_2.40.0
#> 
#> loaded via a namespace (and not attached):
#>  [1] gtable_0.3.6           xfun_0.63              bslib_0.12.0          
#>  [4] ggplot2_4.0.5          formula.tools_1.7.1    htmlwidgets_1.6.4     
#>  [7] ggrepel_0.9.8          lattice_0.23-1         limpa_1.4.2           
#> [10] numDeriv_2016.8-1.1    Rdpack_2.6.6           vctrs_0.7.3           
#> [13] tools_4.6.2            generics_0.1.4         tibble_3.3.1          
#> [16] pkgconfig_2.0.3        Matrix_1.7-6           data.table_1.18.6.1   
#> [19] RColorBrewer_1.1-3     S7_1.0.1               desc_1.4.3            
#> [22] lifecycle_1.0.5        compiler_4.6.2         farver_2.1.2          
#> [25] stringr_1.6.0          textshaping_1.1.0      progress_1.2.3        
#> [28] statmod_1.5.2          lmerTest_3.2-1         htmltools_0.5.9       
#> [31] sass_0.5.0             yaml_2.3.12            mice_3.20.0           
#> [34] nloptr_2.2.1           pillar_1.11.1          pkgdown_2.2.1         
#> [37] crayon_1.5.3           jquerylib_0.1.4        tidyr_1.3.2           
#> [40] MASS_7.3-66            cachem_1.1.0           limma_3.68.5          
#> [43] reformulas_0.4.4       boot_1.3-32            rpart_4.1.27          
#> [46] nlme_3.1-171           tidyselect_1.2.1       digest_0.6.39         
#> [49] stringi_1.8.9          dplyr_1.2.1            purrr_1.2.2           
#> [52] bookdown_0.48          labeling_0.4.3         splines_4.6.2         
#> [55] operator.tools_1.6.3.1 Rfit_0.27.0            fastmap_1.2.0         
#> [58] grid_4.6.2             cli_3.6.6              magrittr_2.0.5        
#> [61] utf8_1.2.6             broom_1.0.13           withr_3.0.3           
#> [64] prettyunits_1.2.0      scales_1.4.0           backports_1.5.1       
#> [67] logistf_1.26.1         rmarkdown_2.32         lme4_2.1-0            
#> [70] nnet_7.3-21            otel_0.3.0             ragg_1.5.2            
#> [73] hms_1.1.4              evaluate_1.0.5         knitr_1.52            
#> [76] rbibutils_2.4.1        mgcv_1.9-4             rlang_1.3.0           
#> [79] Rcpp_1.1.2             glue_1.8.1             BiocManager_1.30.27   
#> [82] minqa_1.2.8            jsonlite_2.0.0         R6_2.6.1              
#> [85] systemfonts_1.3.5      fs_2.1.0
```
