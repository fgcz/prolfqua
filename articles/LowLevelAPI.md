# Per-protein models and coefficient weights

## Purpose

[`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md)
fits one model per protein and computes the contrasts from it.
[`build_model()`](https://fgcz.github.io/prolfqua/reference/build_model.md)
fits the same per-protein models without contrasts, for their
coefficients and model comparisons. This article shows both, and how a
contrast string becomes weights on the model coefficients. For analyses,
use
[`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md).

``` r
library(prolfqua)
sim <- sim_lfq_data(n_proteins = 100, seed = 1234)
lfq <- LFQData$new(sim$data, sim$config)
contrasts <- c(AvsC = "group_A - group_Ctrl", BvsC = "group_B - group_Ctrl")
```

## The models behind a facade

The `lm` method of
[`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md)
weights each protein intensity by its number of peptides, the column
`lfq$nr_children_col()`.
[`build_model()`](https://fgcz.github.io/prolfqua/reference/build_model.md)
with the same weights fits the same models:

``` r
fa <- build_contrast_analysis(lfq, "~ group_", contrasts, method = "lm")
mod <- build_model(lfq, "~ group_", method = "lm", weights = lfq$nr_children_col())
all.equal(fa$model$get_coefficients(), mod$get_coefficients())
```

    ## [1] TRUE

The facade keeps its intermediate objects: `fa$model` is the model,
`fa$contrast` the moderated contrasts.

## Inspecting the models

`mod$model_df` holds one row per protein with its fitted model and fit
diagnostics.

``` r
mod$model_df |>
  dplyr::select(protein_Id, has_model_fit, is_singular, nr_coef_not_NA, sigma, df.residual) |>
  head()
```

    ## # A tibble: 6 × 6
    ## # Groups:   protein_Id [6]
    ##   protein_Id  has_model_fit is_singular nr_coef_not_NA sigma df.residual
    ##   <chr>       <lgl>         <lgl>                <int> <dbl>       <dbl>
    ## 1 0EfVhX~3967 TRUE          FALSE                    3 1.40            7
    ## 2 0m5WN4~6025 TRUE          FALSE                    3 2.74            8
    ## 3 0YSKpy~2865 TRUE          FALSE                    3 1.33            8
    ## 4 3QLHfm~8938 TRUE          FALSE                    3 0.907           9
    ## 5 3QYop0~7543 TRUE          FALSE                    3 2.38            9
    ## 6 76k03k~7094 TRUE          FALSE                    3 2.28            9

The F-test per protein of whether the groups differ at all, against the
intercept-only model, and the distribution of its FDR:

``` r
group_test <- nested_model_test(mod)
head(group_test)
```

    ## # A tibble: 6 × 7
    ## # Record:   4 steps; 0 failures and 4 other events; see settings() and
    ## #   provenance()
    ##   protein_Id  test  statistic   df1   df2     p.value       FDR
    ##   <chr>       <chr>     <dbl> <dbl> <dbl>       <dbl>     <dbl>
    ## 1 0EfVhX~3967 F         4.87      2  12.6 0.0270      0.106    
    ## 2 0m5WN4~6025 F        49.7       2  13.6 0.000000550 0.0000118
    ## 3 0YSKpy~2865 F         0.197     2  13.6 0.824       0.868    
    ## 4 3QLHfm~8938 F         2.15      2  14.6 0.151       0.386    
    ## 5 3QYop0~7543 F         2.88      2  14.6 0.0884      0.289    
    ## 6 76k03k~7094 F         1.22      2  14.6 0.324       0.621

``` r
hist(group_test$FDR, breaks = 20, main = NULL, xlab = "FDR")
```

![FDR of the per-protein F-test against the intercept-only
model.](LowLevelAPI_files/figure-html/anova-1.png)

FDR of the per-protein F-test against the intercept-only model.

The model coefficients:

``` r
head(mod$get_coefficients())
```

    ## # A tibble: 6 × 9
    ## # Groups:   protein_Id [2]
    ##   protein_Id  term       estimate std.error    df statistic  p.value is_singular
    ##   <chr>       <chr>         <dbl>     <dbl> <int>     <dbl>    <dbl> <lgl>      
    ## 1 0EfVhX~3967 (Intercep…    22.0      0.494     7     44.5  7.53e-10 FALSE      
    ## 2 0EfVhX~3967 group_B       -2.39     0.755     7     -3.17 1.57e- 2 FALSE      
    ## 3 0EfVhX~3967 group_Ctrl    -1.37     0.755     7     -1.82 1.12e- 1 FALSE      
    ## 4 0m5WN4~6025 (Intercep…    16.9      0.599     8     28.2  2.68e- 9 FALSE      
    ## 5 0m5WN4~6025 group_B        6.58     0.792     8      8.31 3.32e- 5 FALSE      
    ## 6 0m5WN4~6025 group_Ctrl     3.04     0.792     8      3.84 4.96e- 3 FALSE      
    ## # ℹ 1 more variable: nr_coef <int>

[`build_model()`](https://fgcz.github.io/prolfqua/reference/build_model.md)
fits other models per protein with its `method` argument, e.g. a robust
linear model:

``` r
mod_rlm <- build_model(lfq, "~ group_", method = "rlm")
```

    ## Warning: build_model: 7 fit warning (e.g. bzNYQZ~9486, cnCfON~9769, LMQBev~8107, McjZyZ~3638, oXGLMQ~9289, ...): 'rlm' failed to converge in 20 steps
    ## See provenance().

``` r
head(mod_rlm$get_coefficients())
```

    ## # A tibble: 6 × 9
    ## # Groups:   protein_Id [2]
    ##   protein_Id  term        estimate std.error    df statistic p.value is_singular
    ##   <chr>       <chr>          <dbl>     <dbl> <dbl>     <dbl>   <dbl> <lgl>      
    ## 1 0EfVhX~3967 (Intercept)    21.9      0.394  5.98     55.6  2.39e-9 FALSE      
    ## 2 0EfVhX~3967 group_B        -2.29     0.601  5.98     -3.81 8.94e-3 FALSE      
    ## 3 0EfVhX~3967 group_Ctrl     -1.27     0.601  5.98     -2.11 7.91e-2 FALSE      
    ## 4 0m5WN4~6025 (Intercept)    16.9      0.606  7.71     27.9  5.03e-9 FALSE      
    ## 5 0m5WN4~6025 group_B         6.72     0.802  7.71      8.38 3.87e-5 FALSE      
    ## 6 0m5WN4~6025 group_Ctrl      3.04     0.802  7.71      3.79 5.67e-3 FALSE      
    ## # ℹ 1 more variable: nr_coef <int>

## From a formula to coefficient weights

[`build_lfqdata()`](https://fgcz.github.io/prolfqua/reference/build_lfqdata.md)
treats configured predictors as categorical labels. It converts numeric
predictors and ordered factors to character too, so ordered levels and
numeric slopes are not retained by that route. It builds the configured
identifiers and retains the analysis columns; other columns and their
attributes are discarded. The names in `config$factors` are the
predictor names used in the formula. Method keys, predictor names and
contrast names are case sensitive.

R normally uses treatment coding (`options("contrasts")`): an intercept
for the reference group and one coefficient per other level. Character
predictors are sorted, so here `group_A` is the reference. The design
and the coefficients of the first protein:

``` r
fit <- fa$model$model_df$linear_model[[1]]
unique(model.matrix(fit))
```

    ##    (Intercept) group_B group_Ctrl
    ## 1            1       0          0
    ## 5            1       1          0
    ## 10           1       0          1

``` r
coef(fit)
```

    ## (Intercept)     group_B  group_Ctrl 
    ##   21.994705   -2.390970   -1.372319

A contrast string refers to group means, not to coefficients.
`fa$contrast$get_linfct()` shows the weights on the coefficients that
each contrast becomes; the `avg_` rows are the mean of the two groups
compared. Because A is the reference, `AvsC` is minus the `group_Ctrl`
coefficient. The weights times the coefficients give the estimates in
`get_contrasts()`:

``` r
weights <- fa$contrast$get_linfct()
weights
```

    ##          (Intercept) group_B group_Ctrl
    ## AvsC               0     0.0       -1.0
    ## BvsC               0     1.0       -1.0
    ## avg_AvsC           1     0.0        0.5
    ## avg_BvsC           1     0.5        0.5

``` r
drop(weights %*% coef(fit))
```

    ##      AvsC      BvsC  avg_AvsC  avg_BvsC 
    ##  1.372319 -1.018651 21.308545 20.113060

``` r
dplyr::filter(fa$get_contrasts(), protein_Id == fa$model$model_df$protein_Id[1])[, c("contrast", "estimate")]
```

    ## # A tibble: 2 × 2
    ##   contrast estimate
    ##   <chr>       <dbl>
    ## 1 AvsC         1.37
    ## 2 BvsC        -1.02

If another level were the reference, the coefficients and the weights
would change, but each contrast of group means would estimate the same
difference.

### Two factors and their interaction

`~ Treatment * Background` expands to
`~ Treatment + Background + Treatment:Background`. With two levels per
factor its four columns are the intercept, the Treatment effect at the
reference Background, the Background effect at the reference Treatment,
and their interaction.

A factor level such as `TreatmentB` stands for the mean over the cells
with that level, each cell weighted equally; a cell such as
`` `TreatmentB:BackgroundX` `` stands for one cell (quote cell names
with backticks because they contain a colon). A contrast may refer to
earlier contrasts by name, here to give the interaction: the change of
the B-vs-A difference between the two backgrounds.

``` r
sim2 <- sim_lfq_data(design = "two_factor", n_proteins = 50, seed = 1234)
lfq2 <- LFQData$new(sim2$data, sim2$config)
contrasts2 <- c(
  B_vs_A = "TreatmentB - TreatmentA",
  B_vs_A_at_X = "`TreatmentB:BackgroundX` - `TreatmentA:BackgroundX`",
  B_vs_A_at_Z = "`TreatmentB:BackgroundZ` - `TreatmentA:BackgroundZ`",
  interaction = "B_vs_A_at_Z - B_vs_A_at_X"
)
fa2 <- build_contrast_analysis(lfq2, "~ Treatment * Background", contrasts2, method = "lm")
fit2 <- fa2$model$model_df$linear_model[[1]]
unique(model.matrix(fit2))
```

    ##    (Intercept) TreatmentB BackgroundZ TreatmentB:BackgroundZ
    ## 1            1          0           0                      0
    ## 5            1          1           0                      0
    ## 9            1          1           1                      1
    ## 13           1          0           1                      0

``` r
weights2 <- fa2$contrast$get_linfct()
weights2[!startsWith(rownames(weights2), "avg_"), ]
```

    ##             (Intercept) TreatmentB BackgroundZ TreatmentB:BackgroundZ
    ## B_vs_A                0          1           0                    0.5
    ## B_vs_A_at_X           0          1           0                    0.0
    ## B_vs_A_at_Z           0          1           0                    1.0
    ## interaction           0          0           0                    1.0

``` r
drop(weights2 %*% coef(fit2))[names(contrasts2)]
```

    ##      B_vs_A B_vs_A_at_X B_vs_A_at_Z interaction 
    ##  -0.4088817  -2.1299824   1.3122189   3.4422013

``` r
dplyr::filter(fa2$get_contrasts(), protein_Id == fa2$model$model_df$protein_Id[1])[, c("contrast", "estimate")]
```

    ## # A tibble: 4 × 2
    ##   contrast    estimate
    ##   <chr>          <dbl>
    ## 1 B_vs_A        -0.409
    ## 2 B_vs_A_at_X   -2.13 
    ## 3 B_vs_A_at_Z    1.31 
    ## 4 interaction    3.44

The weights assume categorical predictors and the usual intercept-based
coding; they do not give marginal means for continuous covariates or
other contrast codings. When a protein lacks a factor combination, a
contrast that needs a coefficient the protein cannot estimate is `NA`
for that protein;
[`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md)
rejects a group that is absent from the whole dataset.

## Adding a backend

A facade class wraps the model and contrasts of one method; the example
of `ContrastsFacadeBase` shows one.
[`register_facade()`](https://fgcz.github.io/prolfqua/reference/register_facade.md)
adds it to the registry, after which
`build_contrast_analysis(method = ...)` finds it.
[`list_facades()`](https://fgcz.github.io/prolfqua/reference/list_facades.md)
shows the registry:

``` r
names(list_facades())
```

    ##  [1] "binomial_firth_nested" "binomial_nested"       "deqms"                
    ##  [4] "deqms_voom"            "firth"                 "hurdle_nested"        
    ##  [7] "limma"                 "limma_impute"          "limma_voom"           
    ## [10] "limma_voom_impute"     "limpa"                 "limpa_nested"         
    ## [13] "lm"                    "lm_impute"             "lmer_nested"          
    ## [16] "rfit"                  "rfit_impute"           "rlm"                  
    ## [19] "ropeca_nested"         "ropecaV2_nested"

## Session Info

``` r
sessionInfo()
```

    ## R version 4.6.2 (2026-10-29)
    ## Platform: x86_64-pc-linux-gnu
    ## Running under: Ubuntu 26.04.1 LTS
    ## 
    ## Matrix products: default
    ## BLAS:   /usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3 
    ## LAPACK: /usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.32.so;  LAPACK version 3.12.0
    ## 
    ## locale:
    ##  [1] LC_CTYPE=C.UTF-8       LC_NUMERIC=C           LC_TIME=C.UTF-8       
    ##  [4] LC_COLLATE=C.UTF-8     LC_MONETARY=C.UTF-8    LC_MESSAGES=C.UTF-8   
    ##  [7] LC_PAPER=C.UTF-8       LC_NAME=C              LC_ADDRESS=C          
    ## [10] LC_TELEPHONE=C         LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C   
    ## 
    ## time zone: UTC
    ## tzcode source: system (glibc)
    ## 
    ## attached base packages:
    ## [1] stats     graphics  grDevices utils     datasets  methods   base     
    ## 
    ## other attached packages:
    ## [1] prolfqua_1.24.0
    ## 
    ## loaded via a namespace (and not attached):
    ##  [1] utf8_1.2.6         sass_0.5.0         generics_0.1.4     tidyr_1.3.2       
    ##  [5] stringi_1.8.9      hms_1.1.4          digest_0.6.39      magrittr_2.0.5    
    ##  [9] evaluate_1.0.5     grid_4.6.2         RColorBrewer_1.1-3 fastmap_1.2.0     
    ## [13] jsonlite_2.0.0     ggrepel_0.9.8      progress_1.2.3     limma_3.68.5      
    ## [17] purrr_1.2.2        scales_1.4.0       textshaping_1.1.0  jquerylib_0.1.4   
    ## [21] cli_3.6.6          rlang_1.3.0        crayon_1.5.3       withr_3.0.3       
    ## [25] cachem_1.1.0       yaml_2.3.12        otel_0.3.0         tools_4.6.2       
    ## [29] dplyr_1.2.1        ggplot2_4.0.5      vctrs_0.7.3        R6_2.6.1          
    ## [33] lifecycle_1.0.5    stringr_1.6.0      fs_2.1.0           htmlwidgets_1.6.4 
    ## [37] MASS_7.3-66        ragg_1.5.2         pkgconfig_2.0.3    desc_1.4.3        
    ## [41] pkgdown_2.2.1      pillar_1.11.1      bslib_0.12.0       gtable_0.3.6      
    ## [45] glue_1.8.1         Rcpp_1.1.2         statmod_1.5.2      systemfonts_1.3.5 
    ## [49] xfun_0.63          tibble_3.3.1       tidyselect_1.2.1   knitr_1.52        
    ## [53] farver_2.1.2       htmltools_0.5.9    rmarkdown_2.32     compiler_4.6.2    
    ## [57] prettyunits_1.2.0  S7_1.0.1
