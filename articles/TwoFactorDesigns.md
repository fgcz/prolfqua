# Two-factor designs

## Purpose

This vignette demonstrates the same
[`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md)
facade workflow on a dataset with two factors (e.g. treatment and
genotype), yielding four subgroups: `C_WT`, `T_WT`, `C_KO`, `T_KO`. We
define contrasts:

- `T_C_gv_WT = T_WT - C_WT`
- `T_C_gv_KO = T_KO - C_KO`
- `WT_KO_comp = T_C_gv_WT - T_C_gv_KO`

We start from simulated two-factor peptide data, derive a single
subgroup factor, and run both protein-input and peptide-input facades
with the same contrast specification. See `ContrastFacades.Rmd` for the
one-factor introduction.

## Simulate two-factor data and encode subgroups

``` r
dd <- sim_lfq_data(
  level = "peptide",
  design = "two_factor",
  n_proteins = 80,
  with_missing = TRUE,
  weight_missing = 1,
  seed = 7
)

cfg_subgroup <- dd$config$clone(deep = TRUE)
data_subgroup <- dd$data |>
  dplyr::mutate(
    Condition = dplyr::recode(Treatment, A = "C", B = "T"),
    Genotype = dplyr::recode(Background, Z = "WT", X = "KO"),
    Subgroup = paste(Condition, Genotype, sep = "_")
  )

cfg_subgroup$factors <- c(Subgroup = "Subgroup")
cfg_subgroup$factor_depth <- 1

lfq_peptide_2f <- LFQData$new(data_subgroup, cfg_subgroup)
lfq_peptide_2f <- transform_lfqdata(lfq_peptide_2f, "log2")

lfq_protein_2f <- lfq_peptide_2f$get_Aggregator()$aggregate()

lfq_peptide_2f$hierarchy_keys()
```

    ## [1] "protein_Id" "peptide_Id"

``` r
lfq_protein_2f$hierarchy_keys()
```

    ## [1] "protein_Id"

``` r
lfq_protein_2f$nr_children_col()
```

    ## [1] "nr_children_protein_Id"

## Define contrasts

``` r
contrasts_2f <- c(
  T_C_gv_WT = "SubgroupT_WT - SubgroupC_WT",
  T_C_gv_KO = "SubgroupT_KO - SubgroupC_KO",
  WT_KO_comp = "T_C_gv_WT - T_C_gv_KO"
)
```

Three contrasts: two within-genotype treatment effects and their
difference (interaction-like comparison).

## Protein-input facades

The following facades require aggregated input. `firth` is included here
because it can be fitted directly on aggregated protein input.

``` r
fa_lm_2f <- build_contrast_analysis(
  lfq_protein_2f,
  "~ Subgroup",
  contrasts_2f,
  method = "lm"
)

fa_limma_2f <- build_contrast_analysis(
  lfq_protein_2f,
  "~ Subgroup",
  contrasts_2f,
  method = "limma"
)

fa_limma_impute_2f <- build_contrast_analysis(
  lfq_protein_2f,
  "~ Subgroup",
  contrasts_2f,
  method = "limma_impute"
)

fa_deqms_2f <- build_contrast_analysis(
  lfq_protein_2f,
  "~ Subgroup",
  contrasts_2f,
  method = "deqms"
)

fa_lm_impute_2f <- build_contrast_analysis(
  lfq_protein_2f,
  "~ Subgroup",
  contrasts_2f,
  method = "lm_impute"
)

fa_firth_protein_2f <- build_contrast_analysis(
  lfq_protein_2f,
  "~ Subgroup",
  contrasts_2f,
  method = "firth"
)
```

Because all protein-input facades share the same interface and report
protein-level contrasts, their outputs can be combined directly.

``` r
# Proteins missing in the baseline lm facade (used to flag rescued proteins)
lm_missing_ids_2f <- fa_lm_2f$get_missing() |>
  dplyr::select(protein_Id, contrast) |>
  dplyr::mutate(rescued = TRUE)

results_protein_2f <- bind_rows(
  fa_lm_2f$get_contrasts(),
  fa_limma_2f$get_contrasts(),
  fa_limma_impute_2f$get_contrasts(),
  fa_lm_impute_2f$get_contrasts(),
  fa_deqms_2f$get_contrasts(),
  fa_firth_protein_2f$get_contrasts()
) |>
  dplyr::select(dplyr::any_of(c(
    "modelName", "estimate_type", "protein_Id", "contrast", "avgAbd", "diff", "FDR",
    "statistic", "std.error", "df", "p.value", "conf.low", "conf.high",
    "sigma"
  ))) |>
  dplyr::left_join(lm_missing_ids_2f, by = c("protein_Id", "contrast")) |>
  dplyr::mutate(
    rescued = dplyr::coalesce(rescued, FALSE),
    significant = FDR < 0.1 & abs(diff) > 0.5
  )
```

    ## Warning: moderated_p_deqms_long: condition messages in 3/3 groups.
    ## contrast=T_C_gv_WT (pseudoinverse used at 1; neighborhood radius 1; reciprocal
    ## condition number 4.7214e-17); contrast=T_C_gv_KO (pseudoinverse used at 1;
    ## neighborhood radius 1; reciprocal condition number 2.9356e-17);
    ## contrast=WT_KO_comp (pseudoinverse used at 1; neighborhood radius 1; reciprocal
    ## condition number 6.0112e-17)

``` r
results_protein_2f |>
  dplyr::count(modelName, name = "n_results")
```

    ## # A tibble: 6 × 2
    ##   modelName    n_results
    ##   <chr>            <int>
    ## 1 deqms              232
    ## 2 firth              240
    ## 3 limma              232
    ## 4 limma_impute       240
    ## 5 lm                 232
    ## 6 lm_impute          240

The `modelName` column is the facade key. For facades that combine
several underlying result types, such as `lm_impute`, the
`estimate_type` column tells you how each row was produced (`observed`
or `lod_imputed`).

``` r
results_protein_2f |>
  dplyr::count(modelName, contrast, estimate_type, name = "n_results")
```

    ## # A tibble: 24 × 4
    ##    modelName    contrast   estimate_type n_results
    ##    <chr>        <chr>      <chr>             <int>
    ##  1 deqms        T_C_gv_KO  observed             79
    ##  2 deqms        T_C_gv_WT  observed             77
    ##  3 deqms        WT_KO_comp observed             76
    ##  4 firth        T_C_gv_KO  observed             80
    ##  5 firth        T_C_gv_WT  observed             80
    ##  6 firth        WT_KO_comp observed             80
    ##  7 limma        T_C_gv_KO  observed             79
    ##  8 limma        T_C_gv_WT  observed             77
    ##  9 limma        WT_KO_comp observed             76
    ## 10 limma_impute T_C_gv_KO  lod_imputed           4
    ## # ℹ 14 more rows

## Protein-level volcano comparison

### Standard facades

``` r
standard_facades_2f <- c("lm", "limma", "deqms")
results_standard_2f <- results_protein_2f |>
  dplyr::filter(modelName %in% standard_facades_2f)

ggplot(results_standard_2f, aes(x = diff, y = -log10(p.value), color = significant)) +
  geom_point(alpha = 0.6, size = 1.5) +
  facet_grid(contrast ~ modelName, scales = "free_y") +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", color = "grey60") +
  geom_hline(yintercept = -log10(0.1), linetype = "dashed", color = "grey60") +
  scale_color_manual(values = c(`TRUE` = "firebrick", `FALSE` = "grey70")) +
  labs(x = "log2 fold change", y = "-log10(p.value)", color = "FDR < 0.1\nand |diff| > 0.5") +
  theme_minimal(base_size = 12)
```

![Volcano plots for the standard protein-level facades (lm, limma,
deqms).](TwoFactorDesigns_files/figure-html/volcano_standard_2f-1.png)

Volcano plots for the standard protein-level facades (lm, limma, deqms).

### Imputation and missingness facades

Rescued proteins (missing in plain `lm`) are shown as large red diamonds
so they stand out clearly. This group includes the LOD imputation
facades (`lm_impute`, `limma_impute`) and the firth logistic regression
facade which models missingness directly.

``` r
impute_facades_2f <- c("lm_impute", "limma_impute", "firth")
results_impute_2f <- results_protein_2f |>
  dplyr::filter(modelName %in% impute_facades_2f) |>
  dplyr::mutate(modelName = factor(modelName, levels = impute_facades_2f))

ggplot(results_impute_2f, aes(x = diff, y = -log10(p.value))) +
  geom_point(data = dplyr::filter(results_impute_2f, !rescued),
             aes(color = significant), alpha = 0.5, size = 1.2) +
  geom_point(data = dplyr::filter(results_impute_2f, rescued),
             color = "red", shape = 18, size = 5, alpha = 1) +
  facet_grid(contrast ~ modelName, scales = "free_y") +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", color = "grey60") +
  geom_hline(yintercept = -log10(0.1), linetype = "dashed", color = "grey60") +
  scale_color_manual(values = c(`TRUE` = "firebrick", `FALSE` = "grey70")) +
  labs(x = "log2 fold change", y = "-log10(p.value)", color = "FDR < 0.1\nand |diff| > 0.5") +
  theme_minimal(base_size = 12)
```

![Volcano plots for the imputation and missingness facades. Large red
diamonds mark proteins rescued (missing in plain
lm).](TwoFactorDesigns_files/figure-html/volcano_impute_2f-1.png)

Volcano plots for the imputation and missingness facades. Large red
diamonds mark proteins rescued (missing in plain lm).

## Looking at the strongest protein-level hits

``` r
results_protein_2f |>
  dplyr::group_by(modelName, contrast) |>
  dplyr::slice_min(order_by = p.value, n = 5, with_ties = FALSE) |>
  dplyr::ungroup() |>
  dplyr::select(modelName, estimate_type, contrast, protein_Id, diff, p.value, FDR)
```

    ## # A tibble: 90 × 7
    ##    modelName estimate_type contrast  protein_Id    diff  p.value      FDR
    ##    <chr>     <chr>         <chr>     <chr>        <dbl>    <dbl>    <dbl>
    ##  1 deqms     observed      T_C_gv_KO qc8ZRR~4628  0.628 2.16e-13 1.71e-11
    ##  2 deqms     observed      T_C_gv_KO H7jUye~2322  0.493 2.01e-10 7.94e- 9
    ##  3 deqms     observed      T_C_gv_KO zO74Fn~0389 -0.342 4.69e-10 1.01e- 8
    ##  4 deqms     observed      T_C_gv_KO lRuJ5o~6058  0.542 5.11e-10 1.01e- 8
    ##  5 deqms     observed      T_C_gv_KO uLYRH7~7195  0.588 1.51e- 9 2.35e- 8
    ##  6 deqms     observed      T_C_gv_WT uLYRH7~7195 -0.904 5.36e-11 4.12e- 9
    ##  7 deqms     observed      T_C_gv_WT qc8ZRR~4628  0.420 1.88e-10 7.24e- 9
    ##  8 deqms     observed      T_C_gv_WT HnBvvB~5903  0.335 1.20e- 9 3.07e- 8
    ##  9 deqms     observed      T_C_gv_WT IPV3OT~3010  0.467 2.42e- 9 4.66e- 8
    ## 10 deqms     observed      T_C_gv_WT lCgO3j~8152  0.402 4.22e- 9 6.41e- 8
    ## # ℹ 80 more rows

## Proteins that could not be estimated

Every facade has a `get_missing()` method that returns the protein x
contrast pairs present in the input data but absent from
`get_contrasts()`. This makes it easy to see which proteins each method
fails on and to compare coverage.

``` r
missing_all_2f <- dplyr::bind_rows(
  fa_lm_2f$get_missing() |> dplyr::mutate(facade = "lm"),
  fa_limma_2f$get_missing() |> dplyr::mutate(facade = "limma"),
  fa_limma_impute_2f$get_missing() |> dplyr::mutate(facade = "limma_impute"),
  fa_lm_impute_2f$get_missing() |> dplyr::mutate(facade = "lm_impute"),
  fa_deqms_2f$get_missing() |> dplyr::mutate(facade = "deqms"),
  fa_firth_protein_2f$get_missing() |> dplyr::mutate(facade = "firth")
)
```

    ## Warning: moderated_p_deqms_long: condition messages in 3/3 groups.
    ## contrast=T_C_gv_WT (pseudoinverse used at 1; neighborhood radius 1; reciprocal
    ## condition number 4.7214e-17); contrast=T_C_gv_KO (pseudoinverse used at 1;
    ## neighborhood radius 1; reciprocal condition number 2.9356e-17);
    ## contrast=WT_KO_comp (pseudoinverse used at 1; neighborhood radius 1; reciprocal
    ## condition number 6.0112e-17)

``` r
missing_all_2f |>
  dplyr::count(facade, contrast, name = "n_missing") |>
  knitr::kable(caption = "Number of missing protein x contrast pairs per facade")
```

| facade | contrast   | n_missing |
|:-------|:-----------|----------:|
| deqms  | T_C_gv_KO  |         1 |
| deqms  | T_C_gv_WT  |         3 |
| deqms  | WT_KO_comp |         4 |
| limma  | T_C_gv_KO  |         1 |
| limma  | T_C_gv_WT  |         3 |
| limma  | WT_KO_comp |         4 |
| lm     | T_C_gv_KO  |         1 |
| lm     | T_C_gv_WT  |         3 |
| lm     | WT_KO_comp |         4 |

Number of missing protein x contrast pairs per facade

### Per-sample intensities of the missing proteins

``` r
missing_proteins_2f <- unique(missing_all_2f$protein_Id)

if (length(missing_proteins_2f) > 0) {
  lfq_protein_2f$data_long() |>
    dplyr::filter(protein_Id %in% missing_proteins_2f) |>
    dplyr::select(protein_Id, sampleName,
                  !!rlang::sym(lfq_protein_2f$response())) |>
    tidyr::pivot_wider(names_from = sampleName,
                       values_from = !!rlang::sym(lfq_protein_2f$response())) |>
    knitr::kable(digits = 2, caption = "Per-sample intensities of proteins that could not be estimated")
}
```

| protein_Id | A_V1 | A_V2 | A_V3 | A_V4 | B_V1 | B_V2 | B_V3 | B_V4 | C_V1 | C_V2 | C_V3 | C_V4 | Ctrl_V1 | Ctrl_V2 | Ctrl_V3 | Ctrl_V4 |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| hjVK4f~9433 | NA | NA | 3.88 | NA | 4.42 | 4.35 | 4.28 | 4.29 | NA | NA | NA | NA | NA | 3.68 | NA | 3.86 |
| mVseto~9392 | 4.40 | 4.50 | 4.47 | NA | 4.67 | 4.63 | 4.66 | 4.69 | 4.62 | 4.72 | 4.54 | 4.64 | NA | NA | NA | NA |
| QQg7IC~3558 | 3.98 | NA | NA | 3.83 | 4.34 | 4.31 | 4.36 | 4.31 | 4.38 | 4.31 | NA | 4.41 | NA | NA | NA | NA |
| zvzYsk~2881 | NA | 3.79 | 3.92 | NA | NA | NA | NA | NA | NA | 3.83 | NA | 3.92 | 4.18 | 4.17 | NA | NA |

Per-sample intensities of proteins that could not be estimated

The missing cells (NA) explain why these proteins cannot be estimated —
they lack observations in one or more groups. The `lm_impute` and
`limma_impute` facades re-fit after imputing individual values with the
LOD and borrowing covariance from successful fits. These should have
fewer missing proteins than plain `lm` or `limma`.

### Estimates for the missing proteins from `lm_impute` and `limma_impute`

For proteins that plain `lm` could not estimate, the imputation-based
facades can still produce contrast results. The table below shows these
rescued estimates side by side.

``` r
lm_missing_proteins_2f <- fa_lm_2f$get_missing()$protein_Id |> unique()

if (length(lm_missing_proteins_2f) > 0) {
  rescued_2f <- results_protein_2f |>
    dplyr::filter(
      protein_Id %in% lm_missing_proteins_2f,
      modelName %in% c("lm_impute", "limma_impute")
    ) |>
    dplyr::arrange(protein_Id, contrast, modelName)

  rescued_2f |>
    knitr::kable(
      digits = 3,
      caption = "Contrast estimates from lm_impute and limma_impute for proteins that plain lm could not estimate"
    )
} else {
  cat("All proteins were estimable by plain lm — no rescued estimates to show.")
}
```

| modelName | estimate_type | protein_Id | contrast | avgAbd | diff | FDR | statistic | std.error | df | p.value | conf.low | conf.high | sigma | rescued | significant |
|:---|:---|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---|:---|
| limma_impute | lod_imputed | QQg7IC~3558 | T_C_gv_KO | 4.125 | 0.411 | 0.002 | 5.353 | 0.077 | 8.398 | 0.001 | 0.235 | 0.587 | 0.109 | FALSE | FALSE |
| lm_impute | lod_imputed | QQg7IC~3558 | T_C_gv_KO | 4.125 | 0.411 | 0.001 | 5.648 | 0.073 | 8.380 | 0.000 | 0.245 | 0.578 | 0.103 | FALSE | FALSE |
| limma_impute | lod_imputed | QQg7IC~3558 | T_C_gv_WT | 4.075 | 0.351 | 0.005 | 4.568 | 0.077 | 8.398 | 0.002 | 0.175 | 0.526 | 0.109 | TRUE | FALSE |
| lm_impute | lod_imputed | QQg7IC~3558 | T_C_gv_WT | 4.075 | 0.351 | 0.003 | 4.819 | 0.073 | 8.380 | 0.001 | 0.184 | 0.517 | 0.103 | TRUE | FALSE |
| limma_impute | lod_imputed | QQg7IC~3558 | WT_KO_comp | 0.381 | -0.060 | 0.683 | -0.556 | 0.109 | 8.398 | 0.593 | -0.309 | 0.188 | 0.109 | TRUE | FALSE |
| lm_impute | lod_imputed | QQg7IC~3558 | WT_KO_comp | 0.381 | -0.060 | 0.665 | -0.586 | 0.103 | 8.380 | 0.573 | -0.296 | 0.175 | 0.103 | TRUE | FALSE |
| limma_impute | lod_imputed | hjVK4f~9433 | T_C_gv_KO | 4.118 | 0.435 | 0.003 | 5.705 | 0.076 | 6.398 | 0.001 | 0.251 | 0.620 | 0.108 | FALSE | FALSE |
| lm_impute | lod_imputed | hjVK4f~9433 | T_C_gv_KO | 4.118 | 0.435 | 0.002 | 5.954 | 0.073 | 6.380 | 0.001 | 0.259 | 0.612 | 0.103 | FALSE | FALSE |
| limma_impute | lod_imputed | hjVK4f~9433 | T_C_gv_WT | 3.900 | 0.000 | 1.000 | 0.000 | 0.076 | 6.398 | 1.000 | -0.184 | 0.184 | 0.108 | TRUE | FALSE |
| lm_impute | lod_imputed | hjVK4f~9433 | T_C_gv_WT | 3.900 | 0.000 | 1.000 | 0.000 | 0.073 | 6.380 | 1.000 | -0.176 | 0.176 | 0.103 | TRUE | FALSE |
| limma_impute | lod_imputed | hjVK4f~9433 | WT_KO_comp | 0.218 | -0.435 | 0.015 | -4.034 | 0.108 | 6.398 | 0.006 | -0.696 | -0.175 | 0.108 | TRUE | FALSE |
| lm_impute | lod_imputed | hjVK4f~9433 | WT_KO_comp | 0.218 | -0.435 | 0.013 | -4.210 | 0.103 | 6.380 | 0.005 | -0.685 | -0.186 | 0.103 | TRUE | FALSE |
| limma_impute | lod_imputed | mVseto~9392 | T_C_gv_KO | 4.519 | 0.280 | 0.002 | 4.803 | 0.058 | 10.398 | 0.001 | 0.151 | 0.409 | 0.109 | FALSE | FALSE |
| lm_impute | lod_imputed | mVseto~9392 | T_C_gv_KO | 4.519 | 0.280 | 0.001 | 5.101 | 0.055 | 10.380 | 0.000 | 0.158 | 0.402 | 0.103 | FALSE | FALSE |
| limma_impute | lod_imputed | mVseto~9392 | T_C_gv_WT | 4.271 | 0.742 | 0.000 | 10.858 | 0.068 | 10.398 | 0.000 | 0.590 | 0.893 | 0.109 | TRUE | TRUE |
| lm_impute | lod_imputed | mVseto~9392 | T_C_gv_WT | 4.271 | 0.742 | 0.000 | 11.531 | 0.064 | 10.380 | 0.000 | 0.599 | 0.884 | 0.103 | TRUE | TRUE |
| limma_impute | lod_imputed | mVseto~9392 | WT_KO_comp | 0.511 | 0.462 | 0.002 | 5.145 | 0.090 | 10.398 | 0.000 | 0.263 | 0.661 | 0.109 | TRUE | FALSE |
| lm_impute | lod_imputed | mVseto~9392 | WT_KO_comp | 0.511 | 0.462 | 0.001 | 5.463 | 0.085 | 10.380 | 0.000 | 0.274 | 0.649 | 0.103 | TRUE | FALSE |
| limma_impute | lod_imputed | zvzYsk~2881 | T_C_gv_KO | 3.902 | -0.004 | 0.982 | -0.054 | 0.072 | 5.398 | 0.959 | -0.185 | 0.177 | 0.107 | TRUE | FALSE |
| lm_impute | lod_imputed | zvzYsk~2881 | T_C_gv_KO | 3.902 | -0.004 | 0.982 | -0.056 | 0.070 | 5.380 | 0.957 | -0.179 | 0.171 | 0.104 | TRUE | FALSE |
| limma_impute | lod_imputed | zvzYsk~2881 | T_C_gv_WT | 3.971 | -0.133 | 0.187 | -1.850 | 0.072 | 5.398 | 0.119 | -0.315 | 0.048 | 0.107 | FALSE | FALSE |
| lm_impute | lod_imputed | zvzYsk~2881 | T_C_gv_WT | 3.971 | -0.133 | 0.172 | -1.915 | 0.070 | 5.380 | 0.110 | -0.309 | 0.042 | 0.104 | FALSE | FALSE |
| limma_impute | lod_imputed | zvzYsk~2881 | WT_KO_comp | -0.069 | -0.129 | 0.353 | -1.270 | 0.102 | 5.398 | 0.256 | -0.386 | 0.127 | 0.107 | TRUE | FALSE |
| lm_impute | lod_imputed | zvzYsk~2881 | WT_KO_comp | -0.069 | -0.129 | 0.339 | -1.315 | 0.098 | 5.380 | 0.242 | -0.377 | 0.118 | 0.104 | TRUE | FALSE |

Contrast estimates from lm_impute and limma_impute for proteins that
plain lm could not estimate

## Peptide-input facades

The mixed-effects `lmer_nested` facade and `ropeca_nested` require
lower-level measurements below the analysis subject. The
`binomial_firth_nested` facade models peptide detection, like `firth`
above, but from peptide-level input: it counts the detected peptides per
protein and sample. All three still return protein-level contrasts.

``` r
fa_lmer_2f <- build_contrast_analysis(
  lfq_peptide_2f,
  "~ Subgroup + (1 | peptide_Id) + (1 | sampleName)",
  contrasts_2f,
  method = "lmer_nested"
)
```

    ## Warning: fit (Model): 19 fits failed (e.g. 3psotQ~9012, 5uBCHn~9941, bPqM4p~9458, Buwx6N~6011, gGBBNq~4169, ...): Error: grouping factors must have > 1 sampled level
    ## See $provenance().

``` r
fa_ropeca_2f <- build_contrast_analysis(
  lfq_peptide_2f,
  "~ Subgroup",
  contrasts_2f,
  method = "ropeca_nested"
)
```

    ## Warning: fit (Model): 2 fits failed (e.g. DhfOov~8080~v1mk9WDG, LyASAE~0073~UfpAAF3b): Error in `contrasts<-`(`*tmp*`, value = contr.funs[1 + isOF[nn]]): contrasts can be applied only to factors with 2 or more levels
    ## See $provenance().

``` r
fa_binomial_firth_2f <- build_contrast_analysis(
  lfq_peptide_2f,
  "~ Subgroup",
  contrasts_2f,
  method = "binomial_firth_nested"
)
```

The warnings name the proteins that could not be fitted: `lmer_nested`
needs at least two peptides per protein for its random peptide effect,
and `ropeca_nested` skips peptides observed in one group only. The other
proteins are analysed, and `$provenance()` records the failures:

``` r
fa_lmer_2f$provenance()
```

    ## # A tibble: 9 × 8
    ##   source    step        event                    n ids   reason failure response
    ##   <chr>     <chr>       <chr>                <int> <lis> <chr>  <lgl>   <chr>   
    ## 1 model     fit (Model) fits failed             19 <chr> Error… TRUE    NA      
    ## 2 model     fit (Model) singular fits           60 <chr> coeff… FALSE   NA      
    ## 3 model     fit (Model) missing responses d…  1338 <chr> NA re… FALSE   NA      
    ## 4 contrasts get_missing subjects absent fro…    19 <chr> fit f… FALSE   NA      
    ## 5 contrasts get_missing subjects absent fro…    19 <chr> fit f… FALSE   NA      
    ## 6 contrasts get_missing subjects absent fro…    19 <chr> fit f… FALSE   NA      
    ## 7 contrasts get_missing subjects absent fro…     1 <chr> contr… FALSE   NA      
    ## 8 contrasts get_missing subjects absent fro…     2 <chr> contr… FALSE   NA      
    ## 9 contrasts get_missing subjects absent fro…     1 <chr> contr… FALSE   NA

``` r
results_peptide_2f <- bind_rows(
  fa_lmer_2f$get_contrasts(),
  fa_ropeca_2f$get_contrasts(),
  fa_binomial_firth_2f$get_contrasts()
) |>
  dplyr::select(dplyr::any_of(c(
    "modelName", "estimate_type", "protein_Id", "contrast", "avgAbd", "diff", "FDR",
    "statistic", "std.error", "df", "p.value", "conf.low", "conf.high",
    "sigma"
  ))) |>
  dplyr::mutate(
    significant = FDR < 0.1 & abs(diff) > 0.5
  )

results_peptide_2f |>
  dplyr::count(modelName, name = "n_results")
```

    ## # A tibble: 3 × 2
    ##   modelName             n_results
    ##   <chr>                     <int>
    ## 1 binomial_firth_nested       240
    ## 2 lmer_nested                 179
    ## 3 ropeca_nested               231

``` r
ggplot(results_peptide_2f, aes(x = diff, y = -log10(p.value), color = significant)) +
  geom_point(alpha = 0.6, size = 1.2) +
  facet_grid(contrast ~ modelName, scales = "free_y") +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", color = "grey60") +
  geom_hline(yintercept = -log10(0.1), linetype = "dashed", color = "grey60") +
  scale_color_manual(values = c(`TRUE` = "firebrick", `FALSE` = "grey70")) +
  labs(
    x = "log2 fold change",
    y = "-log10(p.value)",
    color = "FDR < 0.1\nand |diff| > 0.5"
  ) +
  theme_minimal(base_size = 12)
```

![Volcano plots for the peptide-level facades. Rows are contrasts,
columns are
backends.](TwoFactorDesigns_files/figure-html/volcano_peptide_2f-1.png)

Volcano plots for the peptide-level facades. Rows are contrasts, columns
are backends.

## Does the genotype matter at all? A test of nested models

The contrasts above test single comparisons. Whether genotype has any
effect, as a main effect or by changing the treatment effect, compares
two nested models: `~ Subgroup` with all four subgroups, and
`~ Condition` without genotype. `~ Condition` is nested in `~ Subgroup`
because each subgroup belongs to one condition; adding `Condition` to
`~ Subgroup` would change nothing and only give aliased coefficients.
[`nested_model_test()`](https://fgcz.github.io/prolfqua/reference/nested_model_test.md)
tests the reduced model against the complete one for each protein. Both
models are fitted with
[`build_model()`](https://fgcz.github.io/prolfqua/reference/build_model.md)
on the same protein data, which needs both factors in the configuration.

``` r
cfg_lrt <- dd$config$clone(deep = TRUE)
cfg_lrt$factors <- c(Subgroup = "Subgroup", Condition = "Condition")
cfg_lrt$factor_depth <- 1
lfq_lrt <- LFQData$new(data_subgroup, cfg_lrt)
lfq_lrt <- transform_lfqdata(lfq_lrt, "log2")$get_Aggregator()$aggregate()

model_subgroup <- build_model(lfq_lrt, "~ Subgroup", method = "lm")
model_condition <- build_model(lfq_lrt, "~ Condition", method = "lm")
genotype <- nested_model_test(model_subgroup, model_condition)
head(genotype)
```

    ## # A tibble: 6 × 7
    ##   protein_Id  test  statistic   df1   df2      p.value         FDR
    ##   <chr>       <chr>     <dbl> <dbl> <dbl>        <dbl>       <dbl>
    ## 1 38wikS~6412 F          3.98     2 15.3  0.0405       0.0569     
    ## 2 3OqWqK~1702 F         13.2      2 13.3  0.000706     0.00209    
    ## 3 3psotQ~9012 F         80.5      2 14.3  0.0000000171 0.000000289
    ## 4 5uBCHn~9941 F         12.1      2 12.3  0.00126      0.00317    
    ## 5 a4nGHi~7840 F          4.29     2 15.3  0.0332       0.0483     
    ## 6 bPqM4p~9458 F          7.91     2  6.26 0.0193       0.0309

``` r
attr(genotype, "settings")$reference
```

    ## [1] "F(df1, df2), df2 = residual df + df.prior (moderated)"

``` r
sum(genotype$FDR < 0.05)
```

    ## [1] 55

``` r
hist(genotype$p.value, breaks = 20, main = "", xlab = "p-value")
```

![](TwoFactorDesigns_files/figure-html/nested_model_test_genotype-1.png)

The reduced model has two parameters fewer (four subgroup means against
two condition means), so the F-test has two numerator degrees of freedom
(`df1`) and detects any pattern of genotype effects, not only the ones
named in the contrasts. The residual variance is moderated across
proteins, as for the contrasts, which adds the prior degrees of freedom
to `df2`; `moderate = FALSE` gives the p-values of
[`anova()`](https://rdrr.io/r/stats/anova.html).

## Remarks

The facades make it easy to benchmark alternative contrast backends
without rewriting the analysis pipeline:

- the protein-level facades now enforce aggregation before modelling
- the peptide-level facades now explicitly require lower-level hierarchy
  below the analysis subject
- the shared facade API still makes it straightforward to compare
  methods once the data level is chosen consistently

The results are comparable at the API level, but the comparison is only
meaningful when methods using the same biological unit are plotted
together.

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
    ## [1] ggplot2_4.0.5    dplyr_1.2.1      prolfqua_1.10.3  BiocStyle_2.40.0
    ## 
    ## loaded via a namespace (and not attached):
    ##  [1] gtable_0.3.6           xfun_0.63              bslib_0.12.0          
    ##  [4] formula.tools_1.7.1    htmlwidgets_1.6.4      ggrepel_0.9.8         
    ##  [7] lattice_0.23-1         numDeriv_2016.8-1.1    Rdpack_2.6.6          
    ## [10] vctrs_0.7.3            tools_4.6.2            generics_0.1.4        
    ## [13] tibble_3.3.1           pkgconfig_2.0.3        Matrix_1.7-6          
    ## [16] RColorBrewer_1.1-3     S7_1.0.1               desc_1.4.3            
    ## [19] lifecycle_1.0.5        compiler_4.6.2         farver_2.1.2          
    ## [22] stringr_1.6.0          textshaping_1.1.0      progress_1.2.3        
    ## [25] statmod_1.5.2          lmerTest_3.2-1         htmltools_0.5.9       
    ## [28] sass_0.5.0             yaml_2.3.12            mice_3.20.0           
    ## [31] nloptr_2.2.1           pillar_1.11.1          pkgdown_2.2.1         
    ## [34] crayon_1.5.3           jquerylib_0.1.4        tidyr_1.3.2           
    ## [37] MASS_7.3-66            cachem_1.1.0           limma_3.68.5          
    ## [40] reformulas_0.4.4       boot_1.3-32            rpart_4.1.27          
    ## [43] nlme_3.1-171           tidyselect_1.2.1       digest_0.6.39         
    ## [46] stringi_1.8.9          purrr_1.2.2            bookdown_0.48         
    ## [49] labeling_0.4.3         splines_4.6.2          operator.tools_1.6.3.1
    ## [52] fastmap_1.2.0          grid_4.6.2             cli_3.6.6             
    ## [55] magrittr_2.0.5         utf8_1.2.6             broom_1.0.13          
    ## [58] withr_3.0.3            prettyunits_1.2.0      scales_1.4.0          
    ## [61] backports_1.5.1        logistf_1.26.1         rmarkdown_2.32        
    ## [64] lme4_2.1-0             otel_0.3.0             nnet_7.3-21           
    ## [67] ragg_1.5.2             hms_1.1.4              evaluate_1.0.5        
    ## [70] knitr_1.52             rbibutils_2.4.1        mgcv_1.9-4            
    ## [73] rlang_1.3.0            Rcpp_1.1.2             glue_1.8.1            
    ## [76] BiocManager_1.30.27    minqa_1.2.8            jsonlite_2.0.0        
    ## [79] R6_2.6.1               systemfonts_1.3.5      fs_2.1.0
