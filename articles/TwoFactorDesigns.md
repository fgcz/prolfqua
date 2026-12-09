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

lfq_protein_2f <- lfq_peptide_2f$get_aggregator()$aggregate()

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
    "model_name", "estimate_type", "protein_Id", "contrast", "avg_abundance", "estimate", "FDR",
    "statistic", "std.error", "df", "p.value", "conf.low", "conf.high",
    "sigma"
  ))) |>
  dplyr::left_join(lm_missing_ids_2f, by = c("protein_Id", "contrast")) |>
  dplyr::mutate(
    rescued = dplyr::coalesce(rescued, FALSE),
    significant = FDR < 0.1 & abs(estimate) > 0.5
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
  dplyr::count(model_name, name = "n_results")
```

    ## # A tibble: 6 × 2
    ##   model_name   n_results
    ##   <chr>            <int>
    ## 1 deqms              232
    ## 2 firth              240
    ## 3 limma              232
    ## 4 limma_impute       240
    ## 5 lm                 232
    ## 6 lm_impute          240

The `model_name` column is the facade key. For facades that combine
several underlying result types, such as `lm_impute`, the
`estimate_type` column tells you how each row was produced (`observed`
or `lod_imputed`).

``` r
results_protein_2f |>
  dplyr::count(model_name, contrast, estimate_type, name = "n_results")
```

    ## # A tibble: 24 × 4
    ##    model_name   contrast   estimate_type n_results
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
  dplyr::filter(model_name %in% standard_facades_2f)

ggplot(results_standard_2f, aes(x = estimate, y = -log10(p.value), color = significant)) +
  geom_point(alpha = 0.6, size = 1.5) +
  facet_grid(contrast ~ model_name, scales = "free_y") +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", color = "grey60") +
  geom_hline(yintercept = -log10(0.1), linetype = "dashed", color = "grey60") +
  scale_color_manual(values = c(`TRUE` = "firebrick", `FALSE` = "grey70")) +
  labs(x = "log2 fold change", y = "-log10(p.value)", color = "FDR < 0.1\nand |estimate| > 0.5") +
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
  dplyr::filter(model_name %in% impute_facades_2f) |>
  dplyr::mutate(model_name = factor(model_name, levels = impute_facades_2f))

ggplot(results_impute_2f, aes(x = estimate, y = -log10(p.value))) +
  geom_point(data = dplyr::filter(results_impute_2f, !rescued),
             aes(color = significant), alpha = 0.5, size = 1.2) +
  geom_point(data = dplyr::filter(results_impute_2f, rescued),
             color = "red", shape = 18, size = 5, alpha = 1) +
  facet_grid(contrast ~ model_name, scales = "free_y") +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", color = "grey60") +
  geom_hline(yintercept = -log10(0.1), linetype = "dashed", color = "grey60") +
  scale_color_manual(values = c(`TRUE` = "firebrick", `FALSE` = "grey70")) +
  labs(x = "log2 fold change", y = "-log10(p.value)", color = "FDR < 0.1\nand |estimate| > 0.5") +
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
  dplyr::group_by(model_name, contrast) |>
  dplyr::slice_min(order_by = p.value, n = 5, with_ties = FALSE) |>
  dplyr::ungroup() |>
  dplyr::select(model_name, estimate_type, contrast, protein_Id, estimate, p.value, FDR)
```

    ## # A tibble: 90 × 7
    ##    model_name estimate_type contrast  protein_Id  estimate  p.value      FDR
    ##    <chr>      <chr>         <chr>     <chr>          <dbl>    <dbl>    <dbl>
    ##  1 deqms      observed      T_C_gv_KO qc8ZRR~4628    11.7  1.88e-15 1.48e-13
    ##  2 deqms      observed      T_C_gv_KO H7jUye~2322    12.3  9.22e-14 3.64e-12
    ##  3 deqms      observed      T_C_gv_KO lRuJ5o~6058    13.2  3.83e-13 1.01e-11
    ##  4 deqms      observed      T_C_gv_KO uLYRH7~7195    10.6  3.27e-11 5.85e-10
    ##  5 deqms      observed      T_C_gv_KO zO74Fn~0389    -7.00 3.70e-11 5.85e-10
    ##  6 deqms      observed      T_C_gv_WT qc8ZRR~4628     7.61 2.14e-11 6.62e-10
    ##  7 deqms      observed      T_C_gv_WT uLYRH7~7195   -14.0  2.34e-11 6.62e-10
    ##  8 deqms      observed      T_C_gv_WT IPV3OT~3010     9.92 2.58e-11 6.62e-10
    ##  9 deqms      observed      T_C_gv_WT lCgO3j~8152     8.76 4.04e-11 7.77e-10
    ## 10 deqms      observed      T_C_gv_WT HnBvvB~5903     6.61 7.24e-11 1.12e- 9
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
| hjVK4f~9433 | NA | NA | 14.76 | NA | 21.47 | 20.38 | 19.37 | 19.61 | NA | NA | NA | NA | NA | 12.86 | NA | 14.51 |
| mVseto~9392 | 21.37 | 22.77 | 22.32 | NA | 25.49 | 24.76 | 25.22 | 25.78 | 24.51 | 26.43 | 23.11 | 24.96 | NA | NA | NA | NA |
| QQg7IC~3558 | 15.77 | NA | NA | 14.25 | 20.30 | 19.81 | 20.51 | 19.89 | 20.87 | 19.89 | NA | 21.20 | NA | NA | NA | NA |
| zvzYsk~2881 | NA | 13.88 | 15.16 | NA | NA | NA | NA | NA | NA | 14.56 | NA | 15.16 | 17.99 | 17.84 | NA | NA |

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
      model_name %in% c("lm_impute", "limma_impute")
    ) |>
    dplyr::arrange(protein_Id, contrast, model_name)

  rescued_2f |>
    knitr::kable(
      digits = 3,
      caption = "Contrast estimates from lm_impute and limma_impute for proteins that plain lm could not estimate"
    )
} else {
  cat("All proteins were estimable by plain lm — no rescued estimates to show.")
}
```

| model_name | estimate_type | protein_Id | contrast | avg_abundance | estimate | FDR | statistic | std.error | df | p.value | conf.low | conf.high | sigma | rescued | significant |
|:---|:---|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---|:---|
| limma_impute | lod_imputed | QQg7IC~3558 | T_C_gv_KO | 16.843 | 6.570 | 0.239 | 1.627 | 4.038 | 5.053 | 0.164 | -3.777 | 16.917 | 1.722 | FALSE | FALSE |
| lm_impute | lod_imputed | QQg7IC~3558 | T_C_gv_KO | 16.843 | 6.570 | 0.239 | 1.627 | 4.038 | 5.053 | 0.164 | -3.777 | 16.917 | 1.722 | FALSE | FALSE |
| limma_impute | lod_imputed | QQg7IC~3558 | T_C_gv_WT | 15.311 | 6.411 | 0.462 | 1.086 | 5.902 | 5.053 | 0.326 | -8.712 | 21.534 | 1.722 | TRUE | FALSE |
| lm_impute | lod_imputed | QQg7IC~3558 | T_C_gv_WT | 15.311 | 6.411 | 0.462 | 1.086 | 5.902 | 5.053 | 0.326 | -8.712 | 21.534 | 1.722 | TRUE | FALSE |
| limma_impute | lod_imputed | QQg7IC~3558 | WT_KO_comp | 6.490 | -0.159 | 0.968 | -0.062 | 2.583 | 5.053 | 0.953 | -6.777 | 6.459 | 1.722 | TRUE | FALSE |
| lm_impute | lod_imputed | QQg7IC~3558 | WT_KO_comp | 6.490 | -0.159 | 0.968 | -0.062 | 2.583 | 5.053 | 0.953 | -6.777 | 6.459 | 1.722 | TRUE | FALSE |
| limma_impute | lod_imputed | hjVK4f~9433 | T_C_gv_KO | 16.487 | 7.438 | 0.339 | 1.260 | 5.902 | 5.053 | 0.263 | -7.685 | 22.561 | 1.722 | FALSE | FALSE |
| lm_impute | lod_imputed | hjVK4f~9433 | T_C_gv_KO | 16.487 | 7.438 | 0.339 | 1.260 | 5.902 | 5.053 | 0.263 | -7.685 | 22.561 | 1.722 | FALSE | FALSE |
| limma_impute | lod_imputed | hjVK4f~9433 | T_C_gv_WT | 12.501 | -0.791 | 0.886 | -0.196 | 4.038 | 5.053 | 0.852 | -11.138 | 9.556 | 1.722 | TRUE | FALSE |
| lm_impute | lod_imputed | hjVK4f~9433 | T_C_gv_WT | 12.501 | -0.791 | 0.886 | -0.196 | 4.038 | 5.053 | 0.852 | -11.138 | 9.556 | 1.722 | TRUE | FALSE |
| limma_impute | lod_imputed | hjVK4f~9433 | WT_KO_comp | 3.324 | -8.229 | 0.547 | -0.842 | 9.777 | 5.053 | 0.438 | -33.284 | 16.826 | 1.722 | TRUE | FALSE |
| lm_impute | lod_imputed | hjVK4f~9433 | WT_KO_comp | 3.324 | -8.229 | 0.547 | -0.842 | 9.777 | 5.053 | 0.438 | -33.284 | 16.826 | 1.722 | TRUE | FALSE |
| limma_impute | lod_imputed | mVseto~9392 | T_C_gv_KO | 22.615 | 5.349 | 0.069 | 2.789 | 1.918 | 5.053 | 0.038 | 0.435 | 10.264 | 1.722 | FALSE | TRUE |
| lm_impute | lod_imputed | mVseto~9392 | T_C_gv_KO | 22.615 | 5.349 | 0.069 | 2.789 | 1.918 | 5.053 | 0.038 | 0.435 | 10.264 | 1.722 | FALSE | TRUE |
| limma_impute | lod_imputed | mVseto~9392 | T_C_gv_WT | 18.547 | 12.883 | 0.256 | 1.661 | 7.755 | 5.053 | 0.157 | -6.991 | 32.756 | 1.722 | TRUE | FALSE |
| lm_impute | lod_imputed | mVseto~9392 | T_C_gv_WT | 18.547 | 12.883 | 0.256 | 1.661 | 7.755 | 5.053 | 0.157 | -6.991 | 32.756 | 1.722 | TRUE | FALSE |
| limma_impute | lod_imputed | mVseto~9392 | WT_KO_comp | 9.116 | 7.534 | 0.399 | 1.226 | 6.143 | 5.053 | 0.274 | -8.209 | 23.276 | 1.722 | TRUE | FALSE |
| lm_impute | lod_imputed | mVseto~9392 | WT_KO_comp | 9.116 | 7.534 | 0.399 | 1.226 | 6.143 | 5.053 | 0.274 | -8.209 | 23.276 | 1.722 | TRUE | FALSE |
| limma_impute | lod_imputed | zvzYsk~2881 | T_C_gv_KO | 12.716 | -1.222 | 0.857 | -0.277 | 4.412 | 5.053 | 0.793 | -12.527 | 10.084 | 1.722 | TRUE | FALSE |
| lm_impute | lod_imputed | zvzYsk~2881 | T_C_gv_KO | 12.716 | -1.222 | 0.857 | -0.277 | 4.412 | 5.053 | 0.793 | -12.527 | 10.084 | 1.722 | TRUE | FALSE |
| limma_impute | lod_imputed | zvzYsk~2881 | T_C_gv_WT | 14.163 | -1.166 | 0.538 | -0.862 | 1.352 | 5.053 | 0.428 | -4.630 | 2.299 | 1.722 | FALSE | FALSE |
| lm_impute | lod_imputed | zvzYsk~2881 | T_C_gv_WT | 14.163 | -1.166 | 0.538 | -0.862 | 1.352 | 5.053 | 0.428 | -4.630 | 2.299 | 1.722 | FALSE | FALSE |
| limma_impute | lod_imputed | zvzYsk~2881 | WT_KO_comp | -1.194 | 0.056 | 0.992 | 0.011 | 5.286 | 5.053 | 0.992 | -13.491 | 13.603 | 1.722 | TRUE | FALSE |
| lm_impute | lod_imputed | zvzYsk~2881 | WT_KO_comp | -1.194 | 0.056 | 0.992 | 0.011 | 5.286 | 5.053 | 0.992 | -13.491 | 13.603 | 1.722 | TRUE | FALSE |

Contrast estimates from lm_impute and limma_impute for proteins that
plain lm could not estimate

## Peptide-input facades

The mixed-effects `lmer_nested` facade and `ropeca_nested` require
lower-level measurements below the analysis feature. The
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

    ## Warning: build_model: 19 fit failed (e.g. 3psotQ~9012, 5uBCHn~9941, bPqM4p~9458, Buwx6N~6011, gGBBNq~4169, ...): Error: grouping factors must have > 1 sampled level
    ## See provenance().

``` r
fa_ropeca_2f <- build_contrast_analysis(
  lfq_peptide_2f,
  "~ Subgroup",
  contrasts_2f,
  method = "ropeca_nested"
)
```

    ## Warning: build_model: 2 fit failed (e.g. DhfOov~8080~v1mk9WDG, LyASAE~0073~UfpAAF3b): Error in `contrasts<-`(`*tmp*`, value = contr.funs[1 + isOF[nn]]): contrasts can be applied only to factors with 2 or more levels
    ## See provenance().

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
proteins are analysed.
[`summary()`](https://rdrr.io/r/base/summary.html) counts the estimated,
missing and significant contrasts, and
[`provenance()`](https://fgcz.github.io/prolfqua/reference/settings.md)
lists the failures with the step that recorded them:

``` r
summary(fa_lmer_2f)
```

    ## prolfqua analysis summary: lmer_nested 
    ## Formula: abundance ~ Subgroup + (1 | peptide_Id) + (1 | sampleName) 
    ## # A tibble: 1 × 6
    ##   features fitted failed singular imputed not_converged
    ##      <int>  <int>  <int>    <int>   <int>         <int>
    ## 1       80     61     19       57       0             0
    ## # A tibble: 3 × 8
    ##   contrast   estimated missing significant    up  down median_sigma median_df
    ##   <chr>          <int>   <int>       <int> <int> <int>        <dbl>     <dbl>
    ## 1 T_C_gv_WT         60      20          17    13     4         2.87      38.2
    ## 2 T_C_gv_KO         60      20          22    14     8         2.87      37.9
    ## 3 WT_KO_comp        59      21          13     7     6         2.89      38.7
    ## Record: 3 steps; 1 failures and 8 other events; see settings() and provenance()

``` r
provenance(fa_lmer_2f)[, c("call", "event", "n", "reason")]
```

    ## # A tibble: 9 × 4
    ##   call                    event                   n reason                      
    ##   <chr>                   <chr>               <int> <chr>                       
    ## 1 build_model             fit failed             19 Error: grouping factors mus…
    ## 2 build_model             fit singular           57 coefficients not estimable …
    ## 3 build_model             responses dropped    1338 NA response (missing observ…
    ## 4 build_contrast_analysis features not tested    19 absent from contrast T_C_gv…
    ## 5 build_contrast_analysis features not tested    19 absent from contrast T_C_gv…
    ## 6 build_contrast_analysis features not tested    19 absent from contrast WT_KO_…
    ## 7 build_contrast_analysis features not tested     1 absent from contrast T_C_gv…
    ## 8 build_contrast_analysis features not tested     2 absent from contrast WT_KO_…
    ## 9 build_contrast_analysis features not tested     1 absent from contrast T_C_gv…

``` r
results_peptide_2f <- bind_rows(
  fa_lmer_2f$get_contrasts(),
  fa_ropeca_2f$get_contrasts(),
  fa_binomial_firth_2f$get_contrasts()
) |>
  dplyr::select(dplyr::any_of(c(
    "model_name", "estimate_type", "protein_Id", "contrast", "avg_abundance", "estimate", "FDR",
    "statistic", "std.error", "df", "p.value", "conf.low", "conf.high",
    "sigma"
  ))) |>
  dplyr::mutate(
    significant = FDR < 0.1 & abs(estimate) > 0.5
  )

results_peptide_2f |>
  dplyr::count(model_name, name = "n_results")
```

    ## # A tibble: 3 × 2
    ##   model_name            n_results
    ##   <chr>                     <int>
    ## 1 binomial_firth_nested       240
    ## 2 lmer_nested                 179
    ## 3 ropeca_nested               231

``` r
ggplot(results_peptide_2f, aes(x = estimate, y = -log10(p.value), color = significant)) +
  geom_point(alpha = 0.6, size = 1.2) +
  facet_grid(contrast ~ model_name, scales = "free_y") +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", color = "grey60") +
  geom_hline(yintercept = -log10(0.1), linetype = "dashed", color = "grey60") +
  scale_color_manual(values = c(`TRUE` = "firebrick", `FALSE` = "grey70")) +
  labs(
    x = "log2 fold change",
    y = "-log10(p.value)",
    color = "FDR < 0.1\nand |estimate| > 0.5"
  ) +
  theme_minimal(base_size = 12)
```

![Volcano plots for the peptide-level facades. Rows are contrasts,
columns are
backends.](TwoFactorDesigns_files/figure-html/volcano_peptide_2f-1.png)

Volcano plots for the peptide-level facades. Rows are contrasts, columns
are backends.

## Does the genotype matter? Tests of nested models

The contrasts above test single comparisons on the subgroup model.
Whether a factor matters at all compares two nested models fitted with
[`build_model()`](https://fgcz.github.io/prolfqua/reference/build_model.md):
the reduced model lacks the terms in question, the complete model has
them.
[`nested_model_test()`](https://fgcz.github.io/prolfqua/reference/nested_model_test.md)
compares them for each protein. Here the formulas name the terms tested,
so they use `Condition` and `Genotype` instead of `Subgroup`;
`~ Condition * Genotype` fits the same model as `~ Subgroup`. Two
questions, asked in sequence:

- Does genotype shift the abundance? `~ Condition` against
  `~ Condition + Genotype`
- Does genotype change the treatment effect? `~ Condition + Genotype`
  against `~ Condition * Genotype`

``` r
cfg_nested <- dd$config$clone(deep = TRUE)
cfg_nested$factors <- c(Condition = "Condition", Genotype = "Genotype")
cfg_nested$factor_depth <- 2
lfq_nested <- LFQData$new(data_subgroup, cfg_nested)$get_aggregator()$aggregate()

model_condition <- build_model(lfq_nested, "~ Condition", method = "lm")
model_additive <- build_model(lfq_nested, "~ Condition + Genotype", method = "lm")
model_interaction <- build_model(lfq_nested, "~ Condition * Genotype", method = "lm")

genotype_effect <- nested_model_test(model_additive, model_condition)
interaction_effect <- nested_model_test(model_interaction, model_additive)
head(interaction_effect)
```

    ## # A tibble: 6 × 7
    ## # Record:   5 steps; 0 failures and 4 other events; see settings() and
    ## #   provenance()
    ##   protein_Id  test  statistic   df1   df2     p.value        FDR
    ##   <chr>       <chr>     <dbl> <dbl> <dbl>       <dbl>      <dbl>
    ## 1 38wikS~6412 F       6.93        1 17.1  0.0174      0.0427    
    ## 2 3OqWqK~1702 F      23.0         1 15.1  0.000235    0.00119   
    ## 3 3psotQ~9012 F      70.9         1 16.1  0.000000276 0.00000350
    ## 4 5uBCHn~9941 F      20.4         1 14.1  0.000480    0.00192   
    ## 5 a4nGHi~7840 F       0.302       1 17.1  0.590       0.669     
    ## 6 bPqM4p~9458 F       0.00639     1  8.06 0.938       0.938

``` r
utils::tail(settings(interaction_effect), 1)$args[[1]]$reference
```

    ## [1] "F(df1, df2), df2 = residual df + df.prior (moderated)"

``` r
c(
  genotype = sum(genotype_effect$FDR < 0.05, na.rm = TRUE),
  interaction = sum(interaction_effect$FDR < 0.05, na.rm = TRUE)
)
```

    ##    genotype interaction 
    ##          24          32

Each test has one numerator degree of freedom (`df1`). The residual
variance is moderated across proteins, as for the contrasts, which adds
the prior degrees of freedom to `df2`; `moderate = FALSE` gives the
p-values of [`anova()`](https://rdrr.io/r/stats/anova.html). Proteins
that miss a whole subgroup have the same design in both interaction
models and are not tested (`NA`).

``` r
par(mfrow = c(1, 2))
hist(genotype_effect$p.value, breaks = 20, main = "Genotype", xlab = "p-value")
hist(interaction_effect$p.value, breaks = 20, main = "Interaction", xlab = "p-value")
```

![](TwoFactorDesigns_files/figure-html/nested_model_test_histograms-1.png)

In a 2 x 2 design the interaction has one degree of freedom, so its
moderated F-test is the squared moderated t-test of the
difference-of-differences contrast `WT_KO_comp`. The limma facade
without weights gives the same p-values:

``` r
limma_unweighted <- build_contrast_analysis(
  lfq_protein_2f,
  "~ Subgroup",
  contrasts_2f,
  method = list(name = "limma", weights = NULL)
)
interaction_contrast <- limma_unweighted$get_contrasts() |>
  dplyr::filter(contrast == "WT_KO_comp")
compared <- dplyr::inner_join(interaction_effect, interaction_contrast, by = "protein_Id")
max(abs(compared$p.value.x - compared$p.value.y))
```

    ## [1] 9.148238e-14

## Remarks

The facades make it easy to benchmark alternative contrast backends
without rewriting the analysis pipeline:

- the protein-level facades now enforce aggregation before modelling
- the peptide-level facades now explicitly require lower-level hierarchy
  below the analysis feature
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
    ## [1] ggplot2_4.0.5    dplyr_1.2.1      prolfqua_1.20.0  BiocStyle_2.40.0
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
