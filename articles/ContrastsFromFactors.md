# Contrasts from factors

## Purpose

When working with factorial experimental designs (e.g. two conditions
crossed with three time points), specifying all the relevant contrasts
by hand is tedious and error-prone.
[`annotation_add_contrasts()`](https://fgcz.github.io/prolfqua/reference/annotation_add_contrasts.md)
generates them from the two factor columns of a sample annotation. The
contrast strings can then be passed directly to
[`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md).

This vignette demonstrates how to:

- Generate main effect, level-specific, and interaction contrasts for a
  two-factor design
- Fit them with
  [`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md)

## Contrasts of a two-factor design

In a typical prolfquapp workflow, you start with a sample annotation
table that has columns for the two factors. Consider a design with
genotype (WT, KO) and time point (T0, T150, T300):

``` r
library(prolfqua)

# an annotation table of 36 samples: factor_A (genotype WT / KO),
# factor_B (time T0 / T150 / T300), 6 replicates each
design <- expand.grid(
  rep = 1:6, factor_B = c("T0", "T150", "T300"), factor_A = c("WT", "KO"),
  stringsAsFactors = FALSE
)
annotation <- data.frame(
  Name = paste(design$factor_A, design$factor_B, design$rep, sep = "_"),
  factor_A = design$factor_A,
  factor_B = design$factor_B
)
head(annotation)
```

    ##      Name factor_A factor_B
    ## 1 WT_T0_1       WT       T0
    ## 2 WT_T0_2       WT       T0
    ## 3 WT_T0_3       WT       T0
    ## 4 WT_T0_4       WT       T0
    ## 5 WT_T0_5       WT       T0
    ## 6 WT_T0_6       WT       T0

[`annotation_add_contrasts()`](https://fgcz.github.io/prolfqua/reference/annotation_add_contrasts.md)
unites the two factors into a `Group` column, generates all contrasts,
and binds them alongside the annotation:

``` r
result <- annotation_add_contrasts(
  annotation,
  primary_col = "factor_A",
  secondary_col = "factor_B",
  prefix = "primary"
)

# The annotation with united Group and contrast columns
knitr::kable(head(result$annot[, c("Name", "Group", "ContrastName", "Contrast")], 10),
             row.names = FALSE)
```

| Name | Group | ContrastName | Contrast |
|:---|:---|:---|:---|
| WT_T0_1 | WT_T0 | WT_vs_KO | (G_WT_T0 + G_WT_T150 + G_WT_T300)/3 - (G_KO_T0 + G_KO_T150 + G_KO_T300)/3 |
| WT_T0_2 | WT_T0 | WT_vs_KO_at_T0 | G_WT_T0 - G_KO_T0 |
| WT_T0_3 | WT_T0 | WT_vs_KO_at_T150 | G_WT_T150 - G_KO_T150 |
| WT_T0_4 | WT_T0 | WT_vs_KO_at_T300 | G_WT_T300 - G_KO_T300 |
| WT_T0_5 | WT_T0 | interaction_WT_vs_KO_at_T150_vs_T0 | (G_WT_T150 - G_KO_T150) - (G_WT_T0 - G_KO_T0) |
| WT_T0_6 | WT_T0 | interaction_WT_vs_KO_at_T300_vs_T0 | (G_WT_T300 - G_KO_T300) - (G_WT_T0 - G_KO_T0) |
| WT_T150_1 | WT_T150 | interaction_WT_vs_KO_at_T300_vs_T150 | (G_WT_T300 - G_KO_T300) - (G_WT_T150 - G_KO_T150) |
| WT_T150_2 | WT_T150 | NA | NA |
| WT_T150_3 | WT_T150 | NA | NA |
| WT_T150_4 | WT_T150 | NA | NA |

``` r
# Suggested output file name
result$name
```

    ## [1] "DEA_primary_dataset.csv"

The contrast strings name each cell of the design
`G_<primary>_<secondary>`, for example `G_KO_T300`. These are the
coefficients of a model `~ G_` fitted on a factor `G_` that holds the
`Group` column; prolfquapp builds this factor from the `Group` column of
the annotation.

``` r
contrasts <- result$annot[!is.na(result$annot$ContrastName), c("ContrastName", "Contrast")]
```

### Main effect contrasts

Main effects average across all levels of the secondary factor. For
example, the main effect of KO vs WT is the average difference across
all time points:

``` r
knitr::kable(contrasts[contrasts$ContrastName == "KO_vs_WT", ], row.names = FALSE)
```

| ContrastName | Contrast |
|--------------|----------|

### Level-specific contrasts

These compare primary factor levels at each individual level of the
secondary factor:

``` r
knitr::kable(contrasts[grepl("^KO_vs_WT_at_", contrasts$ContrastName), ], row.names = FALSE)
```

| ContrastName | Contrast |
|--------------|----------|

### Interaction contrasts

Interaction contrasts test whether the difference between primary levels
changes across secondary levels (difference of differences):

``` r
knitr::kable(contrasts[startsWith(contrasts$ContrastName, "interaction_"), ], row.names = FALSE)
```

| ContrastName | Contrast |
|:---|:---|
| interaction_WT_vs_KO_at_T150_vs_T0 | (G_WT_T150 - G_KO_T150) - (G_WT_T0 - G_KO_T0) |
| interaction_WT_vs_KO_at_T300_vs_T0 | (G_WT_T300 - G_KO_T300) - (G_WT_T0 - G_KO_T0) |
| interaction_WT_vs_KO_at_T300_vs_T150 | (G_WT_T300 - G_KO_T300) - (G_WT_T150 - G_KO_T150) |

`interactions = FALSE` leaves them out.

### The other perspective

Swapping primary and secondary factors gives main effects for time
points averaged across genotypes, and time differences within each
genotype:

``` r
result2 <- annotation_add_contrasts(
  annotation,
  primary_col = "factor_B",
  secondary_col = "factor_A",
  prefix = "secondary"
)
contrasts2 <- result2$annot[!is.na(result2$annot$ContrastName), c("ContrastName", "Contrast")]
knitr::kable(head(contrasts2, 9), row.names = FALSE)
```

| ContrastName       | Contrast                                              |
|:-------------------|:------------------------------------------------------|
| T150_vs_T0         | (G_T150_KO + G_T150_WT)/2 - (G_T0_KO + G_T0_WT)/2     |
| T300_vs_T0         | (G_T300_KO + G_T300_WT)/2 - (G_T0_KO + G_T0_WT)/2     |
| T300_vs_T150       | (G_T300_KO + G_T300_WT)/2 - (G_T150_KO + G_T150_WT)/2 |
| T150_vs_T0_at_KO   | G_T150_KO - G_T0_KO                                   |
| T150_vs_T0_at_WT   | G_T150_WT - G_T0_WT                                   |
| T300_vs_T0_at_KO   | G_T300_KO - G_T0_KO                                   |
| T300_vs_T0_at_WT   | G_T300_WT - G_T0_WT                                   |
| T300_vs_T150_at_KO | G_T300_KO - G_T150_KO                                 |
| T300_vs_T150_at_WT | G_T300_WT - G_T150_WT                                 |

## Fitting the contrasts

On simulated data with the two factors `Treatment` (A, B) and
`Background` (X, Z), the contrasts of
[`annotation_add_contrasts()`](https://fgcz.github.io/prolfqua/reference/annotation_add_contrasts.md)
go to
[`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md)
as a named vector. The data get a factor `G_` holding the `Group`
column:

``` r
sim <- sim_lfq_data(design = "two_factor", n_proteins = 30, with_missing = FALSE)
samples <- unique(as.data.frame(sim$data)[c("sampleName", "Treatment", "Background")])
annot <- annotation_add_contrasts(samples, "Treatment", "Background")$annot

contr <- annot[!is.na(annot$ContrastName), ]
contrasts_ab <- setNames(contr$Contrast, contr$ContrastName)
contrasts_ab
```

    ##                                  B_vs_A                             B_vs_A_at_X 
    ## "(G_B_X + G_B_Z)/2 - (G_A_X + G_A_Z)/2"                         "G_B_X - G_A_X" 
    ##                             B_vs_A_at_Z            interaction_B_vs_A_at_Z_vs_X 
    ##                         "G_B_Z - G_A_Z"     "(G_B_Z - G_A_Z) - (G_B_X - G_A_X)"

``` r
groups <- annot[!is.na(annot$sampleName), c("sampleName", "Group")]
data <- merge(as.data.frame(sim$data), groups, by = "sampleName")
data$G_ <- data$Group
config <- sim$config$clone(deep = TRUE)
config$factors <- list(G_ = "Group")
config$factor_depth <- 1
lfq <- LFQData$new(data, config)

fa <- build_contrast_analysis(lfq, "~ G_", contrasts_ab, method = "lm")
head(fa$get_contrasts()[, c("protein_Id", "contrast", "estimate", "p.value", "FDR")])
```

    ## # A tibble: 6 × 5
    ##   protein_Id  contrast estimate   p.value      FDR
    ##   <chr>       <chr>       <dbl>     <dbl>    <dbl>
    ## 1 0EfVhX~2956 B_vs_A    -0.576  0.267     0.364   
    ## 2 0m5WN4~6730 B_vs_A     1.84   0.0106    0.0309  
    ## 3 7cbcrd~2687 B_vs_A    -1.10   0.0656    0.151   
    ## 4 7QuTub~6175 B_vs_A    -0.0342 0.946     0.946   
    ## 5 9VUkAq~3402 B_vs_A     1.64   0.0000481 0.000288
    ## 6 At886V~7759 B_vs_A     0.765  0.187     0.299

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
    ## [1] prolfqua_1.25.0  BiocStyle_2.40.0
    ## 
    ## loaded via a namespace (and not attached):
    ##  [1] utf8_1.2.6          sass_0.5.0          generics_0.1.4     
    ##  [4] tidyr_1.3.2         stringi_1.8.9       hms_1.1.4          
    ##  [7] digest_0.6.39       magrittr_2.0.5      evaluate_1.0.5     
    ## [10] grid_4.6.2          RColorBrewer_1.1-3  bookdown_0.48      
    ## [13] fastmap_1.2.0       jsonlite_2.0.0      ggrepel_0.9.8      
    ## [16] progress_1.2.3      limma_3.68.5        BiocManager_1.30.27
    ## [19] purrr_1.2.2         scales_1.4.0        textshaping_1.1.0  
    ## [22] jquerylib_0.1.4     cli_3.6.6           rlang_1.3.0        
    ## [25] crayon_1.5.3        withr_3.0.3         cachem_1.1.0       
    ## [28] yaml_2.3.12         otel_0.3.0          tools_4.6.2        
    ## [31] dplyr_1.2.1         ggplot2_4.0.5       vctrs_0.7.3        
    ## [34] R6_2.6.1            lifecycle_1.0.5     stringr_1.6.0      
    ## [37] fs_2.1.0            htmlwidgets_1.6.4   MASS_7.3-66        
    ## [40] ragg_1.5.2          pkgconfig_2.0.3     desc_1.4.3         
    ## [43] pkgdown_2.2.1       pillar_1.11.1       bslib_0.12.0       
    ## [46] gtable_0.3.6        glue_1.8.1          Rcpp_1.1.2         
    ## [49] statmod_1.5.2       systemfonts_1.3.5   xfun_0.63          
    ## [52] tibble_3.3.1        tidyselect_1.2.1    knitr_1.52         
    ## [55] farver_2.1.2        htmltools_0.5.9     rmarkdown_2.32     
    ## [58] compiler_4.6.2      prettyunits_1.2.0   S7_1.0.1
