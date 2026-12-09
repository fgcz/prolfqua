# QC and Sample Size Estimation

## Purpose

This vignette demonstrates how the package can be used to create
descriptive statistics or quality control plots for a dataset. First, we
read a “proteinGroups.txt” file from the MaxQuant software, and next, we
specify a prolfqua configuration. Afterward, the data is transformed and
normalized, and plots describing the data are generated. Finally, we
estimate how many samples are necessary to properly quantify a two-fold
change for $`90%`$ of all the proteins with a power of $`0.8`$.

## Loading data

Generate Simulated data. To learn how to create prolfqua LFQData objects
see the vignette: creating configurations.

``` r
simdata <- prolfqua::sim_lfq_data(level = "peptide")
lfqdata <- prolfqua::LFQData$new(simdata$data,simdata$config)
lfqdata <- lfqdata$remove_small_intensities()
```

You can convert the data into a data frame in a wide format, where the
intensities of each sample occupy their columns.

``` r
lfqdata$data_wide()$data[1:3,1:8]
```

    ## # A tibble: 3 × 8
    ##   protein_Id  peptide_Id  A_V1  A_V2  A_V3  A_V4  B_V1  B_V2
    ##   <chr>       <chr>      <dbl> <dbl> <dbl> <dbl> <dbl> <dbl>
    ## 1 0EfVhX~0087 ahQLlQY7    28.5  26.4  25.4  26.6  32.2  31.0
    ## 2 0EfVhX~0087 dJkdz7so    22.2  21.7  19.0  20.1  27.1  27.6
    ## 3 0EfVhX~0087 ITLb4x1q    NA    22.7  20.2  22.9  28.8  28.7

### Visualization of not normalized data

Next we show how the data is distributed before transformation and
normalization.

``` r
lfqplotter <- lfqdata$get_plotter()
lfqplotter$intensity_distribution_density()
```

![](QualityControlAndSampleSizeEstimation_files/figure-html/intensityDistribution-1.png)

#### Visualization of missing data

Often it also makes sense to look into the part of the data that is not
quantified in all samples. Therefore several functions for the
missingness are available. In the `NA_heatmap` function it is possible
to see if some missing proteins are specific for one particular dilution
or if they appear randomly in all samples.

``` r
nah <- lfqplotter$na_heatmap()
```

Prints missing heatmap:

``` r
nah
```

![Heatmap, black - missing protein intensities, white -
present](QualityControlAndSampleSizeEstimation_files/figure-html/printMissingHeatmap-1.png)

Heatmap, black - missing protein intensities, white - present

Also in the next two figures we show how many missing values are found
in the respective conditions and how many proteins do not have missing
data and how complete the measurements are for each group.

``` r
lfqdata$get_summariser()$plot_missingness_per_group()
```

![\# of proteins with 0,1,...N missing
values](QualityControlAndSampleSizeEstimation_files/figure-html/summaryPerGroup-1.png)

\# of proteins with 0,1,…N missing values

``` r
lfqdata$get_summariser()$plot_missingness_per_group_cumsum()
```

![Cumulative sum of the \# of proteins with 0,1,...N missing
values](QualityControlAndSampleSizeEstimation_files/figure-html/cumSumSummary-1.png)

Cumulative sum of the \# of proteins with 0,1,…N missing values

In the `missingness_histogram` we can check if there is a dependency
between NAs (and the number of NAs for each protein) with respect to the
protein intensity.

``` r
lfqplotter$missingness_histogram()
```

    ## Warning: Groups with fewer than two data points have been dropped.

![Intensity distribution of proteins depending on \# of missing
values](QualityControlAndSampleSizeEstimation_files/figure-html/missingnessHist-1.png)

Intensity distribution of proteins depending on \# of missing values

## Computing standard deviations, mean and CV.

Other important statistics that can be easily calculated from the object
are coefficient of variation, means and standard deviations.

``` r
stats <- lfqdata$get_stats()
prolfqua::format_table( stats$stats_quantiles()$wide, paste0("quantile of ",stats$stat ))
```

| probs |         A |      All |         B |      Ctrl |
|------:|----------:|---------:|----------:|----------:|
|  0.10 | 0.4693907 | 0.842111 | 0.2776198 | 0.4845162 |
|  0.25 | 0.7384788 | 0.935620 | 0.5313911 | 0.6590268 |
|  0.50 | 0.9381310 | 1.103362 | 0.8547067 | 0.9869512 |
|  0.75 | 1.4535223 | 1.465203 | 1.2928411 | 1.2724419 |
|  0.90 | 1.6026367 | 2.499961 | 1.6495366 | 1.5319351 |

quantile of sd

``` r
stats$density_median()
```

![Distribution of
CV's](QualityControlAndSampleSizeEstimation_files/figure-html/cvDistr-1.png)

Distribution of CV’s

In the next figure we show the dependency of the standard deviation with
respect to the mean intensity of the proteins.

``` r
stdm_raw <- stats$stdv_vs_mean(size = 10000) +
  ggplot2::scale_x_log10() +
  ggplot2::scale_y_log10()
stdm_raw
```

![Scatter plot of standard deviation vs
mean](QualityControlAndSampleSizeEstimation_files/figure-html/stdvVSmean-1.png)

Scatter plot of standard deviation vs mean

### Normalize protein intensities

Next, we want to normalize the data by first $`\log_2`$ transforming it
and then z-scaling. The $`log_2`$ stabilizes the variance, while the
z-scaling removes systematic differences from the samples.

``` r
transformed <- prolfqua::transform_lfqdata(lfqdata, "robscale")
transformed$is_transformed()
```

    ## [1] TRUE

Again we want to look into the distribution of the intensities in our
samples after normalization.

``` r
pl <- transformed$get_plotter()
pl$intensity_distribution_density()
```

![Normalized
intensities.](QualityControlAndSampleSizeEstimation_files/figure-html/plotDensities-1.png)

Normalized intensities.

plots matrix scatter plot in the upper right matrix and some statistics
in the lower left matrix.

``` r
pl$pairs_smooth()
```

![Scatterplot
matrix](QualityControlAndSampleSizeEstimation_files/figure-html/plotScatterMatrix-1.png)

Scatterplot matrix

    ## NULL

plots protein heatmap:

``` r
p <- pl$heatmap() 
p 
```

![Heatmap, Rows - proteins, Columns -
samples](QualityControlAndSampleSizeEstimation_files/figure-html/plotheatmap-1.png)

Heatmap, Rows - proteins, Columns - samples

We can also look at the correlation among the samples or look at a PCA
plot.

``` r
hc <- pl$heatmap_cor()
```

``` r
hc
```

![Heatmap based on sample correlations, Rows - samples, Columns -
samples](QualityControlAndSampleSizeEstimation_files/figure-html/plotHeatmapCor-1.png)

Heatmap based on sample correlations, Rows - samples, Columns - samples

``` r
pl$pca()
```

![Principal component analysis for all
samples](QualityControlAndSampleSizeEstimation_files/figure-html/doPCA-1.png)

Principal component analysis for all samples

prints the standard deviations:

``` r
stats <- transformed$get_stats()
prolfqua::format_table(stats$stats_quantiles()$wide, "Standard deviations")
```

| probs |         A |      All |         B |      Ctrl |
|------:|----------:|---------:|----------:|----------:|
|  0.10 | 0.7456273 | 1.137786 | 0.4300077 | 0.7493718 |
|  0.25 | 1.0229597 | 1.453483 | 0.6347183 | 1.0283841 |
|  0.50 | 1.5764336 | 1.707414 | 0.8939939 | 1.2766130 |
|  0.75 | 2.2614407 | 2.507742 | 1.3029904 | 1.6742759 |
|  0.90 | 3.3500866 | 2.833818 | 1.7345377 | 3.0780445 |

Standard deviations

plots density of the standard deviation

``` r
stats$density_median()
```

![Density of the standard
deviation](QualityControlAndSampleSizeEstimation_files/figure-html/sddensity-1.png)

Density of the standard deviation

Check for heteroskedasticity. After transformation, the standard
deviation should be independent of the mean intensity.

``` r
stdm_trans <- stats$stdv_vs_mean(size = 10000) + ggplot2::scale_x_log10() + ggplot2::scale_y_log10()
stdm_trans
```

![Scatter plot of sd vs mean of protein
intensity](QualityControlAndSampleSizeEstimation_files/figure-html/checkForHeteroskedasticity-1.png)

Scatter plot of sd vs mean of protein intensity

``` r
#gridExtra::grid.arrange(stdm_raw, stdm_trans, nrow=1)
```

### Estimate sample size

For the sample size estimation we will now focus on only one condition
and the different bio-reps from the *a* group In this condition all
samples have the same concentration and we want to check variability
within this group. Like this we can estimate how many samples are
necessary per group to quantify properly a two-fold change (delta of 1)
for 90% of all the proteins with a power of 0.8 and significance level
of 0.05.

First, we need to filter our data for `group_` *A* only.

``` r
transformedA <- transformed$with_data(transformed$data_long() |> dplyr::filter(group_ == "A"))
stats <- transformedA$get_stats()
```

``` r
stats$density(ggstat = "ecdf")
```

![Empirical cumulative density function of the standard deviation for
all the proteins in the
dataset.](QualityControlAndSampleSizeEstimation_files/figure-html/plot_sd_ecdf-1.png)

Empirical cumulative density function of the standard deviation for all
the proteins in the dataset.

``` r
sampleSize <- stats$power_t_test_quantiles() |> 
  dplyr::filter(group_ != "All")
prolfqua::format_table(sampleSize, "Sample sizes. delta - Effect size, N - samplesize")
```

| group\_ | probs | quantiles | sdtrimmed |    N_exact |   N | delta |
|:--------|------:|----------:|----------:|-----------:|----:|------:|
| A       |  0.10 | 0.7456273 | 0.7456273 |  26.067396 |  27 |  0.59 |
| A       |  0.25 | 1.0229597 | 1.0229597 |  48.169527 |  49 |  0.59 |
| A       |  0.50 | 1.5764336 | 1.5764336 | 113.037278 | 114 |  0.59 |
| A       |  0.75 | 2.2614407 | 2.2614407 | 231.588056 | 232 |  0.59 |
| A       |  0.90 | 3.3500866 | 3.3500866 | 507.073092 | 508 |  0.59 |
| A       |  0.10 | 0.7456273 | 0.7456273 |   9.787526 |  10 |  1.00 |
| A       |  0.25 | 1.0229597 | 1.0229597 |  17.441386 |  18 |  1.00 |
| A       |  0.50 | 1.5764336 | 1.5764336 |  39.994597 |  40 |  1.00 |
| A       |  0.75 | 2.2614407 | 2.2614407 |  81.251740 |  82 |  1.00 |
| A       |  0.90 | 3.3500866 | 3.3500866 | 177.142713 | 178 |  1.00 |
| A       |  0.10 | 0.7456273 | 0.7456273 |   3.461065 |   4 |  2.00 |
| A       |  0.25 | 1.0229597 | 1.0229597 |   5.264605 |   6 |  2.00 |
| A       |  0.50 | 1.5764336 | 1.5764336 |  10.802965 |  11 |  2.00 |
| A       |  0.75 | 2.2614407 | 2.2614407 |  21.074901 |  22 |  2.00 |
| A       |  0.90 | 3.3500866 | 3.3500866 |  45.025108 |  46 |  2.00 |

Sample sizes. delta - Effect size, N - samplesize

The table indicates that for this kind of data - if a two-fold change
for 90% of all the proteins should be accurately quantified with a power
of 0.8 (at 0.05 significance level) one would need to have 178 samples
in each group.

The table summarises visually how many samples are needed for different
expected differences (in log2-scale) and different portions of all
proteins.

``` r
sampleSize |>
  ggplot2::ggplot(ggplot2::aes(x = factor(probs) , y = N)) +
  ggplot2::facet_wrap(~delta) +
  ggplot2::geom_bar(stat = "identity") +
  prolfqua::theme_prolfqua()
```

![Estimated sample sizes for various FC levels and various quantiles of
the standard
deviation.](QualityControlAndSampleSizeEstimation_files/figure-html/plot_sample_size_quantiles-1.png)

Estimated sample sizes for various FC levels and various quantiles of
the standard deviation.

It is also possible to get the statistics for each protein in each
group. The information includes group size, number of observations,
standard deviation, variance, mean.

``` r
stats$stats() |> head()
```

    ## # A tibble: 6 × 11
    ##   protein_Id  peptide_Id group_ nrReplicates nrMeasured nrNAs    sd   var
    ##   <chr>       <chr>      <chr>         <int>      <int> <int> <dbl> <dbl>
    ## 1 0EfVhX~0087 ITLb4x1q   A                 4          3     1 1.65  2.73 
    ## 2 0EfVhX~0087 ahQLlQY7   A                 4          4     0 0.942 0.888
    ## 3 0EfVhX~0087 dJkdz7so   A                 4          4     0 1.59  2.52 
    ## 4 7cbcrd~5725 D5dQ4nKk   A                 4          4     0 1.04  1.08 
    ## 5 9VUkAq~4703 eIC06D7g   A                 4          3     1 1.39  1.93 
    ## 6 BEJI92~5282 HBkZvdhT   A                 4          3     1 1.03  1.06 
    ## # ℹ 3 more variables: meanAbundance <dbl>, medianAbundance <dbl>,
    ## #   interaction <chr>

You can also estimate the sample size needed to perform differential
expression analysis for each protein, given the `power`, `delta`, and
`sig.level`. The next figure shows the distribution of needed sample
sizes for all proteins with a power of 0.8 at significance level 0.05
for a two fold change (delta = 1).

``` r
x <- stats$power_t_test(delta = 1,power = 0.8, sig.level = 0.05)
x <- x |> dplyr::filter(group_ == "A") |> dplyr::arrange(desc(N),protein_Id)
prolfqua::format_table(x[1:7,], caption = "Sample size for each protein")
```

| protein_Id | peptide_Id | group\_ | nrReplicates | nrMeasured | nrNAs | sd | var | meanAbundance | medianAbundance | interaction | delta | N_exact | N |
|:---|:---|:---|---:|---:|---:|---:|---:|---:|---:|:---|---:|---:|---:|
| JcKVfU~9653 | PxGWyMJ2 | A | 4 | 4 | 0 | 5.137918 | 26.398202 | 42.72761 | 43.02208 | group_A | 1 | 415.35519 | 416 |
| JcKVfU~9653 | JLyXRwSB | A | 4 | 4 | 0 | 4.733966 | 22.410431 | 47.36502 | 48.54939 | group_A | 1 | 352.75648 | 353 |
| CGzoYe~2147 | mjHSHhoe | A | 4 | 4 | 0 | 3.806193 | 14.487107 | 36.57072 | 37.36518 | group_A | 1 | 228.37948 | 229 |
| JcKVfU~9653 | sxCTNN1v | A | 4 | 4 | 0 | 3.154612 | 9.951579 | 32.31884 | 33.18996 | group_A | 1 | 157.18365 | 158 |
| JcKVfU~9653 | zYlugPP9 | A | 4 | 4 | 0 | 2.938960 | 8.637486 | 28.15056 | 26.97787 | group_A | 1 | 136.55621 | 137 |
| JcKVfU~9653 | PxFbkh7d | A | 4 | 4 | 0 | 2.555797 | 6.532097 | 34.92933 | 35.81244 | group_A | 1 | 103.50848 | 104 |
| JcKVfU~9653 | 9LMQBevj | A | 4 | 4 | 0 | 2.367080 | 5.603067 | 35.75243 | 35.78227 | group_A | 1 | 88.92622 | 89 |

Sample size for each protein

``` r
x |> ggplot2::ggplot(ggplot2::aes(x = N)) +
  ggplot2::geom_histogram() +
  ggplot2::facet_wrap(~delta) +
  ggplot2::coord_cartesian(xlim = c(0, 100)) +
  prolfqua::theme_prolfqua()
```

![Distribution of the required sample sizes for two fold change
thresholds for all the
proteins.](QualityControlAndSampleSizeEstimation_files/figure-html/unnamed-chunk-1-1.png)

Distribution of the required sample sizes for two fold change thresholds
for all the proteins.

### Sample-size planning with an FDR target

For many simultaneous tests, the Jung/Liu–Hwang relationship converts
the target FDR, assumed null-feature proportion (`pi0`) and target
average power into a per-test significance level (Jung 2005; Liu and
Hwang 2007). Pass this threshold to the existing protein or SD-quantile
methods. Here we plan differences of 0.05 and 0.1 on the transformed
response scale, within the range of this pilot’s within-group variation.

``` r
alpha <- prolfqua::fdr_sig_level(fdr = 0.05, pi0 = 0.95, power = 0.8)
fdr_quantiles <- stats$power_t_test_quantiles(
  delta = c(0.05, 0.1), power = 0.8, sig.level = alpha
) |>
  dplyr::filter(group_ != "All")
prolfqua::format_table(fdr_quantiles, "FDR planning: samples per group by SD quantile")
```

| group\_ | probs | quantiles | sdtrimmed |    N_exact |      N | delta |
|:--------|------:|----------:|----------:|-----------:|-------:|------:|
| A       |  0.10 | 0.7456273 | 0.7456273 |   6771.622 |   6772 |  0.05 |
| A       |  0.25 | 1.0229597 | 1.0229597 |  12743.709 |  12744 |  0.05 |
| A       |  0.50 | 1.5764336 | 1.5764336 |  30261.047 |  30262 |  0.05 |
| A       |  0.75 | 2.2614407 | 2.2614407 |  62270.987 |  62271 |  0.05 |
| A       |  0.90 | 3.3500866 | 3.3500866 | 136652.797 | 136653 |  0.05 |
| A       |  0.10 | 0.7456273 | 0.7456273 |   1694.661 |   1695 |  0.10 |
| A       |  0.25 | 1.0229597 | 1.0229597 |   3187.683 |   3188 |  0.10 |
| A       |  0.50 | 1.5764336 | 1.5764336 |   7567.017 |   7568 |  0.10 |
| A       |  0.75 | 2.2614407 | 2.2614407 |  15569.502 |  15570 |  0.10 |
| A       |  0.90 | 3.3500866 | 3.3500866 |  34164.954 |  34165 |  0.10 |

FDR planning: samples per group by SD quantile

Alternatively, estimate a variance distribution from all pilot groups,
pooling the raw within-group variances using the observed replicate
counts. `power_fdr_pilot()` fits an inverse-gamma variance prior with
limma and averages ordinary two-sided t-test power over this prior and
the planned distribution of true non-null effects. `delta_se` is the
standard deviation of those effects, not the standard error of an
estimated mean. Supply effects on the same scale as the transformed
response. Neither effects nor `pi0` are estimated from the pilot.

``` r
pilot_plan <- transformed$get_stats()$power_fdr_pilot(
  delta_mean = 0.1, delta_se = 0.02, fdr = 0.05, power = 0.8,
  pi0 = 0.95, max_n = 100
)
pilot_plan[c("N", "power_achieved", "var_prior", "df_prior", "n_features_used")]
```

    ## $N
    ## [1] NA
    ## 
    ## $power_achieved
    ## [1] 0.005718926
    ## 
    ## $var_prior
    ## [1] 2.025205
    ## 
    ## $df_prior
    ## [1] 3.997282
    ## 
    ## $n_features_used
    ## [1] 28

`N` is the first integer sample count **per group** reaching the target
average power, or `NA` if the target is not reached by `max_n`. In the
latter case, `power_achieved` reports power at `max_n`. For
matrix-derived pilot estimates, call
`prolfqua::power_fdr_prior_n(var, df, ...)` directly with unweighted,
unmoderated per-feature variance estimates and their residual degrees of
freedom.

``` r
ggplot2::ggplot(pilot_plan$power_curve, ggplot2::aes(n, power)) +
  ggplot2::geom_line() +
  ggplot2::geom_hline(yintercept = 0.8, linetype = "dashed") +
  ggplot2::labs(x = "Samples per group", y = "Average power") +
  prolfqua::theme_prolfqua(grid = TRUE)
```

![Average power under the planned effect distribution and fitted
variance
prior.](QualityControlAndSampleSizeEstimation_files/figure-html/fdr-pilot-power-curve-1.png)

Average power under the planned effect distribution and fitted variance
prior.

These calculations assume a balanced two-group design, equal
within-group variances, independent effect and variance priors, and
independent tests (or an adequate approximation under weak dependence).
They use ordinary t-test degrees of freedom, so sample sizes are
conservative relative to a moderated test under the same model. The
fixed significance threshold gives the FDR planning bound once the
target power is reached; lower-power points on the curve need not meet
it. The specified FDR is a planning expectation under these assumptions,
not a guarantee for each realized experiment.

The `prolfqua` package is described in (Wolski et al. 2023).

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
    ## [1] BiocStyle_2.40.0
    ## 
    ## loaded via a namespace (and not attached):
    ##  [1] tidyselect_1.2.1      viridisLite_0.4.3     dplyr_1.2.1          
    ##  [4] farver_2.1.2          S7_1.0.1              fastmap_1.2.0        
    ##  [7] promises_1.5.0        digest_0.6.39         mime_0.13            
    ## [10] prolfqua_1.28.0       lifecycle_1.0.5       cluster_2.1.8.3      
    ## [13] statmod_1.5.2         magrittr_2.0.5        compiler_4.6.2       
    ## [16] rlang_1.3.0           sass_0.5.0            tools_4.6.2          
    ## [19] utf8_1.2.6            yaml_2.3.12           data.table_1.18.6.1  
    ## [22] knitr_1.52            labeling_0.4.3        htmlwidgets_1.6.4    
    ## [25] RColorBrewer_1.1-3    KernSmooth_2.23-27    withr_3.0.3          
    ## [28] purrr_1.2.2           BiocGenerics_0.58.1   desc_1.4.3           
    ## [31] grid_4.6.2            stats4_4.6.2          xtable_1.8-8         
    ## [34] colorspace_2.1-4      ggplot2_4.0.5         scales_1.4.0         
    ## [37] iterators_1.0.14      MASS_7.3-66           cli_3.6.6            
    ## [40] rmarkdown_2.32        crayon_1.5.3          ragg_1.5.2           
    ## [43] generics_0.1.4        otel_0.3.0            httr_1.4.9           
    ## [46] rjson_0.2.23          cachem_1.1.0          stringr_1.6.0        
    ## [49] splines_4.6.2         parallel_4.6.2        BiocManager_1.30.27  
    ## [52] matrixStats_1.5.0     vctrs_0.7.3           Matrix_1.7-6         
    ## [55] jsonlite_2.0.0        bookdown_0.48         IRanges_2.46.0       
    ## [58] GetoptLong_1.1.1      S4Vectors_0.50.3      ggrepel_0.9.8        
    ## [61] clue_0.3-68           systemfonts_1.3.5     crosstalk_1.2.2      
    ## [64] foreach_1.5.2         limma_3.68.5          plotly_4.12.1        
    ## [67] tidyr_1.3.2           jquerylib_0.1.4       glue_1.8.1           
    ## [70] pkgdown_2.2.1         codetools_0.2-20      shape_1.4.6.1        
    ## [73] stringi_1.8.9         gtable_0.3.6          later_1.4.8          
    ## [76] ComplexHeatmap_2.28.0 tibble_3.3.1          pillar_1.11.1        
    ## [79] htmltools_0.5.9       circlize_0.4.18       R6_2.6.1             
    ## [82] textshaping_1.1.0     doParallel_1.0.17     lattice_0.23-1       
    ## [85] evaluate_1.0.5        shiny_1.15.0          png_0.1-9            
    ## [88] httpuv_1.6.17         bslib_0.12.0          Rcpp_1.1.2           
    ## [91] nlme_3.1-171          mgcv_1.9-4            xfun_0.63            
    ## [94] fs_2.1.0              pkgconfig_2.0.3       GlobalOptions_0.1.4

## References

Jung, Sin-Ho. 2005. “Sample Size for FDR-Control in Microarray Data
Analysis.” *Bioinformatics* 21 (14): 3097–3104.
<https://doi.org/10.1093/bioinformatics/bti456>.

Liu, Peng, and J. T. Gene Hwang. 2007. “Quick Calculation for Sample
Size While Controlling False Discovery Rate with Application to
Microarray Analysis.” *Bioinformatics* 23 (6): 739–46.
<https://doi.org/10.1093/bioinformatics/btl664>.

Wolski, Witold E., Paolo Nanni, Jonas Grossmann, Maria d’Errico, Ralph
Schlapbach, and Christian Panse. 2023. “prolfqua: A Comprehensive
R-Package for Proteomics Differential Expression Analysis.” *Journal of
Proteome Research* 22 (4): 1092–1104.
<https://doi.org/10.1021/acs.jproteome.2c00441>.
