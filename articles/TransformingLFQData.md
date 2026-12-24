# Transforming and calibrating LFQ data

## The active response

`LFQData` holds the measurements and their configuration. Its
`response()` method gives the name of the intensity column used by
downstream operations.
[`transform_lfqdata()`](https://fgcz.github.io/prolfqua/reference/transform_lfqdata.md)
normalizes the response and
[`transform_response()`](https://fgcz.github.io/prolfqua/reference/transform_response.md)
applies a function such as `sqrt` to it; both return a new `LFQData` and
leave their input unchanged.

This example uses protein-level data from three samples. The two
standards, `StdA` and `StdB`, each have a constant amount across
samples. Their measured signals are doubled in `S2` and halved in `S3`
relative to `S1`.

``` r
library(prolfqua)

samples <- c("S1", "S2", "S3")
quant <- data.frame(
  protein_Id = rep(c("StdA", "StdB", "Target"), each = 3),
  sampleName = rep(samples, 3),
  raw.file = rep(paste0(samples, ".raw"), 3),
  condition = rep(c("Control", "Control", "Treatment"), 3),
  intensity = c(64, 128, 32, 256, 512, 128, 512, 1024, 512),
  nr_children = 1
)

cfg <- AnalysisConfiguration$new()
cfg$file_name <- "raw.file"
cfg$hierarchy <- list(protein_Id = "protein_Id")
cfg$factors <- list(condition = "condition")
cfg$set_response("intensity")
lfq <- build_lfqdata(quant, cfg)

logged <- transform_lfqdata(lfq, "log2")
logged$response()
#> [1] "log2_intensity"
head(logged$data_long()[c("protein_Id", "sampleName", lfq$response(), logged$response())])
#> # A tibble: 6 × 4
#>   protein_Id sampleName intensity log2_intensity
#>   <chr>      <chr>          <dbl>          <dbl>
#> 1 StdA       S1                64              6
#> 2 StdB       S1               256              8
#> 3 Target     S1               512              9
#> 4 StdA       S2               128              7
#> 5 StdB       S2               512              9
#> 6 Target     S2              1024             10
```

The log2 transformation expects positive measured intensities and
carries missing intensities through as `NA`. Convert zeros that encode
non-detection to `NA` before logging. The `is_transformed()` flag
records transformation status. Track the scale separately when using an
operation that requires a particular scale.

| Call | Operation on the active response |
|----|----|
| `transform_lfqdata(lfq, "log2")` | Take the base-2 logarithm of each intensity; `"none"` does the same, without further normalization. |
| `transform_lfqdata(lfq, "robscale")` | log2, then centre each sample by its median and scale by its relative median absolute deviation, restoring a common level based on the original medians. |
| `transform_lfqdata(lfq, "robscale", reference = subset)` | As `"robscale"`, with the medians and median absolute deviations estimated from a subset of features. |
| `transform_lfqdata(lfq, "robscale_lowcv")` | As `"robscale"`, with the medians and median absolute deviations estimated from the low-CV features, selected without group labels as DIA-NN’s global normalization selects them: the half of the features observed in every sample with the lowest standard deviation across samples. A sample that detects fewer low-intensity features gets a smaller offset than with `"robscale"`. |
| `transform_lfqdata(lfq, "vsn")` | Fit a variance-stabilizing transformation to the raw intensity matrix ([`vsn::justvsn()`](https://rdrr.io/pkg/vsn/man/justvsn.html)). |
| `transform_lfqdata(lfq, "center_to_reference", reference = subset)` | Subtract the median of reference features per sample (see below). |
| `transform_lfqdata(lfq, "subtract_offsets", offsets = offsets)` | Subtract one given log2 offset per sample (see below). |
| `transform_response(lfq, "asinh")` | Apply one function to every intensity: `"log2"`, `"log"`, `"exp"`, `"exp2"` ($`2^x`$), `"sqrt"` or `"asinh"`. |

## Calibrate against internal standards

Internal standards are reference proteins measured in the same samples
as the targets. Select proteins expected to have stable amounts across
samples. `transform_lfqdata(method = "center_to_reference")` subtracts
the median log2 intensity of the reference proteins from every feature
in each sample. The median of the reference proteins is then zero in
each sample. When all reference intensities of a sample are missing, it
stops and names the sample.

``` r
reference_ids <- data.frame(protein_Id = c("StdA", "StdB"))
reference <- logged$get_subset(reference_ids)
calibrated_internal <- transform_lfqdata(logged, "center_to_reference", reference = reference)
```

In prolfquapp, give the measured protein IDs in the DEA YAML under
`processing_options$internal`. For a protein-level analysis,
`transform: none` means a log2 transform without additional global
normalization. With `internal` configured, prolfquapp centres the data
with `transform_lfqdata(method = "center_to_reference")`, which stops
and lists the sample IDs without a finite reference intensity.

``` yaml
processing_options:
  transform: none
  internal: [StdA, StdB]
```

The VSN and robscale paths centre on their respective transformed
scales. For nested analyses, prolfquapp uses the internal standards for
the protein abundances shown in the report. The peptide model uses the
transformed peptide data before that protein-level centring.

## Apply offsets from external calibrants

Use `transform_lfqdata(method = "subtract_offsets")` when the correction
comes from measurements outside the LFQ table. Supply one finite log2
offset per sample, named by the configured sample ID. For example,
suppose an external calibrant has a reference signal of 128, and you
have matched one calibrant measurement to each sample. Divide each
measured signal by 128 to obtain the fold change in response, then take
its log2.

``` r
external <- data.frame(
  sampleName = c("S3", "S1", "S2"),
  measured_intensity = c(64, 128, 256)
)
offsets <- setNames(log2(external$measured_intensity / 128), external$sampleName)
offsets
#> S3 S1 S2 
#> -1  0  1

calibrated_external <- transform_lfqdata(logged, "subtract_offsets", offsets = offsets)
```

The order of the calibrant rows can differ from the order in the LFQ
table. The offsets are matched by sample ID; missing, duplicate or
unknown IDs are rejected. The caller is responsible for establishing
that the external measurement tracks a multiplicative effect shared by
the features in that sample.

If the log2 intensity is $`y`$ and the offset is $`d`$, the calibrated
intensity is $`y - d`$. On the original scale this divides the
measurement by $`2^d`$. All features in a sample receive the same shift,
which preserves within-sample log2 differences. Between-sample
differences change by the difference between their offsets.

## Compare the two calibrations

``` r
target_values <- function(lfq) {
  rows <- lfq$data_long()
  target <- rows[rows$protein_Id == "Target", ]
  setNames(target[[lfq$response()]], target$sampleName)[samples]
}

knitr::kable(
  data.frame(
    Sample = samples,
    `Original log2` = unname(target_values(logged)),
    `Internal standards` = unname(target_values(calibrated_internal)),
    `External calibrant` = unname(target_values(calibrated_external)),
    check.names = FALSE
  ),
  caption = "Target log2 intensity before and after calibration."
)
```

| Sample | Original log2 | Internal standards | External calibrant |
|:-------|--------------:|-------------------:|-------------------:|
| S1     |             9 |                  2 |                  9 |
| S2     |            10 |                  2 |                  9 |
| S3     |             9 |                  3 |                 10 |

Target log2 intensity before and after calibration.

Both calibrations recover a target that is equal in `S1` and `S2` and
twice as abundant in `S3`. The absolute log2 levels differ because
internal centring puts the reference median at zero, while the external
offsets are anchored to the calibrant’s reference signal of 128. The
example treats them as two estimates of the same sample effect, so it
applies each to a separate copy of the logged data.

## Check a normalization

Two checks compare normalizations on the same data.
[`summarize_variance_explained()`](https://fgcz.github.io/prolfqua/reference/summarize_variance_explained.md)
fits the model per feature and reports how much of the variance the
factors explain;
[`pooled_variance_explained()`](https://fgcz.github.io/prolfqua/reference/pooled_variance_explained.md)
pools it over features.
[`null_split_check()`](https://fgcz.github.io/prolfqua/reference/null_split_check.md)
splits the samples of each group at random into two pseudo-groups and
tests one against the other. No feature differs between pseudo-groups,
so a calibrated pipeline gives about 5% of p-values below 0.05, no
feature with FDR \< 0.05, and a small Kolmogorov-Smirnov distance
(`ks_D`) of the p-values from the uniform distribution.

The simulated data have 200 proteins in three groups of six samples.
Each sample gets a random shift on the log2 scale, as from unequal
loading.

``` r
sim <- sim_lfq_data(n_proteins = 200, n_per_group = 6, with_missing = FALSE, seed = 1)
shifted <- sim$data
sample_ids <- unique(shifted$sampleName)
set.seed(2)
shift <- setNames(rnorm(length(sample_ids), sd = 1), sample_ids)
shifted$abundance <- 2^(shifted$abundance + unname(shift[shifted$sampleName]))
raw <- LFQData$new(shifted, sim$config)
raw <- raw$with_config("is_response_transformed", FALSE) # back on the intensity scale

normalized <- list(
  log2 = transform_lfqdata(raw, "log2"),
  robscale = transform_lfqdata(raw, "robscale")
)
```

The share of variance explained by the groups rises when `robscale`
removes the sample shifts:

``` r
pooled <- lapply(normalized, function(x) pooled_variance_explained(summarize_variance_explained(x)))
knitr::kable(
  data.frame(
    normalization = names(pooled),
    group_eta2 = vapply(pooled, function(p) p$eta2[p$term == "group_"], numeric(1))
  ),
  digits = 3,
  row.names = FALSE,
  caption = "Share of variance explained by the groups, pooled over proteins."
)
```

| normalization | group_eta2 |
|:--------------|-----------:|
| log2          |      0.457 |
| robscale      |      0.536 |

Share of variance explained by the groups, pooled over proteins.

R^2 rises with any added factor, even without an effect, so read it as a
check of a normalization, not as a criterion to pick one. The null split
is the calibration test:

``` r
null_splits <- lapply(normalized, null_split_check, method = "lm", n_splits = 10, seed = 1)
knitr::kable(
  data.frame(
    normalization = names(null_splits),
    p_below_0.05 = vapply(null_splits, function(r) median(r$p_below_0.05), numeric(1)),
    n_FDR_below_0.05 = vapply(null_splits, function(r) max(r$n_FDR_below_0.05), numeric(1)),
    ks_D = vapply(null_splits, function(r) median(r$ks_D), numeric(1))
  ),
  digits = 3,
  row.names = FALSE,
  caption = "Null split over 10 random splits: median share of p-values below 0.05, largest number of features with FDR < 0.05, median KS distance."
)
```

| normalization | p_below_0.05 | n_FDR_below_0.05 | ks_D |
|:--------------|-------------:|-----------------:|-----:|
| log2          |        0.028 |                0 | 0.18 |
| robscale      |        0.048 |                0 | 0.06 |

Null split over 10 random splits: median share of p-values below 0.05,
largest number of features with FDR \< 0.05, median KS distance.

Without normalization the sample shifts move all proteins of a split in
the same direction, so the p-values of a split are not uniform. After
`robscale` the share of p-values below 0.05 is close to 5% and the KS
distance is small.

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
#> [1] prolfqua_1.35.0  BiocStyle_2.40.0
#> 
#> loaded via a namespace (and not attached):
#>  [1] sass_0.5.0          utf8_1.2.6          generics_0.1.4     
#>  [4] tidyr_1.3.2         stringi_1.8.9       hms_1.1.4          
#>  [7] digest_0.6.39       magrittr_2.0.5      evaluate_1.0.5     
#> [10] grid_4.6.2          RColorBrewer_1.1-3  bookdown_0.48      
#> [13] fastmap_1.2.0       jsonlite_2.1.0      ggrepel_0.9.8      
#> [16] progress_1.2.3      limma_3.68.5        BiocManager_1.30.28
#> [19] purrr_1.3.0         scales_1.4.0        textshaping_1.1.0  
#> [22] jquerylib_0.1.4     cli_3.6.6           crayon_1.5.3       
#> [25] rlang_1.3.0         withr_3.0.3         cachem_1.1.0       
#> [28] yaml_2.3.12         otel_0.3.0          tools_4.6.2        
#> [31] dplyr_1.2.1         ggplot2_4.0.5       vctrs_0.7.4        
#> [34] R6_2.6.1            lifecycle_1.0.5     stringr_1.6.0      
#> [37] fs_2.1.0            htmlwidgets_1.6.4   MASS_7.3-66        
#> [40] ragg_1.6.0          pkgconfig_2.0.3     desc_1.4.3         
#> [43] pkgdown_2.2.1       pillar_1.11.1       bslib_0.12.0       
#> [46] gtable_0.3.6        glue_1.8.1          Rcpp_1.1.2         
#> [49] statmod_1.5.3       systemfonts_1.3.6   xfun_0.64          
#> [52] tibble_3.3.1        tidyselect_1.2.1    knitr_1.53         
#> [55] farver_2.1.2        htmltools_0.5.9     rmarkdown_2.33     
#> [58] compiler_4.6.2      prettyunits_1.2.0   S7_1.0.1
```
