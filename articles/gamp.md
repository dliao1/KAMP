# GAMP

## Introduction

GAMP is the nearest-neighbor version of KAMP. Where KAMP adjusts
Ripley’s K function, GAMP adjusts the **nearest-neighbor G function**:
the distribution of distances from each point to its nearest neighbor.
As with KAMP, GAMP computes the exact expectation and variance of G
under a permutation null (what you’d see if the marks were randomly
reassigned among the existing cell locations) without actually running
any permutations.

If you haven’t already, we’d suggest reading the KAMP vignette first
([`vignette("kamp", package = "KAMP")`](https://dliao1.github.io/KAMP/articles/kamp.md))
since it covers most of the background. This vignette is just a quick
walkthrough of GAMP.

## Background

For a radius `r`, G(r) is the fraction of `mark1` points whose nearest
neighbor is within distance `r`. If G is higher than expected, points
have neighbors closer than expected (clustering); if it’s lower, they’re
more spread out.

Univariate G uses the distance from each `mark1` point to its nearest
*other* `mark1` point, and bivariate G uses the distance from each
`mark1` point to its nearest `mark2` point.

GAMP currently only supports `correction = "none"` (no edge correction).

## Setup

``` r

library(KAMP)
library(tidyverse)
#> ── Attaching core tidyverse packages ──────────────────────── tidyverse 2.0.0 ──
#> ✔ dplyr     1.2.1     ✔ readr     2.2.0
#> ✔ forcats   1.0.1     ✔ stringr   1.6.0
#> ✔ ggplot2   4.0.4     ✔ tibble    3.3.1
#> ✔ lubridate 1.9.5     ✔ tidyr     1.3.2
#> ✔ purrr     1.2.2     
#> ── Conflicts ────────────────────────────────────────── tidyverse_conflicts() ──
#> ✖ dplyr::filter() masks stats::filter()
#> ✖ dplyr::lag()    masks stats::lag()
#> ℹ Use the conflicted package (<http://conflicted.r-lib.org/>) to force all conflicts to become errors
set.seed(50)
```

## Quick Start

[`gamp()`](https://dliao1.github.io/KAMP/reference/gamp.md) works almost
exactly like
[`kamp()`](https://dliao1.github.io/KAMP/reference/kamp.md): it takes
either a `ppp` object or a data.frame with `x`/`y` columns and a marks
column (named by `mark_var`), a vector of radii, and the marks you’re
interested in. Like the KAMP vignette, we’ll use the first image from
`ovarian_df` (see
[`?ovarian_df`](https://dliao1.github.io/KAMP/reference/ovarian_df.md)).

``` r

data(ovarian_df)
ids <- unique(ovarian_df$sample_id)
one_sample <- ovarian_df %>% filter(sample_id == ids[1])

quick_gamp <- gamp(df = one_sample,
                   rvals = seq(0, 60, by = 5),
                   univariate = TRUE,
                   mark_var = "immune",
                   mark1 = "immune")
#> We expect the dataframe to be a single point process. If you have multiple point processes, subset the dataframe by ID and please run KAMP separately for each process.
quick_gamp
#> # A tibble: 13 × 5
#>        r      g theo_csr gamp_csr   gamp
#>    <dbl>  <dbl>    <dbl>    <dbl>  <dbl>
#>  1     0 0        0        0      0     
#>  2     5 0.0674   0.0128   0.0102 0.0573
#>  3    10 0.284    0.0503   0.0817 0.203 
#>  4    15 0.416    0.110    0.179  0.238 
#>  5    20 0.540    0.187    0.286  0.253 
#>  6    25 0.636    0.276    0.397  0.240 
#>  7    30 0.698    0.372    0.503  0.195 
#>  8    35 0.718    0.469    0.598  0.121 
#>  9    40 0.774    0.562    0.680  0.0942
#> 10    45 0.809    0.648    0.749  0.0606
#> 11    50 0.850    0.725    0.805  0.0458
#> 12    55 0.900    0.790    0.848  0.0523
#> 13    60 0.903    0.844    0.882  0.0209
```

The output has one row per radius `r`, with:

- `g`: the observed G.
- `theo_csr`: the theoretical G under CSR,
  `1 - exp(-lambda * pi * r^2)`, where `lambda` is the density of the
  neighbor points (`mark1` for univariate, `mark2` for bivariate).
- `gamp_csr`: the GAMP expectation of G under the permutation null.
- `gamp`: the difference `g - gamp_csr`.

## Univariate

### Visualizing the image

Before running the analysis, let’s look at the first image. Immune cells
are in red and background cells are in grey.

``` r

one_sample %>%
  arrange(immune == "immune") %>% # draw immune cells on top
  ggplot(aes(x, y, color = immune)) +
  geom_point(size = 1) +
  scale_color_manual(values = c(immune = "#B2182B", background = "grey85")) +
  guides(color = guide_legend(override.aes = list(size = 3))) +
  coord_equal() +
  labs(title = "Image 1", color = NULL) +
  theme_minimal() +
  theme(legend.position = "bottom")
```

![](gamp_files/figure-html/unnamed-chunk-4-1.png)

### Expectation

Here we look at how close immune cells are to other immune cells in the
first image.

``` r

univ_gamp <- gamp(one_sample,
                  rvals = seq(0, 60, by = 5),
                  univariate = TRUE,
                  mark_var = "immune",
                  mark1 = "immune")
#> We expect the dataframe to be a single point process. If you have multiple point processes, subset the dataframe by ID and please run KAMP separately for each process.

univ_gamp %>%
  pivot_longer(c(g, theo_csr, gamp_csr), names_to = "series") %>%
  ggplot(aes(x = r, y = value, color = series, linetype = series)) +
  geom_line(linewidth = 1) +
  scale_color_manual(values = c(theo_csr = "black", gamp_csr = "blue", g = "red")) +
  scale_linetype_manual(values = c(theo_csr = "solid", gamp_csr = "solid", g = "dotted")) +
  labs(title = "Univariate GAMP Expectation", x = "r", y = "G(r)",
       color = "Series", linetype = "Series") +
  theme_minimal()
```

![](gamp_files/figure-html/unnamed-chunk-5-1.png)

Looking at this graph, the black line is the theoretical G under CSR,
the blue line is the GAMP expectation under permutation null, and the
red line is the observed G. It’s clear that, while both the theoretical
and GAMP expectations are below the observed G, the GAMP expectation is
much closer to the observed G. GAMP is accounting for the inhomogeneity
of the tissue layout.

### Variance and p-values

Setting `variance = TRUE` adds two columns to the output of
[`gamp()`](https://dliao1.github.io/KAMP/reference/gamp.md):

- `var`: The variance of G under the permutation null.
- `pvalue`: A one-sided p-value for G being larger than expected
  (clustering), using a normal approximation.

``` r

univ_gamp_var <- gamp(one_sample,
                      rvals = seq(0, 60, by = 5),
                      univariate = TRUE,
                      mark_var = "immune",
                      mark1 = "immune",
                      variance = TRUE)
#> We expect the dataframe to be a single point process. If you have multiple point processes, subset the dataframe by ID and please run KAMP separately for each process.
univ_gamp_var
#> # A tibble: 13 × 7
#>        r      g theo_csr gamp_csr   gamp       var   pvalue
#>    <dbl>  <dbl>    <dbl>    <dbl>  <dbl>     <dbl>    <dbl>
#>  1     0 0        0        0      0      0         1   e+ 0
#>  2     5 0.0674   0.0128   0.0102 0.0573 0.0000589 4.32e-14
#>  3    10 0.284    0.0503   0.0817 0.203  0.000421  2.49e-23
#>  4    15 0.416    0.110    0.179  0.238  0.000779  8.73e-18
#>  5    20 0.540    0.187    0.286  0.253  0.00101   8.39e-16
#>  6    25 0.636    0.276    0.397  0.240  0.00110   2.34e-13
#>  7    30 0.698    0.372    0.503  0.195  0.00106   9.96e-10
#>  8    35 0.718    0.469    0.598  0.121  0.000937  4.03e- 5
#>  9    40 0.774    0.562    0.680  0.0942 0.000785  3.87e- 4
#> 10    45 0.809    0.648    0.749  0.0606 0.000634  8.08e- 3
#> 11    50 0.850    0.725    0.805  0.0458 0.000500  2.03e- 2
#> 12    55 0.900    0.790    0.848  0.0523 0.000393  4.14e- 3
#> 13    60 0.903    0.844    0.882  0.0209 0.000306  1.16e- 1
```

``` r

univ_gamp_var %>%
  mutate(lower = gamp_csr - 1.96 * sqrt(var),
         upper = gamp_csr + 1.96 * sqrt(var)) %>%
  ggplot(aes(x = r)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), fill = "blue", alpha = 0.15) +
  geom_line(aes(y = theo_csr, color = "theo_csr"), linewidth = 1) +
  geom_line(aes(y = gamp_csr, color = "gamp_csr"), linewidth = 1) +
  geom_line(aes(y = g, color = "g"), linewidth = 1, linetype = "dotted") +
  scale_color_manual(values = c(theo_csr = "black", gamp_csr = "blue", g = "red")) +
  labs(title = "Observed G vs. GAMP expectation (±1.96 SD)",
       x = "r", y = "G(r)", color = "Series") +
  theme_minimal()
```

![](gamp_files/figure-html/unnamed-chunk-7-1.png)

## Bivariate

For bivariate GAMP, we set `univariate = FALSE` and give both marks.
Here we’re interested in how close each cytotoxic T cell is to its
nearest helper T cell.

Here’s the same image, now colored by the two cell types we’re
comparing. All other cells are in grey.

``` r

one_sample %>%
  mutate(cell_type = if_else(phenotype %in% c("cytotoxic t cell", "helper t cell"),
                             as.character(phenotype), "other")) %>%
  arrange(cell_type != "other") %>% # draw the two T cell types on top
  ggplot(aes(x, y, color = cell_type)) +
  geom_point(size = 1) +
  scale_color_manual(values = c("cytotoxic t cell" = "#B2182B",
                                "helper t cell" = "#2166AC",
                                "other" = "grey85")) +
  guides(color = guide_legend(override.aes = list(size = 3))) +
  coord_equal() +
  labs(title = "Image 1", color = NULL) +
  theme_minimal() +
  theme(legend.position = "bottom")
```

![](gamp_files/figure-html/unnamed-chunk-8-1.png)

``` r

biv_gamp_var <- gamp(one_sample,
                     rvals = seq(0, 60, by = 5),
                     univariate = FALSE,
                     mark_var = "phenotype",
                     mark1 = "cytotoxic t cell",
                     mark2 = "helper t cell",
                     variance = TRUE)
#> We expect the dataframe to be a single point process. If you have multiple point processes, subset the dataframe by ID and please run KAMP separately for each process.
biv_gamp_var
#> # A tibble: 13 × 7
#>        r       g theo_csr gamp_csr    gamp        var pvalue
#>    <dbl>   <dbl>    <dbl>    <dbl>   <dbl>      <dbl>  <dbl>
#>  1     0 0        0       0        0       0          1     
#>  2     5 0.00429  0.00102 0.000814 0.00348 0.00000350 0.0314
#>  3    10 0.00858  0.00408 0.00674  0.00185 0.0000287  0.365 
#>  4    15 0.0172   0.00915 0.0156   0.00158 0.0000662  0.423 
#>  5    20 0.0343   0.0162  0.0267   0.00759 0.000114   0.239 
#>  6    25 0.0601   0.0252  0.0403   0.0197  0.000172   0.0664
#>  7    30 0.0901   0.0361  0.0562   0.0339  0.000241   0.0144
#>  8    35 0.0944   0.0488  0.0739   0.0206  0.000318   0.125 
#>  9    40 0.107    0.0633  0.0933   0.0140  0.000404   0.244 
#> 10    45 0.129    0.0794  0.114    0.0143  0.000498   0.261 
#> 11    50 0.142    0.0971  0.137    0.00458 0.000599   0.426 
#> 12    55 0.185    0.116   0.161    0.0239  0.000706   0.184 
#> 13    60 0.202    0.137   0.186    0.0159  0.000821   0.290
```

``` r

biv_gamp_var %>%
  pivot_longer(c(g, theo_csr, gamp_csr), names_to = "series") %>%
  ggplot(aes(x = r, y = value, color = series, linetype = series)) +
  geom_line(linewidth = 1) +
  scale_color_manual(values = c(theo_csr = "black", gamp_csr = "blue", g = "red")) +
  scale_linetype_manual(values = c(theo_csr = "solid", gamp_csr = "solid", g = "dotted")) +
  labs(title = "Bivariate GAMP Expectation", x = "r", y = "G(r)",
       color = "Series", linetype = "Series") +
  theme_minimal()
```

![](gamp_files/figure-html/unnamed-chunk-10-1.png)

Here observed G is only slightly above the GAMP expectation, and most
p-values are not small, so there’s little evidence that cytotoxic T
cells sit especially close to helper T cells in this image.

## GAMP-lite (Thinning)

Like KAMP-lite, setting `thin = TRUE` randomly removes a proportion
`p_thin` of points before computing GAMP. This speeds things up on very
large images. As with KAMP, combining thinning with `variance = TRUE` is
not recommended.

``` r

univ_gamp_lite <- gamp(one_sample,
                       rvals = seq(0, 60, by = 5),
                       univariate = TRUE,
                       mark_var = "immune",
                       mark1 = "immune",
                       thin = TRUE,
                       p_thin = 0.3)
#> We expect the dataframe to be a single point process. If you have multiple point processes, subset the dataframe by ID and please run KAMP separately for each process.
univ_gamp_lite
#> # A tibble: 13 × 5
#>        r      g theo_csr gamp_csr   gamp
#>    <dbl>  <dbl>    <dbl>    <dbl>  <dbl>
#>  1     0 0       0        0       0     
#>  2     5 0.0549  0.00893  0.00706 0.0478
#>  3    10 0.211   0.0352   0.0577  0.153 
#>  4    15 0.308   0.0775   0.129   0.179 
#>  5    20 0.439   0.134    0.211   0.228 
#>  6    25 0.506   0.201    0.298   0.208 
#>  7    30 0.582   0.276    0.388   0.195 
#>  8    35 0.616   0.356    0.474   0.142 
#>  9    40 0.700   0.437    0.555   0.145 
#> 10    45 0.747   0.516    0.628   0.119 
#> 11    50 0.806   0.592    0.693   0.113 
#> 12    55 0.865   0.662    0.747   0.118 
#> 13    60 0.873   0.725    0.795   0.0787
```

## Troubleshooting

Most input checks are the same as for
[`kamp()`](https://dliao1.github.io/KAMP/reference/kamp.md) (see the
KAMP vignette). Two things that are specific to GAMP:

- GAMP only supports `correction = "none"` right now, so passing any
  other correction gives an error.
- Bivariate G isn’t symmetric. G for cytotoxic → helper (the distance
  from each cytotoxic T cell to its nearest helper T cell) is a
  different quantity from helper → cytotoxic, so swapping `mark1` and
  `mark2` will change the results.

## Next Steps

See [`?gamp`](https://dliao1.github.io/KAMP/reference/gamp.md) for all
the arguments, and
[`?gamp_expectation`](https://dliao1.github.io/KAMP/reference/gamp_expectation.md),
[`?gamp_variance`](https://dliao1.github.io/KAMP/reference/gamp_variance.md),
[`?gamp_expectation_biv`](https://dliao1.github.io/KAMP/reference/gamp_expectation_biv.md),
and
[`?gamp_variance_biv`](https://dliao1.github.io/KAMP/reference/gamp_variance_biv.md)
for the lower-level functions. If you run into problems, feel free to
open an issue on [GitHub](https://github.com/dliao1/KAMP/issues).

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
#>  [1] lubridate_1.9.5 forcats_1.0.1   stringr_1.6.0   dplyr_1.2.1    
#>  [5] purrr_1.2.2     readr_2.2.0     tidyr_1.3.2     tibble_3.3.1   
#>  [9] ggplot2_4.0.4   tidyverse_2.0.0 KAMP_0.0.0.9000
#> 
#> loaded via a namespace (and not attached):
#>  [1] gtable_0.3.6           xfun_0.62              bslib_0.12.0          
#>  [4] spatstat.sparse_3.2-0  lattice_0.23-1         tzdb_0.5.0            
#>  [7] vctrs_0.7.3            tools_4.6.2            spatstat.utils_3.2-6  
#> [10] generics_0.1.4         goftest_1.2-3          pkgconfig_2.0.3       
#> [13] Matrix_1.7-6           RColorBrewer_1.1-3     S7_0.2.2              
#> [16] desc_1.4.3             lifecycle_1.0.5        compiler_4.6.2        
#> [19] farver_2.1.2           deldir_2.0-4           textshaping_1.0.5     
#> [22] spatstat.explore_3.8-3 htmltools_0.5.9        sass_0.4.10           
#> [25] yaml_2.3.12            pillar_1.11.1          pkgdown_2.2.1         
#> [28] jquerylib_0.1.4        cachem_1.1.0           spatstat.univar_3.2-0 
#> [31] abind_1.4-8            nlme_3.1-171           spatstat.geom_3.8-3   
#> [34] tidyselect_1.2.1       digest_0.6.39          stringi_1.8.9         
#> [37] labeling_0.4.3         polyclip_1.10-7        fastmap_1.2.0         
#> [40] grid_4.6.2             cli_3.6.6              magrittr_2.0.5        
#> [43] spatstat.data_3.1-9    withr_3.0.3            tensor_1.5.1          
#> [46] scales_1.4.0           timechange_0.4.0       rmarkdown_2.32        
#> [49] otel_0.3.0             scSpatialSIM_0.1.4     ragg_1.5.2            
#> [52] hms_1.1.4              evaluate_1.0.5         knitr_1.52            
#> [55] rlang_1.3.0            Rcpp_1.1.2             spatstat.random_3.5-2 
#> [58] glue_1.8.1             jsonlite_2.0.0         R6_2.6.1              
#> [61] systemfonts_1.3.3      fs_2.1.0
```
