# GAMP

## Introduction

GAMP is the nearest-neighbor version of KAMP. Where KAMP adjusts
Ripley’s K function, GAMP adjusts the nearest-neighbor G function, which
is the distribution of distances from each point to its nearest
neighbor. As with KAMP, GAMP computes the exact expectation and variance
of G under a permutation null (what you’d see if the marks were randomly
reassigned among the existing cell locations) without actually running
any permutations!

If you haven’t already, we’d suggest reading the KAMP vignette first
([`vignette("kamp", package = "KAMP")`](https://dliao1.github.io/KAMP/articles/kamp.md))
since it covers most of the background. This vignette is just a quick
walkthrough of GAMP.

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
#>        r     g theo_csr gamp_csr   gamp
#>    <dbl> <dbl>    <dbl>    <dbl>  <dbl>
#>  1     0 0       0        0      0     
#>  2     5 0.242   0.0133   0.0143 0.228 
#>  3    10 0.481   0.0522   0.0899 0.391 
#>  4    15 0.644   0.114    0.194  0.449 
#>  5    20 0.713   0.193    0.311  0.401 
#>  6    25 0.768   0.285    0.431  0.337 
#>  7    30 0.806   0.383    0.544  0.263 
#>  8    35 0.830   0.482    0.641  0.189 
#>  9    40 0.862   0.576    0.722  0.139 
#> 10    45 0.872   0.662    0.789  0.0831
#> 11    50 0.893   0.738    0.841  0.0522
#> 12    55 0.907   0.803    0.880  0.0264
#> 13    60 0.924   0.855    0.910  0.0137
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
#>        r     g theo_csr gamp_csr   gamp       var    pvalue
#>    <dbl> <dbl>    <dbl>    <dbl>  <dbl>     <dbl>     <dbl>
#>  1     0 0       0        0      0      0         1   e+  0
#>  2     5 0.242   0.0133   0.0143 0.228  0.0000969 6.83e-119
#>  3    10 0.481   0.0522   0.0899 0.391  0.000540  7.37e- 64
#>  4    15 0.644   0.114    0.194  0.449  0.000974  2.74e- 47
#>  5    20 0.713   0.193    0.311  0.401  0.00124   2.15e- 30
#>  6    25 0.768   0.285    0.431  0.337  0.00130   5.07e- 21
#>  7    30 0.806   0.383    0.544  0.263  0.00120   1.80e- 14
#>  8    35 0.830   0.482    0.641  0.189  0.00102   1.47e-  9
#>  9    40 0.862   0.576    0.722  0.139  0.000817  5.69e-  7
#> 10    45 0.872   0.662    0.789  0.0831 0.000632  4.75e-  4
#> 11    50 0.893   0.738    0.841  0.0522 0.000480  8.65e-  3
#> 12    55 0.907   0.803    0.880  0.0264 0.000363  8.29e-  2
#> 13    60 0.924   0.855    0.910  0.0137 0.000274  2.04e-  1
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
#>        r      g theo_csr gamp_csr     gamp       var pvalue
#>    <dbl>  <dbl>    <dbl>    <dbl>    <dbl>     <dbl>  <dbl>
#>  1     0 0       0        0        0       0          1    
#>  2     5 0       0.00643  0.00694 -0.00694 0.0000969  0.759
#>  3    10 0       0.0255   0.0444  -0.0444  0.000598   0.965
#>  4    15 0.0141  0.0564   0.0994  -0.0853  0.00126    0.992
#>  5    20 0.0141  0.0980   0.166   -0.152   0.00197    1.000
#>  6    25 0.0423  0.149    0.242   -0.200   0.00263    1.000
#>  7    30 0.127   0.207    0.323   -0.196   0.00317    1.000
#>  8    35 0.155   0.271    0.403   -0.248   0.00353    1.000
#>  9    40 0.169   0.338    0.480   -0.311   0.00372    1.000
#> 10    45 0.197   0.407    0.553   -0.356   0.00374    1.000
#> 11    50 0.211   0.475    0.620   -0.409   0.00363    1.000
#> 12    55 0.239   0.542    0.680   -0.440   0.00341    1.000
#> 13    60 0.254   0.605    0.732   -0.478   0.00313    1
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
#>        r     g theo_csr gamp_csr   gamp
#>    <dbl> <dbl>    <dbl>    <dbl>  <dbl>
#>  1     0 0      0         0      0     
#>  2     5 0.195  0.00970   0.0102 0.185 
#>  3    10 0.4    0.0382    0.0670 0.333 
#>  4    15 0.557  0.0840    0.146  0.411 
#>  5    20 0.643  0.144     0.240  0.403 
#>  6    25 0.690  0.216     0.341  0.350 
#>  7    30 0.748  0.296     0.441  0.307 
#>  8    35 0.781  0.380     0.534  0.247 
#>  9    40 0.819  0.464     0.618  0.201 
#> 10    45 0.838  0.546     0.693  0.146 
#> 11    50 0.862  0.623     0.754  0.108 
#> 12    55 0.871  0.692     0.805  0.0664
#> 13    60 0.881  0.754     0.846  0.0348
```

## Notes

Most input checks are the same as for
[`kamp()`](https://dliao1.github.io/KAMP/reference/kamp.md) (see the
KAMP vignette), with two differences. GAMP only supports
`correction = "none"` right now, so any other correction gives an error.
Also, bivariate G isn’t symmetric: the distance from each cytotoxic T
cell to its nearest helper T cell would be different than the reverse,
so swapping `mark1` and `mark2` does change the results!

See [`?gamp`](https://dliao1.github.io/KAMP/reference/gamp.md) for all
the arguments. If you run into problems, feel free to open an issue on
[GitHub](https://github.com/dliao1/KAMP/issues).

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
#>  [1] gtable_0.3.6           xfun_0.63              bslib_0.12.0          
#>  [4] spatstat.sparse_3.2-0  lattice_0.23-1         tzdb_0.5.0            
#>  [7] vctrs_0.7.3            tools_4.6.2            spatstat.utils_3.2-6  
#> [10] generics_0.1.4         goftest_1.2-3          pkgconfig_2.0.3       
#> [13] Matrix_1.7-6           RColorBrewer_1.1-3     S7_1.0.0              
#> [16] desc_1.4.3             lifecycle_1.0.5        compiler_4.6.2        
#> [19] farver_2.1.2           deldir_2.0-4           textshaping_1.1.0     
#> [22] spatstat.explore_3.8-5 htmltools_0.5.9        sass_0.5.0            
#> [25] yaml_2.3.12            pillar_1.11.1          pkgdown_2.2.1         
#> [28] jquerylib_0.1.4        cachem_1.1.0           spatstat.univar_3.2-1 
#> [31] abind_1.4-8            nlme_3.1-171           spatstat.geom_3.8-4   
#> [34] tidyselect_1.2.1       digest_0.6.39          stringi_1.8.9         
#> [37] labeling_0.4.3         polyclip_1.10-7        fastmap_1.2.0         
#> [40] grid_4.6.2             cli_3.6.6              magrittr_2.0.5        
#> [43] spatstat.data_3.1-9    withr_3.0.3            tensor_1.5.1          
#> [46] scales_1.4.0           timechange_0.4.0       rmarkdown_2.32        
#> [49] otel_0.3.0             scSpatialSIM_0.1.4     ragg_1.5.2            
#> [52] hms_1.1.4              evaluate_1.0.5         knitr_1.52            
#> [55] rlang_1.3.0            Rcpp_1.1.2             spatstat.random_3.5-2 
#> [58] glue_1.8.1             jsonlite_2.0.0         R6_2.6.1              
#> [61] systemfonts_1.3.4      fs_2.1.0
```
