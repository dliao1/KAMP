# B-KAMP

## Introduction

B-KAMP (blocked KAMP) is a faster way to get a p-value for clustering or
colocalization. Computing the KAMP variance on a whole image gets slow
once images get large, so B-KAMP splits the image into smaller
rectangular blocks, computes a KAMP statistic in each block, and then
combines them into one z-statistic and p-value.

If you haven’t already, we’d suggest reading the KAMP vignette first
([`vignette("kamp", package = "KAMP")`](https://dliao1.github.io/KAMP/articles/kamp.md))
since it covers most of the background. The details of the method are in
the [B-KAMP paper](https://arxiv.org/abs/2606.12021); here we just walk
through how to run it.

## How it differs from KAMP

A few things work differently from KAMP:

- Blocks:
  [`bkamp_block()`](https://dliao1.github.io/KAMP/reference/bkamp_block.md)
  splits the image into rectangles that each have enough target and
  background cells. The blocks are found once and then reused at every
  radius.
  - Combining blocks: in each block, the KAMP statistic is standardized
    by its KAMP variance to give a block-level z-statistic. These are
    then combined into a single z-statistic using weights proportional
    to n_i / p_i, where n_i is the number of cells in block i and p_i is
    the proportion of target cells in that block (`mark1`, or `mark1`
    and `mark2` combined for bivariate).
- Radii: B-KAMP’s `rvals` aren’t in the units of the image. Each value
  gets multiplied by a block’s shorter side, so in essence we’re taking
  each block and calculating KAMP at a radius that’s a proportion of
  that block’s size (e.g. 0.1 = 10% of the block’s shorter side). KAMP,
  on the other hand, uses absolute radii.
- Output: you only get a z-statistic and p-value at each radius. So if
  your goal is to visualize K or KAMP curves at multiple radii, we
  recommend using
  [`kamp()`](https://dliao1.github.io/KAMP/reference/kamp.md) instead

### Choosing `rvals`

Since `rvals` are fractions of each block’s size, the same values work
for any image regardless of its size or units. We usually use
`c(0, 0.05, 0.1, 0.15, 0.2, 0.25)`, which follows the usual rule of
thumb for K of looking at radii up to a quarter of the window’s shorter
side. If you only want one radius, `0.1` or `0.15` are reasonable
choices.

`0` will always give `NA`, and very small radii like `0.025` can also
give `NA` if some blocks are very thin (a block with no pairs of cells
that close together has no variance).

## Setup

``` r

library(KAMP)
library(tidyverse)
#> ── Attaching core tidyverse packages ──────────────────────── tidyverse 2.0.0 ──
#> ✔ dplyr     1.2.1     ✔ readr     2.2.0
#> ✔ forcats   1.0.1     ✔ stringr   1.6.0
#> ✔ ggplot2   4.0.5     ✔ tibble    3.3.1
#> ✔ lubridate 1.9.5     ✔ tidyr     1.3.2
#> ✔ purrr     1.2.2     
#> ── Conflicts ────────────────────────────────────────── tidyverse_conflicts() ──
#> ✖ dplyr::filter() masks stats::filter()
#> ✖ dplyr::lag()    masks stats::lag()
#> ℹ Use the conflicted package (<http://conflicted.r-lib.org/>) to force all conflicts to become errors
library(spatstat.geom)
#> Loading required package: spatstat.data
#> Loading required package: spatstat.univar
#> spatstat.univar 3.2-1
#> spatstat.geom 3.8-4
set.seed(50)
```

## Quick Start

[`bkamp()`](https://dliao1.github.io/KAMP/reference/bkamp.md) only takes
a `ppp` object, so first we turn the first image of `ovarian_df` into
one, using the range of the x and y coordinates as the window.

``` r

data(ovarian_df)
ids <- unique(ovarian_df$sample_id)
one_sample <- ovarian_df %>% filter(sample_id == ids[1])

pp <- ppp(one_sample$x, one_sample$y,
          window = owin(range(one_sample$x), range(one_sample$y)),
          marks = factor(one_sample$immune))

quick_bkamp <- bkamp(pp,
                     rvals = c(0, 0.05, 0.1, 0.15, 0.2, 0.25),
                     univariate = TRUE,
                     mark1 = "immune")
#> Warning: 54 points remain in residual cells and are excluded from B-KAMP.
quick_bkamp
#> # A tibble: 6 × 3
#>       r      z     pvalue
#>   <dbl>  <dbl>      <dbl>
#> 1  0    NaN    NaN       
#> 2  0.05   7.90   1.39e-15
#> 3  0.1    5.17   1.19e- 7
#> 4  0.15   4.79   8.21e- 7
#> 5  0.2    3.81   6.89e- 5
#> 6  0.25   2.47   6.85e- 3
```

The output has three columns: `r` is the relative radius, `z` is the
combined z-statistic across blocks (bigger means more clustering than
expected under the permutation null), and `pvalue` is the one-sided
p-value, `pnorm(-z)`.

## Univariate

### Visualizing the blocks

[`bkamp_block()`](https://dliao1.github.io/KAMP/reference/bkamp_block.md)
returns the blocks that B-KAMP uses as a list of `ppp` objects, which is
handy if you want to see how the image actually decomposes into blocks.
Here we draw the block outlines on top of the image (immune cells in
red, background in grey).

``` r

blocks <- bkamp_block(pp, univariate = TRUE, mark1 = "immune")
#> Warning: 54 points remain in residual cells and are excluded from B-KAMP.
length(blocks)
#> [1] 9

# size and cell counts of each block
block_df <- map_dfr(blocks, function(b) {
  tibble(n_cells = npoints(b),
         n_immune = sum(marks(b) == "immune"),
         xmin = b$window$xrange[1], xmax = b$window$xrange[2],
         ymin = b$window$yrange[1], ymax = b$window$yrange[2])
})
```

``` r

one_sample %>%
  arrange(immune == "immune") %>%
  ggplot() +
  geom_point(aes(x, y, color = immune), size = 1) +
  geom_rect(data = block_df,
            aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            fill = NA, color = "black", linewidth = 0.6) +
  scale_color_manual(values = c(immune = "#B2182B", background = "grey85")) +
  guides(color = guide_legend(override.aes = list(size = 3))) +
  coord_equal() +
  labs(title = "Image 1 with B-KAMP blocks", x = "x", y = "y", color = NULL) +
  theme_minimal() +
  theme(legend.position = "bottom")
```

![](bkamp_files/figure-html/unnamed-chunk-5-1.png)

And here’s how many cells are in each block and how big it is:

``` r

block_df %>%
  mutate(width = xmax - xmin, height = ymax - ymin) %>%
  select(n_cells, n_immune, width, height)
#> # A tibble: 9 × 4
#>   n_cells n_immune width height
#>     <int>    <int> <dbl>  <dbl>
#> 1     364       35 303.    478.
#> 2     159       32  75.8   478.
#> 3     909       25 531.    558.
#> 4    1208       26 455.    478.
#> 5    2171       31 910.    638.
#> 6     576       21 379.    399.
#> 7     829       40 607.    239.
#> 8     439       48 607.    638.
#> 9     745       31 455.    478.
```

### Z-statistics and p-values

``` r

univ_bkamp <- bkamp(pp,
                    rvals = c(0, 0.05, 0.1, 0.15, 0.2, 0.25),
                    univariate = TRUE,
                    mark1 = "immune")
#> Warning: 54 points remain in residual cells and are excluded from B-KAMP.
univ_bkamp
#> # A tibble: 6 × 3
#>       r      z     pvalue
#>   <dbl>  <dbl>      <dbl>
#> 1  0    NaN    NaN       
#> 2  0.05   7.90   1.39e-15
#> 3  0.1    5.17   1.19e- 7
#> 4  0.15   4.79   8.21e- 7
#> 5  0.2    3.81   6.89e- 5
#> 6  0.25   2.47   6.85e- 3
```

``` r

univ_bkamp %>%
  filter(!is.na(z)) %>%
  ggplot(aes(x = r, y = z)) +
  geom_hline(yintercept = qnorm(0.95), linetype = "dashed", color = "grey50") +
  geom_line(linewidth = 1, color = "#2166AC") +
  geom_point(size = 2, color = "#2166AC") +
  labs(title = "Univariate B-KAMP",
       x = "relative radius r", y = "combined z") +
  theme_minimal()
```

![](bkamp_files/figure-html/unnamed-chunk-8-1.png)

The dashed line is the one-sided 0.05 cutoff (z = 1.64). We can see that
every z is above it, so there’s strong evidence that immune cells are
clustered in this image.

## Bivariate

For bivariate B-KAMP we set `univariate = FALSE` and supply both marks.
Like in the GAMP vignette, we’ll look at cytotoxic and helper T cells.
These are in the `phenotype` column rather than `immune`, so we need a
new `ppp` with `marks = phenotype` (the equivalent of
`mark_var = "phenotype"` in
[`kamp()`](https://dliao1.github.io/KAMP/reference/kamp.md)).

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

![](bkamp_files/figure-html/unnamed-chunk-9-1.png)

``` r

pp_pheno <- ppp(one_sample$x, one_sample$y,
                window = owin(range(one_sample$x), range(one_sample$y)),
                marks = factor(one_sample$phenotype))

biv_bkamp <- bkamp(pp_pheno,
                   rvals = c(0.05, 0.1, 0.15, 0.2, 0.25),
                   univariate = FALSE,
                   mark1 = "cytotoxic t cell",
                   mark2 = "helper t cell")
#>  ■■■■■■■■■■■■■■■■■■■■■■■■■         80% |  ETA:  1s
biv_bkamp
#> # A tibble: 5 × 3
#>       r     z pvalue
#>   <dbl> <dbl>  <dbl>
#> 1  0.05 -1.97  0.976
#> 2  0.1  -3.09  0.999
#> 3  0.15 -2.50  0.994
#> 4  0.2  -2.88  0.998
#> 5  0.25 -2.03  0.979
```

None of the p-values are small, so there isn’t much evidence that
cytotoxic and helper T cells colocalize in this image. This lines up
with the GAMP results.

## Tuning

If you want to change how the blocks are formed,
[`bkamp()`](https://dliao1.github.io/KAMP/reference/bkamp.md) and
[`bkamp_block()`](https://dliao1.github.io/KAMP/reference/bkamp_block.md)
take a few extra arguments:

- `n_min`: minimum number of cells of each type per block: target and
  background for univariate, or `mark1`, `mark2`, and background for
  bivariate. By default, the threshold for each target type is the
  square root of its count in the full image, and the threshold for
  background cells is the smallest of the square-root counts across all
  cell types.
- `split_max`: maximum number of points per cell in the starting grid.
  The default is the square root of the total number of points in the
  image.
- `rho1`, `rho2`: how long and thin a block is allowed to be (longer
  side / shorter side) in the first and second search phases. The
  default for `rho1` is the window’s aspect ratio, and the default for
  `rho2` is `Inf`.
- `max_grid_dim`: maximum number of grid cells per side. The default is
  100.

For example, asking for at least 50 immune and 50 background cells per
block gives fewer, bigger blocks:

``` r

big_blocks <- bkamp_block(pp, univariate = TRUE, mark1 = "immune",
                          n_min = c(50, 50))
length(big_blocks)
#> [1] 4

big_block_df <- map_dfr(big_blocks, function(b) {
  tibble(xmin = b$window$xrange[1], xmax = b$window$xrange[2],
         ymin = b$window$yrange[1], ymax = b$window$yrange[2])
})
```

``` r

one_sample %>%
  arrange(immune == "immune") %>%
  ggplot() +
  geom_point(aes(x, y, color = immune), size = 1) +
  geom_rect(data = big_block_df,
            aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            fill = NA, color = "black", linewidth = 0.6) +
  scale_color_manual(values = c(immune = "#B2182B", background = "grey85")) +
  guides(color = guide_legend(override.aes = list(size = 3))) +
  coord_equal() +
  labs(title = "Image 1 with n_min = c(50, 50)", x = "x", y = "y", color = NULL) +
  theme_minimal() +
  theme(legend.position = "bottom")
```

![](bkamp_files/figure-html/unnamed-chunk-12-1.png)

## Common errors

Most input checks are the same as for
[`kamp()`](https://dliao1.github.io/KAMP/reference/kamp.md) (see the
KAMP vignette). The B-KAMP-specific one you’re most likely to see is
`No blocks satisfy the count and shape constraints`, which usually means
the image is too small or has too few target cells to split. Try a
smaller `n_min` or a larger `rho1`/`rho2`, or just use
[`kamp()`](https://dliao1.github.io/KAMP/reference/kamp.md) instead.
B-KAMP also needs a rectangular window, so build your `ppp` with a
rectangular [`owin()`](https://rdrr.io/pkg/spatstat.geom/man/owin.html)
(e.g. from the range of x and y).

See [`?bkamp`](https://dliao1.github.io/KAMP/reference/bkamp.md) and
[`?bkamp_block`](https://dliao1.github.io/KAMP/reference/bkamp_block.md)
for the full list of arguments. If you run into problems, feel free to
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
#>  [1] spatstat.geom_3.8-4   spatstat.univar_3.2-1 spatstat.data_3.1-9  
#>  [4] lubridate_1.9.5       forcats_1.0.1         stringr_1.6.0        
#>  [7] dplyr_1.2.1           purrr_1.2.2           readr_2.2.0          
#> [10] tidyr_1.3.2           tibble_3.3.1          ggplot2_4.0.5        
#> [13] tidyverse_2.0.0       KAMP_0.0.0.9000      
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
#> [28] jquerylib_0.1.4        cachem_1.1.0           abind_1.4-8           
#> [31] nlme_3.1-171           tidyselect_1.2.1       digest_0.6.39         
#> [34] stringi_1.8.9          labeling_0.4.3         polyclip_1.10-7       
#> [37] fastmap_1.2.0          grid_4.6.2             cli_3.6.6             
#> [40] magrittr_2.0.5         withr_3.0.3            tensor_1.5.1          
#> [43] scales_1.4.0           timechange_0.4.0       rmarkdown_2.32        
#> [46] otel_0.3.0             scSpatialSIM_0.1.4     ragg_1.5.2            
#> [49] hms_1.1.4              evaluate_1.0.5         knitr_1.52            
#> [52] rlang_1.3.0            Rcpp_1.1.2             spatstat.random_3.5-2 
#> [55] glue_1.8.1             jsonlite_2.0.0         R6_2.6.1              
#> [58] systemfonts_1.3.5      fs_2.1.0
```
