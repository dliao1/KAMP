# KAMP

## Introduction

Hello and welcome to the `KAMP` package! This package calculates the
expectation and variance of KAMP (K adjustment by Analytical Moments of
the Permutation distribution) for marked point patterns, and also
includes functions to simulate point patterns. It heavily utilizes
already existing functionality of the `spatstat` package, namely
`Kest()` and `Kcross()`.

The package is still in development, so if you have any questions,
feedback or suggestions, please feel free to reach out to us!

## Background

Ripley’s K (Ripley, 1977) measures spatial clustering. For a radius `r`,
K(r) is roughly the expected number of other points within distance `r`
of a typical point, scaled by point density. Values higher than expected
under randomness suggest clustering, and lower values suggest
dispersion.

The usual baseline is complete spatial randomness (CSR), where points
are placed independently and uniformly. The theoretical K under CSR
(`theo_csr`) assumes the point density is the same or homogenous across
the whole window, which often isn’t always true in tissue images.
Instead, KAMP uses a permutation null (what you’d see if the marks were
randomly reassigned among the existing cell locations) and computes its
expectation and variance in a closed form, so no permutations actually
have to be run.

[`kamp()`](https://dliao1.github.io/KAMP/reference/kamp.md) works on one
image at a time. You can pass in a `spatstat` `ppp` object or a
dataframe with x and y columns and a column of marks, and
[`kamp()`](https://dliao1.github.io/KAMP/reference/kamp.md) will build
the `ppp` for you.

## Setup

``` r

library(KAMP)
#library(devtools)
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
library(spatstat.random)
#> Loading required package: spatstat.data
#> Loading required package: spatstat.univar
#> spatstat.univar 3.2-1
#> Loading required package: spatstat.geom
#> spatstat.geom 3.8-4
#> spatstat.random 3.5-2
#devtools::load_all()
set.seed(50)
```

## Quick Start

Here is a snapshot of a workflow where we load data, subset it, and run
KAMP on a single image.

``` r

data(ovarian_df)
one_sample <- ovarian_df %>% filter(sample_id == unique(sample_id)[1])

quick_kamp <- kamp(df = one_sample,
                   rvals = seq(0, 100, by = 10),
                   univariate = TRUE,
                   mark_var = "immune",
                   mark1 = "immune")
#> We expect the dataframe to be a single point process. If you have multiple point processes, subset the dataframe by ID and please run KAMP separately for each process.
quick_kamp
#> # A tibble: 11 × 5
#>        r       k theo_csr kamp_csr   kamp
#>    <dbl>   <dbl>    <dbl>    <dbl>  <dbl>
#>  1     0      0        0        0      0 
#>  2    10   6096.     314.     556.  5540.
#>  3    20  19006.    1257.    2261. 16744.
#>  4    30  34522.    2827.    4940. 29582.
#>  5    40  54205.    5027.    8509. 45696.
#>  6    50  71143.    7854.   12984. 58158.
#>  7    60  84991.   11310.   18266. 66724.
#>  8    70  97152.   15394.   24373. 72778.
#>  9    80 107249.   20106.   31252. 75997.
#> 10    90 116043.   25447.   38797. 77247.
#> 11   100 125102.   31416.   47006. 78097.
```

`k` is the observed K for the “immune” cells at each radius `r`, and
`kamp_csr` is KAMP’s adjusted null expectation for that same radius. The
rest of this vignette walks through what these numbers mean, how to
visualize them, and how to run bivariate analyses.

## Ovarian Dataset

The `ovarian_df` dataset is a small dataframe that contains a snapshot
of 9 images of ovarian cancer cells from the `HumanOvarianCancerVP()`
dataset in the `VectraPolarisData` package.

The format of the `ovarian_df` dataset is as follows: - `sample_id`:
Unique identifier for each image - Each image has multiple cells, so you
will see multiple rows for each `sample_id` - `x`: x-coordinate of the
cell in the image - `y`: y-coordinate of the cell in the image -
`immune`: A binary variable indicating whether the cell is an immune
cell or a background cell - `phenotype`: The type of cell, with levels
“helper t cell”, “cytotoxic t cell”, “b cell”, “macrophage”, “tumor”,
and “other”

``` r

data(ovarian_df)
head(ovarian_df)
#>   cell_id                                           sample_id       x       y
#> 1       1 030120 P9HuP6 TMA 1-A_Core[1,1,C]_[10162,38841].im3  9743.7 38222.9
#> 2       2 030120 P9HuP6 TMA 1-A_Core[1,1,C]_[10162,38841].im3 10067.6 38243.2
#> 3       3 030120 P9HuP6 TMA 1-A_Core[1,1,C]_[10162,38841].im3  9925.8 38262.6
#> 4       4 030120 P9HuP6 TMA 1-A_Core[1,1,C]_[10162,38841].im3  9827.1 38263.1
#> 5       5 030120 P9HuP6 TMA 1-A_Core[1,1,C]_[10162,38841].im3  9818.6 38267.0
#> 6       6 030120 P9HuP6 TMA 1-A_Core[1,1,C]_[10162,38841].im3  9741.7 38278.0
#>       immune     phenotype
#> 1     immune helper t cell
#> 2     immune helper t cell
#> 3     immune helper t cell
#> 4 background         tumor
#> 5 background         tumor
#> 6 background         tumor
```

Throughout this vignette we’ll use the first image. Immune cells are in
red and background cells are in grey.

``` r

ids <- unique(ovarian_df$sample_id)

ovarian_df %>%
  filter(sample_id == ids[1]) %>%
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

![](kamp_files/figure-html/unnamed-chunk-5-1.png)

## KAMP

Now that we have our data, we can use the
[`kamp()`](https://dliao1.github.io/KAMP/reference/kamp.md) function to
calculate the KAMP expectation and variance for both univariate and
bivariate data.

### Univariate

We can use the
[`kamp()`](https://dliao1.github.io/KAMP/reference/kamp.md) function to
calculate the KAMP expectation for univariate data.

The [`kamp()`](https://dliao1.github.io/KAMP/reference/kamp.md) function
has several parameters that allow us to customize the calculation:

- `df`: Either a point pattern object created using the
  [`ppp()`](https://rdrr.io/pkg/spatstat.geom/man/ppp.html) function
  from the `spatstat` package, or a plain data.frame with `x`/`y`
  columns and a marks column (in which case `mark_var` is required).

- `rvals`: A sequence of distances at which to calculate the K function.

- `univariate`: A logical value indicating whether to calculate the
  univariate K function (default is `TRUE`).

- `mark_var`: The name of the marks column in `df`, when `df` is a
  data.frame. Ignored when `df` is already a `ppp` object.

- `mark1`: The value of the marks variable for the first mark (required
  for univariate).

- `mark2`: The value of the marks variable for the second mark (required
  for bivariate, ignored for univariate).

- `variance`: A logical value indicating whether to calculate the
  variance (default is `FALSE`).

- `correction`: The edge correction to use – `"trans"`/`"translational"`
  (the default), `"iso"`/`"isotropic"`, or `"none"`.

- `thin`: A logical value indicating whether to use thinning (default is
  `FALSE`).

- `p_thin`: The proportion of points to randomly remove when thinning
  (default is `0.5`). For example, `p_thin = 0.3` keeps 70% of the
  points.

For univariate data, we only need to specify one marks variable. In this
case, we set `univariate = TRUE` and `variance = FALSE`.

- `univariate = TRUE` calculates the K function for one mark versus
  background.

- `variance = FALSE` means we only compute the expectation.

- `correction` uses translational correction by default.

**Choosing a correction:** edge correction matters because points near
the window’s boundary have naturally have fewer visible neighbors than
points in the interior, which can bias our observed K.

- `"trans"`/`"translational"` (default): reweights each pair of points
  by how much the window overlaps with itself when shifted by their
  separation vector.
- `"iso"`/`"isotropic"`: Ripley’s isotropic correction, which reweights
  each pair of points by the fraction of the circle centered at one
  point (passing through the other) that lies inside the window.
- `"none"`: no edge correction

#### Subsetting Data

To perform univariate analysis, we can subset our `ovarian_df` dataframe
to include only the first image ID and the `immune` marks variable.

``` r

ids <- unique(ovarian_df$sample_id)
univ_data <- ovarian_df %>% filter(sample_id == ids[1])
mark_var <- "immune"
head(univ_data)
#>   cell_id                                           sample_id       x       y
#> 1       1 030120 P9HuP6 TMA 1-A_Core[1,1,C]_[10162,38841].im3  9743.7 38222.9
#> 2       2 030120 P9HuP6 TMA 1-A_Core[1,1,C]_[10162,38841].im3 10067.6 38243.2
#> 3       3 030120 P9HuP6 TMA 1-A_Core[1,1,C]_[10162,38841].im3  9925.8 38262.6
#> 4       4 030120 P9HuP6 TMA 1-A_Core[1,1,C]_[10162,38841].im3  9827.1 38263.1
#> 5       5 030120 P9HuP6 TMA 1-A_Core[1,1,C]_[10162,38841].im3  9818.6 38267.0
#> 6       6 030120 P9HuP6 TMA 1-A_Core[1,1,C]_[10162,38841].im3  9741.7 38278.0
#>       immune     phenotype
#> 1     immune helper t cell
#> 2     immune helper t cell
#> 3     immune helper t cell
#> 4 background         tumor
#> 5 background         tumor
#> 6 background         tumor
```

#### Expectation

We can now calculate the KAMP expectation for the univariate data using
the [`kamp()`](https://dliao1.github.io/KAMP/reference/kamp.md)
function. What we are doing here is calculating the KAMP expectation for
the `immune` marks variable against the background cells, using a
sequence of distances from 0 to 100 with a step of 10. Furthermore, we
use the option `univariate = TRUE` and specify the marks variable for
the first mark as `mark1 = "immune"`.

What’s returned is a data frame with the following columns:

- `r`: The distance at which the K function is calculated.

- `k`: The K function value.

- `theo_csr`: The theoretical CSR (Complete Spatial Randomness) value.

- `kamp_csr`: The KAMP CSR value.

- `kamp`: The difference between K and the KAMP CSR.

``` r

univ_kamp <- kamp(univ_data, 
                  rvals = seq(0, 100, by = 10),
                  univariate = TRUE,
                  mark_var = mark_var,
                  mark1 = "immune")
#> We expect the dataframe to be a single point process. If you have multiple point processes, subset the dataframe by ID and please run KAMP separately for each process.

univ_kamp
#> # A tibble: 11 × 5
#>        r       k theo_csr kamp_csr   kamp
#>    <dbl>   <dbl>    <dbl>    <dbl>  <dbl>
#>  1     0      0        0        0      0 
#>  2    10   6096.     314.     556.  5540.
#>  3    20  19006.    1257.    2261. 16744.
#>  4    30  34522.    2827.    4940. 29582.
#>  5    40  54205.    5027.    8509. 45696.
#>  6    50  71143.    7854.   12984. 58158.
#>  7    60  84991.   11310.   18266. 66724.
#>  8    70  97152.   15394.   24373. 72778.
#>  9    80 107249.   20106.   31252. 75997.
#> 10    90 116043.   25447.   38797. 77247.
#> 11   100 125102.   31416.   47006. 78097.
```

We can visualize KAMP using `ggplot2`. Plotted here is the observed K
(with translational edge correction), the theoretical CSR, and the KAMP
CSR. The KAMP CSR is the expected value of K under the permutation null
(marks randomly reassigned among the existing cell locations), which is
calculated using the analytical moments of the permutation distribution.

``` r

univ_kamp %>%
  pivot_longer(c(k, theo_csr, kamp_csr), names_to = "series") %>%
  ggplot(aes(x = r, y = value, color = series, linetype = series)) +
  geom_line(linewidth = 1) +
  scale_color_manual(values = c(theo_csr = "black", kamp_csr = "blue", k = "red")) +
  scale_linetype_manual(values = c(theo_csr = "solid", kamp_csr = "solid", k = "dotted")) +
  labs(title = "Univariate KAMP Expectation", x = "r", y = "K(r)",
       color = "Series", linetype = "Series") +
  theme_minimal()
```

![](kamp_files/figure-html/unnamed-chunk-8-1.png)

Looking at the plot, we can see that the KAMP CSR (blue line) is
slightly higher than the theoretical CSR (black line) at larger
distances. This makes sense - the observed K ais much higher than the
CSR, but the KAMP is also higher, illustrating how it accounts for
inhomogeneity and how comparing observed values to CSR alone could
overestimate immune cell clustering

Let’s plot the differences between k and the theo_csr and kamp_csr to
get a better idea of what’s happening to Ripley’s K:

``` r

univ_kamp %>%
  transmute(r,
            `k - kamp_csr` = k - kamp_csr,
            `k - theo_csr` = k - theo_csr) %>%
  pivot_longer(-r, names_to = "series") %>%
  ggplot(aes(x = r, y = value, color = series)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey60") +
  geom_line(linewidth = 1) +
  scale_color_manual(values = c("k - theo_csr" = "red", "k - kamp_csr" = "blue")) +
  labs(title = "Observed K minus expected K", x = "r", y = "Difference",
       color = "Series") +
  theme_minimal()
```

![](kamp_files/figure-html/unnamed-chunk-9-1.png)

As expected, the difference between k and the theoretical CSR values
tended to be higher than the difference between k and the KAMP CSR
values, indicating that the KAMP CSR seems to do a better job accounting
for the inhomogeneous tissue quality.

#### Variance

To calculate the variance of the KAMP expectation, we still use the
kamp() function, but we set `variance = TRUE`. This will compute the
variance of K under the permutation null at each distance `r`. The new
output will include all the same columns as before, but with an
additional column `var` that contains the variance of K under the
permutation null at each distance, and a `pvalue` column that contains a
one-sided p-value for K being larger than expected (clustering).

**Note:** Using `variance = TRUE` with `thin = TRUE` is not recommended.
If both are set to TRUE, a warning will be given and the variance will
still be calculated, but the results should be interpreted cautiously!

``` r

univ_kamp_var <- kamp(univ_data,
                      rvals = seq(0, 100, by = 10),
                      univariate = TRUE,
                      mark_var = mark_var,
                      mark1 = "immune",
                      variance = TRUE)
#> We expect the dataframe to be a single point process. If you have multiple point processes, subset the dataframe by ID and please run KAMP separately for each process.
#>  ■■■■■■■■■■■■■■■■■■■■■■■■■■■■      91% |  ETA:  0s
univ_kamp_var
#> # A tibble: 11 × 7
#>        r       k theo_csr kamp_csr   kamp      var      pvalue
#>    <dbl>   <dbl>    <dbl>    <dbl>  <dbl>    <dbl>       <dbl>
#>  1     0      0        0        0      0        0  NaN        
#>  2    10   6088.     314.     556.  5532.   22683.   1.17e-295
#>  3    20  18979.    1257.    2258. 16721.   98848.   0        
#>  4    30  34461.    2827.    4931. 29530.  240141.   0        
#>  5    40  54079.    5027.    8488. 45591.  469281.   0        
#>  6    50  70938.    7854.   12941. 57997.  814324.   0        
#>  7    60  84688.   11310.   18186. 66501. 1300737.   0        
#>  8    70  96736.   15394.   24236. 72500. 1961872.   0        
#>  9    80 106714.   20106.   31033. 75681. 2821233.   0        
#> 10    90 115377.   25447.   38468. 76909. 3893846.   0        
#> 11   100 124276.   31416.   46532. 77743. 5188244.   1.27e-255
```

We can visualize the variance of the KAMP expectation using `ggplot2`:

``` r

univ_kamp_var %>%
  mutate(lower = kamp_csr - 1.96 * sqrt(var),
         upper = kamp_csr + 1.96 * sqrt(var)) %>%
  ggplot(aes(x = r)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), fill = "blue", alpha = 0.15) +
  geom_line(aes(y = theo_csr, color = "theo_csr"), linewidth = 1) +
  geom_line(aes(y = kamp_csr, color = "kamp_csr"), linewidth = 1) +
  geom_line(aes(y = k, color = "k"), linewidth = 1, linetype = "dotted") +
  scale_color_manual(values = c(theo_csr = "black", kamp_csr = "blue", k = "red")) +
  labs(title = "Observed K vs. KAMP expectation (±1.96 SD)",
       x = "r", y = "K(r)", color = "Series") +
  theme_minimal()
```

![](kamp_files/figure-html/unnamed-chunk-11-1.png)

### Bivariate

#### Subsetting Data

For bivariate analysis, we use the same first image and compare two cell
types from the `phenotype` column: “helper t cell” and “cytotoxic t
cell”. All other cells in the image are treated as background.

``` r

ids <- unique(ovarian_df$sample_id)
biv_data <- ovarian_df %>% 
  filter(sample_id == ids[1]) #%>%
#filter(phenotype %in% c("helper t cells", "cytotoxic t cells", "other")) %>%
#droplevels()

mark_var <- "phenotype"

head(biv_data)
#>   cell_id                                           sample_id       x       y
#> 1       1 030120 P9HuP6 TMA 1-A_Core[1,1,C]_[10162,38841].im3  9743.7 38222.9
#> 2       2 030120 P9HuP6 TMA 1-A_Core[1,1,C]_[10162,38841].im3 10067.6 38243.2
#> 3       3 030120 P9HuP6 TMA 1-A_Core[1,1,C]_[10162,38841].im3  9925.8 38262.6
#> 4       4 030120 P9HuP6 TMA 1-A_Core[1,1,C]_[10162,38841].im3  9827.1 38263.1
#> 5       5 030120 P9HuP6 TMA 1-A_Core[1,1,C]_[10162,38841].im3  9818.6 38267.0
#> 6       6 030120 P9HuP6 TMA 1-A_Core[1,1,C]_[10162,38841].im3  9741.7 38278.0
#>       immune     phenotype
#> 1     immune helper t cell
#> 2     immune helper t cell
#> 3     immune helper t cell
#> 4 background         tumor
#> 5 background         tumor
#> 6 background         tumor
```

Here’s the first image colored by the two cell types we’re comparing.
All other cells are in grey.

``` r

biv_data %>%
  mutate(cell_type = case_when(
    phenotype == "helper t cell" ~ "helper t cell",
    phenotype == "cytotoxic t cell" ~ "cytotoxic t cell",
    TRUE ~ "other"
  )) %>%
  arrange(cell_type != "other") %>% # draw the two T cell types on top
  ggplot(aes(x, y, color = cell_type)) +
  geom_point(size = 1) +
  scale_color_manual(values = c("helper t cell" = "#2166AC",
                                "cytotoxic t cell" = "#B2182B",
                                "other" = "grey85")) +
  guides(color = guide_legend(override.aes = list(size = 3))) +
  coord_equal() +
  labs(title = "Image 1", color = NULL) +
  theme_minimal() +
  theme(legend.position = "bottom")
```

![](kamp_files/figure-html/unnamed-chunk-13-1.png)

#### Expectation

To calculate the KAMP expectation for bivariate data, we set
`univariate = FALSE` and specify the marks variables for both marks.

``` r

biv_kamp <- kamp(df = biv_data,
                 rvals = seq(0, 100, by = 10),
                 univariate = FALSE,
                 mark_var = mark_var,
                 mark1 = "helper t cell",
                 mark2 = "cytotoxic t cell")
#> We expect the dataframe to be a single point process. If you have multiple point processes, subset the dataframe by ID and please run KAMP separately for each process.
head(biv_kamp)
#> # A tibble: 6 × 5
#>       r     k theo_csr kamp_csr   kamp
#>   <dbl> <dbl>    <dbl>    <dbl>  <dbl>
#> 1     0    0        0        0      0 
#> 2    10    0      314.     556.  -556.
#> 3    20  173.    1257.    2261. -2088.
#> 4    30 1752.    2827.    4940. -3188.
#> 5    40 2460.    5027.    8509. -6049.
#> 6    50 2997.    7854.   12984. -9987.
```

``` r

biv_kamp %>%
  pivot_longer(c(k, theo_csr, kamp_csr), names_to = "series") %>%
  ggplot(aes(x = r, y = value, color = series, linetype = series)) +
  geom_line(linewidth = 1) +
  scale_color_manual(values = c(theo_csr = "black", kamp_csr = "blue", k = "red")) +
  scale_linetype_manual(values = c(theo_csr = "solid", kamp_csr = "solid", k = "dotted")) +
  labs(title = "Bivariate KAMP Expectation", x = "r", y = "K(r)",
       color = "Series", linetype = "Series") +
  theme_minimal()
```

![](kamp_files/figure-html/unnamed-chunk-15-1.png)

#### Variance

``` r

biv_kamp_var <- kamp(df = biv_data,
                     rvals = seq(0, 100, by = 10),
                     univariate = FALSE,
                     mark_var = mark_var,
                     mark1 = "helper t cell",
                     mark2 = "cytotoxic t cell",
                     variance = TRUE)
#> We expect the dataframe to be a single point process. If you have multiple point processes, subset the dataframe by ID and please run KAMP separately for each process.
head(biv_kamp_var)
#> # A tibble: 6 × 7
#>       r     k theo_csr kamp_csr   kamp      var  pvalue
#>   <dbl> <dbl>    <dbl>    <dbl>  <dbl>    <dbl>   <dbl>
#> 1     0    0        0        0      0        0  NaN    
#> 2    10    0      314.     556.  -556.   95855.   0.964
#> 3    20  173.    1257.    2258. -2085.  400533.   1.000
#> 4    30 1747.    2827.    4931. -3184.  914289.   1.000
#> 5    40 2453.    5027.    8488. -6035. 1663344.   1.000
#> 6    50 2987.    7854.   12941. -9954. 2692627.   1.000
```

``` r

biv_kamp_var %>%
  mutate(lower = kamp_csr - 1.96 * sqrt(var),
         upper = kamp_csr + 1.96 * sqrt(var)) %>%
  ggplot(aes(x = r)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), fill = "blue", alpha = 0.15) +
  geom_line(aes(y = theo_csr, color = "theo_csr"), linewidth = 1) +
  geom_line(aes(y = kamp_csr, color = "kamp_csr"), linewidth = 1) +
  geom_line(aes(y = k, color = "k"), linewidth = 1, linetype = "dotted") +
  scale_color_manual(values = c(theo_csr = "black", kamp_csr = "blue", k = "red")) +
  labs(title = "Bivariate: observed K vs. KAMP expectation (±1.96 SD)",
       x = "r", y = "K(r)", color = "Series") +
  theme_minimal()
```

![](kamp_files/figure-html/unnamed-chunk-17-1.png)

## KAMP-lite (Thinning)

KAMP-lite refers to running KAMP with a thinned point pattern using
`thin = TRUE` and specifying `p_thin` between 0 and 1. This helps with
performance on large datasets.

### Univariate

#### Expectation

``` r

ids <- unique(ovarian_df$sample_id)
mark_var <- "immune"
univ_data <- ovarian_df %>% filter(sample_id == ids[1])

univ_kamp_lite <- kamp(df = univ_data,
                       rvals = seq(0, 100, by = 10),
                       univariate = TRUE,
                       mark_var = mark_var,
                       mark1 = "immune",
                       thin = TRUE,
                       p_thin = 0.3)
#> We expect the dataframe to be a single point process. If you have multiple point processes, subset the dataframe by ID and please run KAMP separately for each process.
univ_kamp_lite
#> # A tibble: 11 × 5
#>        r       k theo_csr kamp_csr   kamp
#>    <dbl>   <dbl>    <dbl>    <dbl>  <dbl>
#>  1     0      0        0        0      0 
#>  2    10   5971.     314.     564.  5407.
#>  3    20  18015.    1257.    2282. 15733.
#>  4    30  32766.    2827.    4973. 27793.
#>  5    40  51866.    5027.    8580. 43286.
#>  6    50  68811.    7854.   13089. 55722.
#>  7    60  83152.   11310.   18432. 64720.
#>  8    70  94760.   15394.   24593. 70167.
#>  9    80 104749.   20106.   31576. 73173.
#> 10    90 115169.   25447.   39201. 75968.
#> 11   100 124007.   31416.   47508. 76500.
```

``` r

univ_kamp_lite %>%
  pivot_longer(c(k, theo_csr, kamp_csr), names_to = "series") %>%
  ggplot(aes(x = r, y = value, color = series, linetype = series)) +
  geom_line(linewidth = 1) +
  scale_color_manual(values = c(theo_csr = "black", kamp_csr = "blue", k = "red")) +
  scale_linetype_manual(values = c(theo_csr = "solid", kamp_csr = "solid", k = "dotted")) +
  labs(title = "Univariate KAMP-lite Expectation", x = "r", y = "K(r)",
       color = "Series", linetype = "Series") +
  theme_minimal()
```

![](kamp_files/figure-html/unnamed-chunk-19-1.png)

#### Variance

``` r

univ_kamp_lite_var <- kamp(df = univ_data,
                           rvals = seq(0, 100, by = 10),
                           univariate = TRUE,
                           mark_var = mark_var,
                           mark1 = "immune",
                           thin = TRUE,
                           p_thin = 0.3,
                           variance = TRUE) # should display a warning message
#> We expect the dataframe to be a single point process. If you have multiple point processes, subset the dataframe by ID and please run KAMP separately for each process.
#> Variance calculation is not supported with KAMP lite
#> Variance calculation with KAMP lite is not recommended. Variance will still be computed, but interpret with caution.
univ_kamp_lite_var
#> # A tibble: 11 × 7
#>        r       k theo_csr kamp_csr   kamp      var      pvalue
#>    <dbl>   <dbl>    <dbl>    <dbl>  <dbl>    <dbl>       <dbl>
#>  1     0      0        0        0      0        0  NaN        
#>  2    10   6476.     314.     557.  5919.   43857.   5.10e-176
#>  3    20  17937.    1257.    2262. 15676.  188345.   5.51e-286
#>  4    30  32382.    2827.    4935. 27447.  445714.   0        
#>  5    40  51708.    5027.    8495. 43213.  847935.   0        
#>  6    50  68584.    7854.   12950. 55635. 1430712.   0        
#>  7    60  83026.   11310.   18197. 64829. 2231758.   0        
#>  8    70  94263.   15394.   24249. 70014. 3285508.   0        
#>  9    80 103244.   20106.   31059. 72185. 4634499.   8.53e-247
#> 10    90 110362.   25447.   38510. 71852. 6294793.   1.12e-180
#> 11   100 119467.   31416.   46535. 72933. 8267206.   3.03e-142
```

### Bivariate

``` r

ids <- unique(ovarian_df$sample_id)
biv_data <- ovarian_df %>% 
  filter(sample_id == ids[1]) #%>%
#filter(phenotype %in% c("helper t cell", "cytotoxic t cell", "other")) %>%
#droplevels()

mark_var <- "phenotype"

head(biv_data)
#>   cell_id                                           sample_id       x       y
#> 1       1 030120 P9HuP6 TMA 1-A_Core[1,1,C]_[10162,38841].im3  9743.7 38222.9
#> 2       2 030120 P9HuP6 TMA 1-A_Core[1,1,C]_[10162,38841].im3 10067.6 38243.2
#> 3       3 030120 P9HuP6 TMA 1-A_Core[1,1,C]_[10162,38841].im3  9925.8 38262.6
#> 4       4 030120 P9HuP6 TMA 1-A_Core[1,1,C]_[10162,38841].im3  9827.1 38263.1
#> 5       5 030120 P9HuP6 TMA 1-A_Core[1,1,C]_[10162,38841].im3  9818.6 38267.0
#> 6       6 030120 P9HuP6 TMA 1-A_Core[1,1,C]_[10162,38841].im3  9741.7 38278.0
#>       immune     phenotype
#> 1     immune helper t cell
#> 2     immune helper t cell
#> 3     immune helper t cell
#> 4 background         tumor
#> 5 background         tumor
#> 6 background         tumor
```

#### Expectation

``` r

biv_kamp_lite <- kamp(df = biv_data,
                      rvals = seq(0, 100, by = 10),
                      univariate = FALSE,
                      mark_var = mark_var,
                      mark1 = "helper t cell",
                      mark2 = "cytotoxic t cell",
                      thin = TRUE,
                      p_thin = 0.3)
#> We expect the dataframe to be a single point process. If you have multiple point processes, subset the dataframe by ID and please run KAMP separately for each process.
head(biv_kamp_lite)
#> # A tibble: 6 × 5
#>       r     k theo_csr kamp_csr   kamp
#>   <dbl> <dbl>    <dbl>    <dbl>  <dbl>
#> 1     0    0        0        0      0 
#> 2    10    0      314.     542.  -542.
#> 3    20  380.    1257.    2236. -1857.
#> 4    30 1148.    2827.    4910. -3763.
#> 5    40 2312.    5027.    8456. -6144.
#> 6    50 3097.    7854.   12917. -9820.
```

``` r

biv_kamp_lite %>%
  pivot_longer(c(k, theo_csr, kamp_csr), names_to = "series") %>%
  ggplot(aes(x = r, y = value, color = series, linetype = series)) +
  geom_line(linewidth = 1) +
  scale_color_manual(values = c(theo_csr = "black", kamp_csr = "blue", k = "red")) +
  scale_linetype_manual(values = c(theo_csr = "solid", kamp_csr = "solid", k = "dotted")) +
  labs(title = "Bivariate KAMP-lite Expectation", x = "r", y = "K(r)",
       color = "Series", linetype = "Series") +
  theme_minimal()
```

![](kamp_files/figure-html/unnamed-chunk-23-1.png)

#### Variance

``` r

biv_kamp_lite_var <- kamp(df = biv_data,
                          rvals = seq(0, 100, by = 10),
                          univariate = FALSE,
                          mark_var = mark_var,
                          mark1 = "helper t cell",
                          mark2 = "cytotoxic t cell",
                          variance = TRUE,
                          thin = TRUE,
                          p_thin = 0.3) # should display a warning message
#> We expect the dataframe to be a single point process. If you have multiple point processes, subset the dataframe by ID and please run KAMP separately for each process.
#> Variance calculation is not supported with KAMP lite
#> Variance calculation with KAMP lite is not recommended. Variance will still be computed, but interpret with caution.
head(biv_kamp_lite_var)
#> # A tibble: 6 × 7
#>       r     k theo_csr kamp_csr    kamp      var  pvalue
#>   <dbl> <dbl>    <dbl>    <dbl>   <dbl>    <dbl>   <dbl>
#> 1     0    0        0        0       0        0  NaN    
#> 2    10    0      314.     544.   -544.  195043.   0.891
#> 3    20  360.    1257.    2243.  -1883.  820407.   0.981
#> 4    30  360.    2827.    4911.  -4551. 1851643.   1.000
#> 5    40 1094.    5027.    8473.  -7379. 3318124.   1.000
#> 6    50 1833.    7854.   12872. -11039. 5265122.   1.000
```

``` r

biv_kamp_lite_var %>%
  mutate(lower = kamp_csr - 1.96 * sqrt(var),
         upper = kamp_csr + 1.96 * sqrt(var)) %>%
  ggplot(aes(x = r)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), fill = "blue", alpha = 0.15) +
  geom_line(aes(y = theo_csr, color = "theo_csr"), linewidth = 1) +
  geom_line(aes(y = kamp_csr, color = "kamp_csr"), linewidth = 1) +
  geom_line(aes(y = k, color = "k"), linewidth = 1, linetype = "dotted") +
  scale_color_manual(values = c(theo_csr = "black", kamp_csr = "blue", k = "red")) +
  labs(title = "Bivariate KAMP-lite: observed K vs. KAMP expectation (±1.96 SD)",
       x = "r", y = "K(r)", color = "Series") +
  theme_minimal()
```

![](kamp_files/figure-html/unnamed-chunk-25-1.png)

## Troubleshooting

The message “We expect the dataframe to be a single point process…”
prints every time
[`kamp()`](https://dliao1.github.io/KAMP/reference/kamp.md) runs and is
not an error. It’s just a reminder to subset to one `sample_id` at a
time (like we do in this vignette) if your dataframe has multiple
images.

If you get `mark1 is not a mark in the point pattern object`, the value
you gave `mark1` (or `mark2`) doesn’t exactly match anything in the
marks column, so please check `unique(your_df[[mark_var]])`.

## Next Steps

The [README](https://dliao1.github.io/KAMP/) has a shorter summary of
[`kamp()`](https://dliao1.github.io/KAMP/reference/kamp.md)’s arguments
and output, and
[`?kamp`](https://dliao1.github.io/KAMP/reference/kamp.md) lists all the
arguments. If you run into problems, feel free to open an issue on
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
#>  [1] spatstat.random_3.5-2 spatstat.geom_3.8-4   spatstat.univar_3.2-1
#>  [4] spatstat.data_3.1-9   lubridate_1.9.5       forcats_1.0.1        
#>  [7] stringr_1.6.0         dplyr_1.2.1           purrr_1.2.2          
#> [10] readr_2.2.0           tidyr_1.3.2           tibble_3.3.1         
#> [13] ggplot2_4.0.4         tidyverse_2.0.0       KAMP_0.0.0.9000      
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
#> [52] rlang_1.3.0            Rcpp_1.1.2             glue_1.8.1            
#> [55] jsonlite_2.0.0         R6_2.6.1               systemfonts_1.3.4     
#> [58] fs_2.1.0
```
