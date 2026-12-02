# Introduction

`KAMP` is an R package for estimating Ripley’s K under a permutation
null using KAMP (K adjusted by Analytical Moments of the Permutation
distribution).

The usual way to get a permutation null for K is to permute the marks
many times and recompute K each time. KAMP instead computes the mean and
variance of that permutation distribution in closed form. You get the
same baseline, which (unlike theoretical CSR) accounts for inhomogeneity
in the image, without having to run any permutations, so it scales to
large multiplex imaging datasets
([paper](https://arxiv.org/abs/2412.08498)).

The package also includes GAMP, which does the same thing for the
nearest-neighbor G function
([paper](https://doi.org/10.1101/2025.06.11.659088)), and B-KAMP
(blocked KAMP), a faster test for very large images. B-KAMP splits the
image into rectangular blocks, computes a standardized KAMP statistic in
each block, and combines them into one z-statistic and p-value
([paper](https://arxiv.org/abs/2606.12021)).

All three support univariate and bivariate analyses. KAMP supports
translational (`trans`/`translational`), isotropic (`iso`/`isotropic`),
and no edge correction (`none`).

After reading this README, you might also want to check out some of the
vignettes on how to get started with KAMP, GAMP, and B-KAMP. We
recommend starting with the KAMP vignette, which provides a lot more
background and context! Here are links to the vignettes:

- [Function references](https://dliao1.github.io/KAMP/reference/)
- [KAMP vignette](https://dliao1.github.io/KAMP/articles/kamp.html)
- [GAMP vignette](https://dliao1.github.io/KAMP/articles/gamp.html)
- [B-KAMP vignette](https://dliao1.github.io/KAMP/articles/bkamp.html)

# Basic Functionality and Examples

## Installation

``` r

# Install from GitHub
devtools::install_github("dliao1/KAMP")
```

`KAMP` contains compiled C++ code (via `Rcpp`), so installing from
source requires a working build toolchain:
[Rtools](https://cran.r-project.org/bin/windows/Rtools/) on Windows,
Xcode Command Line Tools on macOS, or a C++ compiler
(e.g. `build-essential`) on Linux.

## Input data

[`kamp()`](https://dliao1.github.io/KAMP/reference/kamp.md) takes either
a `ppp` point pattern object from `spatstat`, or a plain data.frame with
`x`/`y` coordinate columns and a column of marks (cell types) – pass the
marks column’s name via `mark_var`. Either way, it should describe a
single point process (e.g. one tissue image); if you have multiple, loop
over them and call
[`kamp()`](https://dliao1.github.io/KAMP/reference/kamp.md) separately
for each.

The examples below use `ovarian_df`, a subset of 9 ovarian cancer images
from the `VectraPolarisData` package that ships with `KAMP` (see
[`?ovarian_df`](https://dliao1.github.io/KAMP/reference/ovarian_df.md)).
Coordinates are in microns, and each cell has an `immune` mark
(immune/background) and a `phenotype` mark (cell type).

``` r

library(KAMP)

ids <- unique(ovarian_df$sample_id)
img <- ovarian_df[ovarian_df$sample_id == ids[1], ]
```

## Univariate

Univariate KAMP compares the spatial pattern of a single mark
(e.g. “immune” cells) against the full point pattern.

``` r

# KAMP expectation
kamp_expec_univ <- kamp(df = img, rvals = c(0, 25, 50, 75, 100),
                        mark_var = "immune", mark1 = "immune")
print(kamp_expec_univ)

# KAMP expectation and variance
kamp_var_univ <- kamp(df = img, rvals = c(0, 25, 50, 75, 100),
                      mark_var = "immune", mark1 = "immune", variance = TRUE)
print(kamp_var_univ)
```

## Bivariate

Bivariate KAMP compares the spatial relationship between two marks
(e.g. cytotoxic T cells and helper T cells).

``` r

# KAMP expectation
kamp_expec_biv <- kamp(df = img, rvals = c(0, 25, 50, 75, 100), univariate = FALSE,
                       mark_var = "phenotype", mark1 = "cytotoxic t cell", mark2 = "helper t cell")
print(kamp_expec_biv)

# KAMP expectation and variance
kamp_var_biv <- kamp(df = img, rvals = c(0, 25, 50, 75, 100), univariate = FALSE,
                     mark_var = "phenotype", mark1 = "cytotoxic t cell", mark2 = "helper t cell",
                     variance = TRUE)
print(kamp_var_biv)
```

## Understanding the output

[`kamp()`](https://dliao1.github.io/KAMP/reference/kamp.md) returns a
dataframe with one row per radius in `rvals`:

| Column | Meaning |
|----|----|
| `r` | The radius at which K was calculated |
| `k` | The observed Ripley’s K value |
| `theo_csr` | The theoretical K under complete spatial randomness (CSR) |
| `kamp_csr` | The KAMP-adjusted expectation of K under CSR – a more realistic baseline than `theo_csr` for inhomogeneous data |
| `kamp` | `k - kamp_csr`; positive values suggest more clustering than expected, negative values suggest more dispersion |
| `var` | (if `variance = TRUE`) variance of K under the KAMP null distribution |
| `pvalue` | (if `variance = TRUE`) p-value for a test of `k` against the KAMP null |

See [`?kamp`](https://dliao1.github.io/KAMP/reference/kamp.md) for the
full set of arguments, including `correction` (edge correction method)
and `thin`/`p_thin` (KAMP-lite, for large datasets). The lower-level
functions
[`kamp_expectation()`](https://dliao1.github.io/KAMP/reference/kamp_expectation.md),
[`kamp_variance()`](https://dliao1.github.io/KAMP/reference/kamp_variance.md),
[`kamp_expectation_biv()`](https://dliao1.github.io/KAMP/reference/kamp_expectation_biv.md),
and
[`kamp_variance_biv()`](https://dliao1.github.io/KAMP/reference/kamp_variance_biv.md)
that [`kamp()`](https://dliao1.github.io/KAMP/reference/kamp.md)
dispatches to are also exported, if you’d rather skip
[`kamp()`](https://dliao1.github.io/KAMP/reference/kamp.md)’s input
handling and call them directly.

## GAMP

[`gamp()`](https://dliao1.github.io/KAMP/reference/gamp.md) works like
[`kamp()`](https://dliao1.github.io/KAMP/reference/kamp.md) but for the
nearest-neighbor G function: G(r) is the fraction of `mark1` points
whose nearest neighbor (another `mark1` point, or a `mark2` point if
bivariate) is within distance `r`. GAMP currently only supports
`correction = "none"`.

``` r

# GAMP expectation
gamp_univ <- gamp(df = img, rvals = seq(0, 60, by = 5),
                  mark_var = "immune", mark1 = "immune")

# GAMP expectation and variance, bivariate
gamp_biv <- gamp(df = img, rvals = seq(0, 60, by = 5), univariate = FALSE,
                 mark_var = "phenotype", mark1 = "cytotoxic t cell", mark2 = "helper t cell",
                 variance = TRUE)
```

The output has the same layout as
[`kamp()`](https://dliao1.github.io/KAMP/reference/kamp.md), with `g`,
`gamp_csr`, and `gamp` in place of `k`, `kamp_csr`, and `kamp`. See
[`vignette("gamp", package = "KAMP")`](https://dliao1.github.io/KAMP/articles/gamp.md)
for more.

## B-KAMP

[`bkamp()`](https://dliao1.github.io/KAMP/reference/bkamp.md) splits a
marked point pattern into disjoint rectangular blocks, computes the KAMP
expectation and variance within each block, and combines the
standardized block-level statistics into a single z-statistic and
p-value for spatial clustering. Because the KAMP variance is only
computed on the much smaller blocks rather than on the whole image,
B-KAMP is much faster on large images. Like
[`kamp()`](https://dliao1.github.io/KAMP/reference/kamp.md), it takes
either a dataframe (with `mark_var`) or a marked `ppp` object with a
rectangular window; a dataframe gets a rectangular window from the range
of `x` and `y`. Its `rvals` are relative: each value is a fraction of
each block’s shorter side (e.g. `0.1` = 10%).

``` r

bkamp_univ <- bkamp(img, rvals = c(0.05, 0.1, 0.15, 0.2, 0.25),
                    mark_var = "immune", mark1 = "immune")
```

The output has one row per radius with `r`, `z` (the combined
z-statistic across blocks), and `pvalue`.
[`bkamp_block()`](https://dliao1.github.io/KAMP/reference/bkamp_block.md)
returns the blocks themselves. See
[`vignette("bkamp", package = "KAMP")`](https://dliao1.github.io/KAMP/articles/bkamp.md)
for more.

# Getting help

If you run into a bug or have a question, please [open an issue on
GitHub](https://github.com/dliao1/KAMP/issues).

[![Codecov test
coverage](https://codecov.io/gh/dliao1/KAMP/graph/badge.svg)](https://app.codecov.io/gh/dliao1/KAMP)
