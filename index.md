# Introduction

`KAMP` is an R package for efficiently estimating Ripley’s K under
complete spatial randomness using a robust statistical approach called
**KAMP** (K adjusted by Analytical Moments of the Permutation
distribution).

Rather than repeatedly permuting marks across a point pattern and
simulating a null distribution - the traditional way to get a
permutation-based null for K - KAMP computes that permutation
distribution’s mean and variance analytically in a closed form. This
gives the same permutation-adapted baseline (one that accounts for
spatial inhomogeneity, unlike the standard theoretical CSR baseline)
without the computational cost of actually running permutations, making
it more suitable for large-scale spatial analyses such as those
encountered in spatial proteomics multiplex imaging datasets.

The package also includes two related methods:

- **GAMP**: the same idea applied to the nearest-neighbor G function,
  giving the exact permutation mean and variance of G.
- **B-KAMP** (blocked KAMP): a faster test for very large images that
  splits the image into rectangular blocks, computes a standardized KAMP
  statistic in each block, and combines them into one z-statistic and
  p-value ([paper](https://arxiv.org/abs/2606.12021)).

# Overview

This package provides functions to compute both **univariate** and
**bivariate** KAMP expectation and variance (`spatstat` and matrix-based
implementation both included). Supported edge corrections are
translational (`trans`/`translational`), isotropic (`iso`/`isotropic`),
and no edge correction (`none`).

## Table of Contents

- [Installation](#installation)
- [Input data](#input-data)
- [Univariate](#univariate)
- [Bivariate](#bivariate)
- [Understanding the output](#understanding-the-output)
- [GAMP](#gamp)
- [B-KAMP](#b-kamp)
- [Documentation](#documentation)
- [Getting help](#getting-help)
- [Citation](#citation)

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
img <- ovarian_df[ovarian_df$sample_id == ids[4], ]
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

[`bkamp()`](https://dliao1.github.io/KAMP/reference/bkamp.md) gives a
z-statistic and p-value for clustering without computing the KAMP
variance on the whole image, which makes it much faster on large images.
It takes a marked `ppp` object with a rectangular window. Its `rvals`
are relative: each value is a fraction of each block’s shorter side
(e.g. `0.1` = 10%).

``` r

library(spatstat.geom)
pp <- ppp(img$x, img$y, window = owin(range(img$x), range(img$y)),
          marks = factor(img$immune))

bkamp_univ <- bkamp(pp, rvals = c(0.05, 0.1, 0.15, 0.2, 0.25), mark1 = "immune")
```

The output has one row per radius with `r`, `z` (the combined
z-statistic across blocks), and `pvalue`.
[`bkamp_block()`](https://dliao1.github.io/KAMP/reference/bkamp_block.md)
returns the blocks themselves. See
[`vignette("bkamp", package = "KAMP")`](https://dliao1.github.io/KAMP/articles/bkamp.md)
for more.

# Documentation

Link to documentation and vignettes: <https://dliao1.github.io/KAMP/>

# Getting help

If you run into a bug or have a question, please [open an issue on
GitHub](https://github.com/dliao1/KAMP/issues).

[![Codecov test
coverage](https://codecov.io/gh/dliao1/KAMP/graph/badge.svg)](https://app.codecov.io/gh/dliao1/KAMP)
