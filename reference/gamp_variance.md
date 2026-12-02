# GAMP univariate variance

Computes the GAMP (G-function Adjusted for Marked Permutations) variance
for a given spatial point pattern: the exact variance of the uncorrected
nearest-neighbor G function of the `mark1` points under random
relabeling of marks. Also returns the GAMP expectation and p-value.

The pairwise sums are done in Rcpp.

## Usage

``` r
gamp_variance(
  ppp_obj,
  rvals = c(0, 0.05, 0.075, 0.1, 0.15, 0.2),
  correction = "none",
  mark1 = "immune"
)
```

## Arguments

- ppp_obj:

  A point pattern object of class "ppp" from the spatstat package.

- rvals:

  A vector of radii at which to calculate the GAMP variance.

- correction:

  Type of edge correction. Only "none" (no edge correction) is currently
  supported.

- mark1:

  The variable used to mark the points in the point pattern object.
  Default is "immune".

## Value

A dataframe with the following columns:

- r:

  The radius at which G was calculated.

- g:

  The observed G value

- theo_csr:

  The theoretical G under CSR

- gamp_csr:

  The adjusted CSR representing the GAMP permuted expectation.

- gamp:

  The difference between observed G and GAMP CSR

- var:

  Variance of G under the permutation null distribution

- pvalue:

  P-value, calculated using the formula: pnorm(-z). Set to 1 when the
  variance is 0.

## Details

GAMP Variance

## Examples

``` r
# one image from the ovarian cancer data in the package
ids <- unique(ovarian_df$sample_id)
img <- ovarian_df[ovarian_df$sample_id == ids[1], ]
pp <- spatstat.geom::ppp(img$x, img$y,
                         window = spatstat.geom::owin(range(img$x), range(img$y)),
                         marks = img$immune)

gamp_variance(pp, rvals = c(10, 20, 30, 40), mark1 = "immune")
#> # A tibble: 4 × 7
#>       r     g theo_csr gamp_csr  gamp      var   pvalue
#>   <dbl> <dbl>    <dbl>    <dbl> <dbl>    <dbl>    <dbl>
#> 1    10 0.481   0.0407   0.0899 0.391 0.000540 7.37e-64
#> 2    20 0.713   0.153    0.311  0.401 0.00124  2.15e-30
#> 3    30 0.806   0.312    0.544  0.263 0.00120  1.80e-14
#> 4    40 0.862   0.486    0.722  0.139 0.000817 5.69e- 7
```
