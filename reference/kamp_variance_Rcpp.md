# KAMP univariate variance - Rcpp Version

Computes the KAMP (K-function Adjusted for Marked Permutations) variance
for a given spatial point pattern. Also returns the KAMP expectation,
z-statistic, and p-value. Calculations are performed across a vector of
radii in a single call.

The pairwise sums are done in Rcpp. Translational, isotropic, and no
("none") edge corrections are supported; border correction is not
currently implemented.

## Usage

``` r
kamp_variance_Rcpp(
  ppp_obj,
  rvals = c(0, 0.05, 0.075, 0.1, 0.15, 0.2),
  correction = "trans",
  mark1 = "immune"
)
```

## Arguments

- ppp_obj:

  A point pattern object of class "ppp" from the spatstat package.

- rvals:

  A vector of radii at which to calculate the KAMP variance.

- correction:

  Type of edge correction. Defaults to translational.

- mark1:

  The variable used to mark the points in the point pattern object.
  Default is "immune".

## Value

A dataframe with the following columns:

- r:

  The radius at which K was calculated.

- k:

  The observed K value

- theo_csr:

  The theoretical K under CSR

- kamp_csr:

  The adjusted CSR representing the KAMP permuted expectation.

- kamp:

  The difference between observed K and KAMP CSR

- var:

  Variance of K under the permutation null distribution

- pval:

  P-value, calculated using the formula: pnorm(-z)

## Details

KAMP Variance

## Examples

``` r
# one image from the ovarian cancer data in the package
ids <- unique(ovarian_df$sample_id)
img <- ovarian_df[ovarian_df$sample_id == ids[1], ]
pp <- spatstat.geom::ppp(img$x, img$y,
                         window = spatstat.geom::owin(range(img$x), range(img$y)),
                         marks = img$immune)

kamp_variance_Rcpp(pp, rvals = c(25, 50, 75, 100), mark1 = "immune")
#> # A tibble: 4 × 7
#>       r       k theo_csr kamp_csr    kamp      var    pvalue
#>   <dbl>   <dbl>    <dbl>    <dbl>   <dbl>    <dbl>     <dbl>
#> 1    25  33582.    1963.    4487.  29096.  266863. 0        
#> 2    50  91649.    7854.   16728.  74921. 1360609. 0        
#> 3    75 132158.   17671.   35703.  96455. 3969021. 0        
#> 4   100 161092.   31416.   60499. 100592. 8771015. 3.59e-253
```
