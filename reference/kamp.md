# KAMP

This function computes the KAMP expectation and variance for a given
point pattern. Calculates Ripley's K using both the traditional Ripley's
K method (based on `Kcross`) and the KAMP-adjusted CSR baseline (based
on `Kest`).

Unlike theoretical CSR, the KAMP expectation accounts for inhomogeneity
in the point pattern, without the computational cost of permuting the
marks.

For expectation, this function uses the `spatstat` package under the
hood.

For variance, this function uses the Rcpp-accelerated implementation.

See `?Kcross` and `?Kest` for more details on the K calculation methods.

## Usage

``` r
kamp(
  df,
  rvals,
  univariate = TRUE,
  mark_var = NULL,
  mark1,
  mark2 = NULL,
  variance = FALSE,
  correction = "trans",
  thin = FALSE,
  p_thin = 0.5,
  ...
)
```

## Arguments

- df:

  Either a point pattern object of class `ppp` from the `spatstat`
  package, or a data.frame with `x`/`y` columns and a marks column named
  by `mark_var` (used to build a `ppp` internally via a convex-hull
  window). Should contain one point process at a time.

- rvals:

  A vector of distances at which to compute the KAMP expectation and
  variance.

- univariate:

  A logical value indicating whether to compute univariate KAMP (default
  is TRUE).

- mark_var:

  Column name in `df` containing the marks. Required when `df` is a
  data.frame (an error is thrown if it is left as `NULL`); ignored when
  `df` is already a `ppp` object.

- mark1:

  Variable used to mark the points in the point pattern object for the
  first type.

- mark2:

  Variable used to mark the points in the point pattern object for the
  second type (optional, only used if `univariate` is FALSE).

- variance:

  A logical value indicating whether to compute the variance of KAMP
  (default is FALSE).

- correction:

  Type of edge correction: "trans" (or "translational"), "iso" (or
  "isotropic"), or "none". Defaults to translational. Border correction
  is not currently implemented.

- thin:

  A logical value indicating whether to thin the point pattern before
  computing KAMP (default is FALSE), called KAMP-lite.

- p_thin:

  Proportion of points to remove when `thin = TRUE`. Default is 0.5.

- ...:

  Additional arguments passed to the underlying functions.

## Value

A dataframe with the following columns:

- r:

  The radius at which K was calculated.

- k:

  The observed K value

- theo_csr:

  The theoretical K under CSR

- kamp_csr:

  The adjusted CSR representing the KAMP expectation.

- kamp:

  The difference between observed K and KAMP CSR

- var:

  If variance = TRUE, variance of K under the KAMP null distribution

- pval:

  If variance = TRUE, p-value that estimates the probability of
  observing a deviation from the expected KAMP-adjusted value as large
  or larger than the one observed, under the null hypothesis of CSR).
  Calculated using a normal approximation.

## Details

Computes KAMP expectation and variance

## Examples

``` r
# one image from the ovarian cancer data in the package
ids <- unique(ovarian_df$sample_id)
img <- ovarian_df[ovarian_df$sample_id == ids[1], ]
r_vals <- c(0, 25, 50, 75, 100)

# univariate, marks column given by mark_var
kamp(img, rvals = r_vals, mark_var = "immune", mark1 = "immune")
#> We expect the dataframe to be a single point process. If you have multiple point processes, subset the dataframe by ID and please run KAMP separately for each process.
#> # A tibble: 5 × 5
#>       r       k theo_csr kamp_csr   kamp
#>   <dbl>   <dbl>    <dbl>    <dbl>  <dbl>
#> 1     0      0        0        0      0 
#> 2    25  26067.    1963.    3483. 22584.
#> 3    50  71143.    7854.   12984. 58158.
#> 4    75 102622.   17671.   27725. 74897.
#> 5   100 125102.   31416.   47006. 78097.

# with variance
kamp(img, rvals = r_vals, mark_var = "immune", mark1 = "immune", variance = TRUE)
#> We expect the dataframe to be a single point process. If you have multiple point processes, subset the dataframe by ID and please run KAMP separately for each process.
#> # A tibble: 5 × 7
#>       r       k theo_csr kamp_csr   kamp      var      pvalue
#>   <dbl>   <dbl>    <dbl>    <dbl>  <dbl>    <dbl>       <dbl>
#> 1     0      0        0        0      0        0  NaN        
#> 2    25  26026.    1963.    3477. 22549.  160280.   0        
#> 3    50  70938.    7854.   12941. 57997.  814324.   0        
#> 4    75 102145.   17671.   27550. 74595. 2363160.   0        
#> 5   100 124276.   31416.   46532. 77743. 5188244.   1.27e-255

# bivariate
kamp(img, rvals = r_vals, univariate = FALSE, mark_var = "phenotype",
     mark1 = "cytotoxic t cell", mark2 = "helper t cell")
#> We expect the dataframe to be a single point process. If you have multiple point processes, subset the dataframe by ID and please run KAMP separately for each process.
#> # A tibble: 5 × 5
#>       r      k theo_csr kamp_csr    kamp
#>   <dbl>  <dbl>    <dbl>    <dbl>   <dbl>
#> 1     0     0        0        0       0 
#> 2    25   524.    1963.    3483.  -2959.
#> 3    50  2997.    7854.   12984.  -9987.
#> 4    75  9540.   17671.   27725. -18185.
#> 5   100 15665.   31416.   47006. -31341.

# KAMP-lite: randomly remove 30% of points first
kamp(img, rvals = r_vals, mark_var = "immune", mark1 = "immune",
     thin = TRUE, p_thin = 0.3)
#> We expect the dataframe to be a single point process. If you have multiple point processes, subset the dataframe by ID and please run KAMP separately for each process.
#> # A tibble: 5 × 5
#>       r       k theo_csr kamp_csr   kamp
#>   <dbl>   <dbl>    <dbl>    <dbl>  <dbl>
#> 1     0      0        0        0      0 
#> 2    25  24205.    1963.    3500. 20705.
#> 3    50  65842.    7854.   13024. 52817.
#> 4    75  99527.   17671.   27738. 71789.
#> 5   100 119349.   31416.   46846. 72503.
```
