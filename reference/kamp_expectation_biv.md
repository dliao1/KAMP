# KAMP bivariate expectation

Computes the KAMP (K-function Adjusted for Marked Permutations)
expectation for bivariate point patterns. This function calculates
Ripley's K using both the traditional Ripley's K method (based on
`Kcross`) and the KAMP-adjusted CSR baseline (based on `Kest`).

Unlike theoretical CSR, the KAMP expectation accounts for inhomogeneity
in the point pattern, without the computational cost of permuting the
marks.

Note: This function uses the `spatstat` package under the hood. See
`?Kcross` and `?Kest` for more details on the K calculation methods.

## Usage

``` r
kamp_expectation_biv(
  ppp_obj,
  rvals = c(0, 0.05, 0.075, 0.1, 0.15, 0.2),
  correction = "trans",
  mark1 = "immune1",
  mark2 = "immune2"
)
```

## Arguments

- ppp_obj:

  A point pattern object from the `spatstat.geom` package.

- rvals:

  Vector of radii at which to calculate the KAMP expectation. Defaults
  to c(0, 0.05, 0.075, 0.1, 0.15, 0.2).

- correction:

  Type of edge correction: "trans", "iso", or "none". Defaults to
  translational. Border correction is not currently implemented.

- mark1:

  Variable used to mark the points in the point pattern object for the
  first type. Default is "immune1".

- mark2:

  Variable used to mark the points in the point pattern object for the
  second type. Default is "immune2".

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

## Details

Computes KAMP Expectation for Bivariate Point Patterns

## Examples

``` r
# one image from the ovarian cancer data in the package
ids <- unique(ovarian_df$sample_id)
img <- ovarian_df[ovarian_df$sample_id == ids[1], ]
pp <- spatstat.geom::ppp(img$x, img$y,
                         window = spatstat.geom::owin(range(img$x), range(img$y)),
                         marks = img$phenotype)

kamp_expectation_biv(pp, rvals = c(0, 25, 50, 75, 100),
                     mark1 = "cytotoxic t cell", mark2 = "helper t cell")
#> # A tibble: 5 × 5
#>       r      k theo_csr kamp_csr    kamp
#>   <dbl>  <dbl>    <dbl>    <dbl>   <dbl>
#> 1     0     0        0        0       0 
#> 2    25   675.    1963.    4487.  -3812.
#> 3    50  3861.    7854.   16728. -12867.
#> 4    75 12275.   17671.   35703. -23428.
#> 5   100 20138.   31416.   60499. -40361.
```
