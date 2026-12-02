# B-KAMP

Identify adaptive blocks and combine their standardized KAMP statistics
using a weighting scheme. Larger statistics indicate clustering or
colocalization relative to random labeling.

## Usage

``` r
bkamp(
  df,
  rvals = c(0, 0.05, 0.075, 0.1, 0.15, 0.2),
  univariate = TRUE,
  correction = "trans",
  mark_var = NULL,
  mark1,
  mark2 = NULL,
  split_max = NULL,
  n_min = NULL,
  rho1 = NULL,
  rho2 = Inf,
  max_grid_dim = 100L
)
```

## Arguments

- df:

  Either a marked `ppp` object with a rectangular observation window, or
  a data.frame with `x`/`y` columns and a marks column named by
  `mark_var`. A data.frame is turned into a `ppp` with a rectangular
  window from the range of `x` and `y`.

- rvals:

  Relative radii. Each value is multiplied by each block's shorter side
  to obtain the absolute radius used for within-block K calculations.

- univariate:

  A logical value indicating whether to compute univariate KAMP (default
  is TRUE).

- correction:

  Type of edge correction. Defaults to translational.

- mark_var:

  Column name in `df` containing the marks. Required when `df` is a
  data.frame; ignored when `df` is already a `ppp` object.

- mark1:

  Variable used to mark the points in the point pattern object for the
  first type.

- mark2:

  Variable used to mark the points in the point pattern object for the
  second type (optional, only used if `univariate` is FALSE).

- split_max:

  Maximum point count per initial grid cell. NULL uses `sqrt(n)`, where
  n denotes the total number of points in the supplied df or ppp obj.

- n_min:

  Minimum target/background counts, or type1/type2/background counts.
  NULL uses the paper's square-root thresholds based on full-pattern
  counts.

- rho1:

  Phase I bound on longer/shorter side ratio. NULL uses the full-window
  ratio.

- rho2:

  Phase II aspect ratio bound. Defaults to Inf; must be \>= rho1.

- max_grid_dim:

  Maximum number of grid cells per axis to search. Defaults to 100.

## Value

A tibble with the following columns:

- r:

  The relative radius at which K was calculated within each block.

- z:

  Weighted statistic combining block-level KAMP z-statistics.

- pvalue:

  right-sided normal p-value, `pnorm(-z)`.

## Details

B-KAMP for scalable clustering inference

## Note

Blocks are identified once and reused at all radii. Undefined block
statistics give combined NA results; radius 0 is typically undefined.

## See also

[`bkamp_block()`](https://dliao1.github.io/KAMP/reference/bkamp_block.md),
[`bkamp_Rcpp()`](https://dliao1.github.io/KAMP/reference/bkamp_Rcpp.md)

## Examples

``` r
# one image from the ovarian cancer data in the package
ids <- unique(ovarian_df$sample_id)
img <- ovarian_df[ovarian_df$sample_id == ids[1], ]
pp <- spatstat.geom::ppp(img$x, img$y,
                         window = spatstat.geom::owin(range(img$x), range(img$y)),
                         marks = img$immune)

bkamp(pp, rvals = c(0.05, 0.1, 0.15), mark1 = "immune")
#> Warning: 54 points remain in residual cells and are excluded from B-KAMP.
#> # A tibble: 3 × 3
#>       r     z   pvalue
#>   <dbl> <dbl>    <dbl>
#> 1  0.05  7.90 1.39e-15
#> 2  0.1   5.17 1.19e- 7
#> 3  0.15  4.79 8.21e- 7
```
