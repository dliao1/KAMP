# Close pairs and edge correction weights for the Rcpp KAMP variance

Finds close pairs up to `max(rvals)`, computes their edge correction
weights, and sorts them by distance.

## Usage

``` r
kamp_pair_prep(ppp_obj, rvals, correction)
```

## Arguments

- ppp_obj:

  A point pattern object of class "ppp".

- rvals:

  A vector of radii.

- correction:

  One of "trans", "iso", or "none".

## Value

A list with sorted pair indices `i`, `j`, distances `d`, and weights
`w`.
