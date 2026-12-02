#' KAMP Variance
#' @title KAMP univariate variance - Rcpp Version
#'
#' @description
#' Computes the KAMP (K-function Adjusted for Marked Permutations) variance
#' for a given spatial point pattern. Also returns the KAMP expectation,
#' z-statistic, and p-value. Calculations are performed across a vector of
#' radii in a single call.
#'
#' The pairwise sums are done in Rcpp. Translational, isotropic, and no ("none")
#' edge corrections are supported; border correction is not currently implemented.
#'
#'
#' @param ppp_obj A point pattern object of class "ppp" from the spatstat package.
#' @param rvals A vector of radii at which to calculate the KAMP variance.
#' @param correction Type of edge correction. Defaults to translational.
#' @param mark1 The variable used to mark the points in the point pattern object. Default is "immune".
#'
#' @returns
#' A dataframe with the following columns:
#' \describe{
#'   \item{r}{The radius at which K was calculated.}
#'   \item{k}{The observed K value}
#'   \item{theo_csr}{The theoretical K under CSR}
#'   \item{kamp_csr}{The adjusted CSR representing the KAMP permuted expectation.}
#'   \item{kamp}{The difference between observed K and KAMP CSR}
#'   \item{var}{Variance of K under the permutation null distribution}
#'   \item{pval}{P-value, calculated using the formula: pnorm(-z)}
#' }
#'
#' @export
#' @importFrom purrr map_dfr
#' @importFrom dplyr %>%
#' @importFrom tibble as_tibble
#' @useDynLib KAMP, .registration = TRUE
#' @importFrom Rcpp sourceCpp evalCpp
#' @examples
#' # one image from the ovarian cancer data in the package
#' ids <- unique(ovarian_df$sample_id)
#' img <- ovarian_df[ovarian_df$sample_id == ids[1], ]
#' pp <- spatstat.geom::ppp(img$x, img$y,
#'                          window = spatstat.geom::owin(range(img$x), range(img$y)),
#'                          marks = img$immune)
#'
#' kamp_variance_Rcpp(pp, rvals = c(25, 50, 75, 100), mark1 = "immune")
kamp_variance_Rcpp = function(ppp_obj,
                              rvals = c(0, .05, .075, .1, .15, .2),
                              correction = "trans",
                              mark1 = "immune") {
  if (identical(correction, "border")) {
    stop("Border edge correction is not currently implemented. Use 'trans', 'iso', or 'none'.")
  }
  if (!correction %in% c("trans", "iso", "none")) {
    stop("correction must be one of 'trans', 'iso', or 'none'.")
  }

  npts  <- npoints(ppp_obj)
  Wwin  <- Window(ppp_obj)
  areaW <- spatstat.geom::area(Wwin)

  marks_vec <- spatstat.geom::marks(ppp_obj) %in% mark1 # NA marks count as unmarked
  m <- sum(marks_vec) # number of marked points

  # Rcpp needs sorted radii; results are returned in the original order
  r_order <- order(rvals)
  rvals_in <- rvals
  rvals <- rvals[r_order]

  pairs <- kamp_pair_prep(ppp_obj, rvals, correction)

  # Returns if no close pairs
  if (length(pairs$d) == 0) {
    return(kamp_empty_result(rvals_in))
  }

  # pairwise sums in Rcpp
  rcpp_sums <- kamp_pair_sums_trans_iso(i = pairs$i,
                                        j = pairs$j,
                                        d = pairs$d,
                                        w = pairs$w,
                                        rvals = rvals,
                                        is_mark1 = marks_vec,
                                        is_mark2 = marks_vec,
                                        npts = npts)

  R0 <- rcpp_sums$R0
  R1 <- rcpp_sums$R1
  R2 <- rcpp_sums$R2
  Ksum <- rcpp_sums$Ksum

  R3 <- R0^2 - 2 * R1 - 4 * R2

  f1 <- m * (m - 1) / (npts * (npts - 1))
  f2 <- f1 * (m - 2) / (npts - 2)
  f3 <- f2 * (m - 3) / (npts - 3)

  K <- (areaW * Ksum) / (m * (m - 1))
  mu_K <- (areaW * R0) / (npts * (npts - 1))
  var_K <- (areaW^2 * (2 * R1 * f1 + 4 * R2 * f2 + R3 * f3) /
              (m^2 * (m - 1)^2)) - mu_K^2

  var_K <- pmax(var_K, 0)

  Z_k = (K - mu_K) / sqrt(var_K)
  pval_appx = pnorm(-Z_k)


  tibble::tibble(
    r = rvals,
    k = K,
    theo_csr = pi * rvals^2,
    kamp_csr = mu_K,
    kamp = k - kamp_csr,
    var = var_K,
    pvalue = pmin(1, pval_appx)
  )[order(r_order), ]
}


