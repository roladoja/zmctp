# =============================================================================
# FILE: R/rctp.R
# =============================================================================

#' Random Generation from the CTP Distribution
#'
#' @description
#' Generates random samples from the Complex Triparametric Pearson (CTP)
#' distribution using inverse transform sampling.
#'
#' @param n Number of samples.
#' @param a Parameter a.
#' @param b Parameter b (>= 0).
#' @param gama Parameter gamma (must satisfy gamma > 2*a + 2).
#'
#' @return Integer vector of length n.
#'
#' @export
#' @examples
#' rctp(10, a = 1, b = 0.5, gama = 5)
#' hist(rctp(1000, a = 1, b = 0.5, gama = 5), breaks = 30)
rctp <- function(n, a, b, gama) {
  if (n <= 0) return(integer(0))
  u <- runif(n)
  qctp(u, a, b, gama)
}
