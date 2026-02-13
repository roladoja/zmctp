# =============================================================================
# FILE: R/rzictp.R
# =============================================================================

#' Random Generation from the ZM-CTP Distribution
#'
#' @inheritParams dzictp
#' @param n Number of samples.
#'
#' @return Integer vector of length n.
#' @export
rzictp <- function(n, a, b, gama, omega) {
  if (n <= 0) return(integer(0))
  u <- runif(n)
  qzictp(u, a, b, gama, omega)
}
