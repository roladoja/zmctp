# =============================================================================
# FILE: R/qctp.R
# =============================================================================

#' Quantile Function of the CTP Distribution
#'
#' @description
#' Computes quantiles of the Complex Triparametric Pearson (CTP) distribution.
#'
#' @param p Vector of probabilities (0-1).
#' @param a Parameter a.
#' @param b Parameter b (>= 0).
#' @param gama Parameter gamma (must satisfy gamma > 2*a + 2).
#' @param lower.tail Logical; if TRUE, probabilities are P(X <= x).
#' @param log.p Logical; if TRUE, p is given as log(p).
#' @param max_q Maximum x to search (default: 1000).
#'
#' @return Vector of quantiles.
#'
#' @export
#' @examples
#' qctp(c(0.25, 0.5, 0.75), a = 1, b = 0.5, gama = 5)
qctp <- function(p, a, b, gama, lower.tail = TRUE, log.p = FALSE, max_q = 1000) {
  if (log.p) p <- exp(p)
  if (!lower.tail) p <- 1 - p
  if (any(p < 0 | p > 1)) stop("p must be in [0,1]")

  x_vals <- 0:max_q
  probs <- dctp(x_vals, a, b, gama)
  cdf <- cumsum(probs)
  cdf[cdf > 1.0] <- 1.0

  out <- sapply(p, function(pi) {
    idx <- which(cdf >= pi)[1]
    if (is.na(idx)) max_q else x_vals[idx]
  })

  return(out)
}
