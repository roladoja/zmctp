# =============================================================================
# FILE: R/pctp.R
# =============================================================================

#' Cumulative Distribution Function of the CTP Distribution
#'
#' @description
#' Computes the cumulative distribution function (CDF) of the Complex
#' Triparametric Pearson (CTP) distribution.
#'
#' @param q Vector of quantiles (nonnegative integers).
#' @param a Parameter a.
#' @param b Parameter b (>= 0).
#' @param gama Parameter gamma (must satisfy gamma > 2*a + 2).
#' @param lower.tail Logical; if TRUE (default), probabilities are P(X <= q).
#' @param log.p Logical; if TRUE, probabilities are returned as log(p).
#' @param max_q Maximum x value to sum probabilities up to (default: 1000).
#'
#' @return Vector of cumulative probabilities.
#'
#' @export
#' @examples
#' pctp(q = 5, a = 1, b = 0.5, gama = 5)
#' pctp(0:10, a = 1, b = 0.5, gama = 5)
pctp <- function(q, a, b, gama, lower.tail = TRUE, log.p = FALSE, max_q = 1000) {
  q <- floor(q)

  if (any(q < 0)) stop("Quantiles q must be nonnegative.")

  max_x_needed <- max(max_q, max(q))
  x_vals <- 0:max_x_needed
  probs <- dctp(x_vals, a, b, gama)
  cdf <- cumsum(probs)

  # Map requested quantiles
  out <- sapply(q, function(qi) {
    if (qi >= max_x_needed) 1.0 else cdf[qi + 1]
  })

  out[out > 1.0] <- 1.0

  if (!lower.tail) out <- 1 - out
  if (log.p) out <- log(out)
  return(out)
}
