# =============================================================================
# FILE: R/qzictp.R
# =============================================================================

#' Quantile Function of the ZM-CTP Distribution
#'
#' @inheritParams dzictp
#' @param p Vector of probabilities.
#' @param lower.tail Logical.
#' @param log.p Logical.
#' @param max_q Maximum x to search.
#'
#' @return Vector of quantiles.
#' @export
qzictp <- function(p, a, b, gama, omega, lower.tail = TRUE, log.p = FALSE, max_q = 1000) {
  if (log.p) p <- exp(p)
  if (!lower.tail) p <- 1 - p
  if (any(p < 0 | p > 1)) stop("p must be in [0,1]")

  x_vals <- 0:max_q
  probs <- dzictp(x_vals, a, b, gama, omega)
  cdf <- cumsum(probs)
  cdf[cdf > 1.0] <- 1.0

  out <- sapply(p, function(pi) {
    idx <- which(cdf >= pi)[1]
    if (is.na(idx)) max_q else x_vals[idx]
  })

  return(out)
}
