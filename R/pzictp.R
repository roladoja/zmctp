# =============================================================================
# FILE: R/pzictp.R
# =============================================================================

#' Cumulative Distribution Function of the ZM-CTP Distribution
#'
#' @inheritParams dzictp
#' @param q Vector of quantiles.
#' @param lower.tail Logical.
#' @param log.p Logical.
#' @param max_q Maximum x value.
#'
#' @return Vector of cumulative probabilities.
#' @export
pzictp <- function(q, a, b, gama, omega, lower.tail = TRUE, log.p = FALSE, max_q = 1000) {
  q <- floor(q)
  if (any(q < 0)) stop("Quantiles q must be nonnegative.")

  max_x_needed <- max(max_q, max(q))
  x_vals <- 0:max_x_needed
  probs <- dzictp(x_vals, a, b, gama, omega)
  cdf <- cumsum(probs)

  out <- sapply(q, function(qi) {
    if (qi >= max_x_needed) 1.0 else cdf[qi + 1]
  })

  out[out > 1.0] <- 1.0
  if (!lower.tail) out <- 1 - out
  if (log.p) out <- log(out)
  return(out)
}
