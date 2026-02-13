# =============================================================================
# FILE: R/dzictp.R - Zero-Modified CTP
# =============================================================================

#' Probability Mass Function of the Zero-Modified CTP Distribution
#'
#' @description
#' The Zero-Modified CTP (ZM-CTP) distribution allows for inflation or
#' deflation of zeros compared to the standard CTP distribution.
#'
#' @details
#' The ZM-CTP PMF is:
#' \deqn{P(X=0) = \omega + (1-\omega) P_{CTP}(0)}
#' \deqn{P(X=k) = (1-\omega) P_{CTP}(k), \quad k > 0}
#' where \eqn{0 < \omega < 1} is the zero-modification parameter.
#'
#' @param x Vector of nonnegative integers.
#' @param a Parameter a.
#' @param b Parameter b (>= 0).
#' @param gama Parameter gamma (must satisfy gamma > 2*a + 2).
#' @param omega Zero-modification parameter (0 < omega < 1).
#' @param log Logical; if TRUE, returns log-probabilities.
#'
#' @return Vector of probabilities.
#'
#' @export
#' @examples
#' dzictp(0:5, a = 1, b = 0.5, gama = 5, omega = 0.3)
dzictp <- function(x, a, b, gama, omega, log = FALSE) {
  if (omega <= 0 || omega >= 1) {
    stop("omega must be in (0, 1)")
  }

  p_ctp <- dctp(x, a, b, gama, log = FALSE)

  prob <- rep(0, length(x))
  prob[x == 0] <- omega + (1 - omega) * p_ctp[x == 0]
  prob[x > 0] <- (1 - omega) * p_ctp[x > 0]

  if (log) return(log(prob))
  return(prob)
}
