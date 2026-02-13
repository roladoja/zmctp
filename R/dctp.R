# =============================================================================
# FILE: R/dctp.R
# =============================================================================

#' Probability Mass Function of the Complex Triparametric Pearson (CTP) Distribution
#'
#' @description
#' Computes the probability mass function (PMF) of the Complex Triparametric
#' Pearson (CTP) distribution. This implementation follows the formula from
#' Rodriguez-Avi et al. (2003, 2004).
#'
#' @details
#' The CTP distribution has PMF:
#' \deqn{f(x|a,b,\gamma) = C \Gamma(a+ib+x) \Gamma(a-ib+x) / (\Gamma(\gamma+x) x!)}
#' where the normalizing constant is:
#' \deqn{C = \Gamma(\gamma-a-ib) \Gamma(\gamma-a+ib) / (\Gamma(\gamma-2a) \Gamma(a+ib) \Gamma(a-ib))}
#'
#' The mean and variance are:
#' \deqn{E(X) = \mu = (a^2 + b^2) / (\gamma - 2a - 1)}
#' \deqn{Var(X) = \mu(\mu + \gamma - 1) / (\gamma - 2a - 2)}
#'
#' Constraint: \eqn{\gamma > 2a + 2} for variance to exist.
#'
#' @param x Vector of nonnegative integers.
#' @param a Parameter a (can be negative for underdispersion).
#' @param b Parameter b (>= 0).
#' @param gama Parameter gamma (must satisfy gamma > 2*a + 2).
#' @param log Logical; if TRUE, returns log-probabilities.
#'
#' @return Vector of probabilities (or log-probabilities if log=TRUE).
#'
#' @references
#' Rodriguez-Avi, J., Conde-Sanchez, A., Saez-Castillo, A.J. (2003).
#' A new class of discrete distributions with complex parameters.
#' Statistical Papers, 44, 67-88. \doi{10.1007/s00362-002-0134-7}
#'
#' @export
#' @examples
#' # Calculate probabilities for x = 0, 1, 2, 3
#' dctp(0:3, a = 1, b = 0.5, gama = 5)
#'
#' # Compare with log probabilities
#' dctp(0:3, a = 1, b = 0.5, gama = 5, log = TRUE)
dctp <- function(x, a, b, gama, log = FALSE) {

  # Input validation
  if (any(x < 0 | x != floor(x))) {
    stop("x must be nonnegative integers.")
  }
  if (b < 0) {
    stop("Invalid parameters: require b >= 0.")
  }
  if (gama <= 2 * a + 2) {
    warning("Constraint violated: gama must be > 2*a + 2 for variance to exist.")
    return(if (log) rep(-Inf, length(x)) else rep(0, length(x)))
  }

  # Normalizing constant C (independent of x)
  # C = Gamma(gamma-a-ib) * Gamma(gamma-a+ib) / (Gamma(gamma-2a) * Gamma(a+ib) * Gamma(a-ib))
  log_C <- Re(
    log(pracma::gammaz(as.complex(gama - a - 1i * b))) +
      log(pracma::gammaz(as.complex(gama - a + 1i * b))) -
      lgamma(gama - 2 * a) -
      log(pracma::gammaz(as.complex(a + 1i * b))) -
      log(pracma::gammaz(as.complex(a - 1i * b)))
  )

  # PMF formula (x-dependent part)
  # f(x) = C * Gamma(a+ib+x) * Gamma(a-ib+x) / (Gamma(gamma+x) * x!)
  log_numerator <- Re(
    log(pracma::gammaz(as.complex(a + 1i * b + x))) +
      log(pracma::gammaz(as.complex(a - 1i * b + x)))
  )

  log_denominator <- lgamma(gama + x) + lgamma(x + 1)

  log_prob <- log_C + log_numerator - log_denominator

  # Handle numerical issues
  log_prob[log_prob > 0] <- 0
  log_prob[!is.finite(log_prob)] <- -Inf

  if (log) return(log_prob)
  return(exp(log_prob))
}
