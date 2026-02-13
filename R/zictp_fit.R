# =============================================================================
# ZMCTP R Package - Part 2: ZI Fitting, S3 Methods, Tests
# =============================================================================

# =============================================================================
# FILE: R/zictp_fit.R - CORRECTED ZM-CTP FITTING
# =============================================================================

#' Maximum Likelihood Estimation for the Zero-Modified CTP Distribution
#'
#' @description
#' Fits the Zero-Modified Complex Triparametric Pearson (ZM-CTP) distribution
#' to count data using maximum likelihood estimation. Uses a logit
#' reparameterization for the omega parameter to ensure 0 < omega < 1.
#'
#' @param x Numeric vector of nonnegative counts.
#' @param a_start Optional starting value for parameter a.
#' @param b_start Optional starting value for parameter b.
#' @param gama_start Optional starting value for parameter gamma.
#' @param omega_start Optional starting value for omega (0 < omega < 1).
#' @param method Optimization method (default: "BFGS").
#'
#' @return An object of class "zictpfit" with similar components to ctpfit.
#'
#' @export
#' @examples
#' set.seed(123)
#' # Generate zero-inflated data
#' x <- rzictp(100, a = 1, b = 0.5, gama = 5, omega = 0.3)
#' fit <- zictp.fit(x)
#' print(fit)
#' plot(fit)
zictp.fit <- function(x, a_start = NULL, b_start = NULL, gama_start = NULL,
                      omega_start = NULL, method = "BFGS") {

  x <- as.numeric(x)
  N <- length(x)

  # Starting values
  mu_emp <- mean(x)
  var_emp <- var(x)
  p_zero_obs <- mean(x == 0)

  theta_nb <- ifelse(var_emp > mu_emp, mu_emp^2 / (var_emp - mu_emp), 1)
  theta_nb <- max(theta_nb, 0.5)

  if (is.null(gama_start)) gama_start <- max(4.0, theta_nb * 1.5 + 2)
  if (is.null(a_start)) a_start <- mu_emp * (gama_start / (gama_start + mu_emp))
  if (is.null(b_start)) b_start <- 0.05
  if (is.null(omega_start)) omega_start <- min(0.9, max(0.01, p_zero_obs))

  # Logit transformation: omega = exp(delta) / (1 + exp(delta))
  delta_start <- log(omega_start / (1 - omega_start))

  start_vals <- c(a = a_start, b = b_start, gama = gama_start, delta = delta_start)

  # Negative log-likelihood
  nll <- function(theta, x) {
    a <- theta[1]; b <- theta[2]; gama <- theta[3]; delta <- theta[4]

    # Back-transform delta to omega
    omega <- exp(delta) / (1 + exp(delta))

    if (gama <= 2 * a + 2 + 1e-6 || b < 0) return(1e10)

    # CTP probabilities
    log_p_ctp <- tryCatch({
      dctp(x, a, b, gama, log = TRUE)
    }, error = function(e) rep(-Inf, length(x)))

    if (any(!is.finite(log_p_ctp))) return(1e10)

    # Get P_CTP(0)
    p_ctp_0 <- exp(log_p_ctp[x == 0][1])

    # ZM-CTP log-likelihood
    ll_zero <- log(omega + (1 - omega) * p_ctp_0) * sum(x == 0)
    ll_positive <- sum(log(1 - omega) + log_p_ctp[x > 0])

    return(-(ll_zero + ll_positive))
  }

  # Optimization
  fit <- optim(
    par = start_vals,
    fn = nll,
    x = x,
    method = method,
    hessian = TRUE
  )

  # Extract and transform estimates
  a_hat <- fit$par[1]
  b_hat <- fit$par[2]
  gama_hat <- fit$par[3]
  delta_hat <- fit$par[4]
  omega_hat <- exp(delta_hat) / (1 + exp(delta_hat))

  est <- c(a = a_hat, b = b_hat, gama = gama_hat, omega = omega_hat)

  # Standard errors (Delta method for omega)
  vcov_mat <- NULL
  se <- NULL

  if (!is.null(fit$hessian) && all(is.finite(fit$hessian))) {
    tryCatch({
      vcov_delta <- solve(fit$hessian)
      se_delta <- sqrt(pmax(diag(vcov_delta), 0))

      # Delta method: SE(omega) = |d omega/d delta| * SE(delta)
      d_omega_d_delta <- exp(delta_hat) / (1 + exp(delta_hat))^2
      se_omega <- abs(d_omega_d_delta) * se_delta[4]

      se <- c(se_delta[1:3], omega = se_omega)
      names(se) <- c("a", "b", "gama", "omega")

      # Approximate vcov for omega (not exact, for reference only)
      vcov_mat <- vcov_delta

    }, error = function(e) {
      warning("Hessian inversion failed; SE not computed.")
    })
  }

  # Goodness-of-fit statistics
  obs_freq <- as.data.frame(table(x))
  obs_freq$x <- as.numeric(as.character(obs_freq$x))
  obs_freq$expected <- N * dzictp(obs_freq$x, a_hat, b_hat, gama_hat, omega_hat)

  pearson_chisq <- sum((obs_freq$Freq - obs_freq$expected)^2 / obs_freq$expected)

  # Mean and variance for ZM-CTP
  mu_ctp <- (a_hat^2 + b_hat^2) / (gama_hat - 2*a_hat - 1)
  var_ctp <- mu_ctp * (mu_ctp + gama_hat - 1) / (gama_hat - 2*a_hat - 2)

  p_ctp_0 <- dctp(0, a_hat, b_hat, gama_hat)

  mu_fitted <- (1 - omega_hat) * mu_ctp
  var_fitted <- (1 - omega_hat) * (var_ctp + mu_ctp^2) - mu_fitted^2

  wald_chisq <- sum((x - mu_fitted)^2 / var_fitted)

  # Information criteria
  logLik <- -fit$value
  k <- 4  # Number of parameters
  AIC <- -2 * logLik + 2 * k
  BIC <- -2 * logLik + k * log(N)

  # Return object
  result <- list(
    estimates = est,
    se = se,
    vcov = vcov_mat,
    logLik = logLik,
    AIC = AIC,
    BIC = BIC,
    pearson_chisq = pearson_chisq,
    wald_chisq = wald_chisq,
    fitted_freq = obs_freq,
    data = x,
    converged = (fit$convergence == 0),
    method = method
  )

  class(result) <- "zictpfit"
  return(result)
}
