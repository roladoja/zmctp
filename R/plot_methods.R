# =============================================================================
# FILE: R/plot_methods.R - PLOT METHODS
# =============================================================================

#' Plot method for ctpfit objects
#'
#' @description
#' Creates diagnostic plots for CTP distribution fits, including
#' observed versus expected frequencies, empirical and theoretical
#' cumulative distribution functions, and Q-Q plots.
#' @importFrom graphics par
#' @param x A ctpfit object from ctp.fit()
#' @param type Type of plot: "frequency" (default), "cdf", or "qq"
#' @param ... Additional graphical parameters (currently ignored)
#'
#' @return
#' No return value. Called for its side effect of producing diagnostic plots.
#'
#' @export
#' @examples
#' set.seed(123)
#' x <- rctp(200, a = 1, b = 0.5, gama = 5)
#' fit <- ctp.fit(x)
#' plot(fit)
#' plot(fit, type = "cdf")
plot.ctpfit <- function(x, type = c("frequency", "cdf", "qq"), ...) {

  oldpar <- par(no.readonly = TRUE)
  on.exit(par(oldpar))
  par(mfrow = c(1, 2))

  type <- match.arg(type)

  if (type == "frequency") {
    # Bar plot of observed vs expected frequencies
    freq_df <- x$fitted_freq

    # Handle edge cases
    if (is.null(freq_df) || nrow(freq_df) == 0) {
      stop("No frequency data available for plotting")
    }

    # Ensure columns exist
    if (!all(c("x", "Freq", "expected") %in% names(freq_df))) {
      stop("Frequency dataframe is missing required columns")
    }

    # Remove any NA or infinite values
    freq_df <- freq_df[is.finite(freq_df$x) & is.finite(freq_df$Freq) & is.finite(freq_df$expected), ]

    if (nrow(freq_df) == 0) {
      stop("No valid frequency data after removing NA/Inf values")
    }

    # Determine plotting range
    max_x_plot <- min(max(freq_df$x, na.rm = TRUE),
                      quantile(x$data, 0.99, na.rm = TRUE) + 5)
    freq_df <- freq_df[freq_df$x <= max_x_plot, ]

    if (nrow(freq_df) == 0) {
      stop("No data in plotting range")
    }

    # Create plotting matrix
    counts_mat <- rbind(
      Observed = freq_df$Freq,
      Expected = freq_df$expected
    )

    # Ensure matrix is valid
    if (!is.matrix(counts_mat) || ncol(counts_mat) == 0) {
      stop("Unable to create valid plotting matrix")
    }

    colnames(counts_mat) <- as.character(freq_df$x)

    barplot(counts_mat, beside = TRUE,
            col = c("steelblue", "coral"),
            main = "CTP Fit: Observed vs Expected Frequencies",
            xlab = "Count", ylab = "Frequency",
            legend.text = TRUE,
            args.legend = list(x = "topright", bty = "n"))

  } else if (type == "cdf") {
    # Empirical vs theoretical CDF
    if (length(x$data) == 0) {
      stop("No data available for CDF plot")
    }

    x_range <- 0:max(x$data, na.rm = TRUE)

    ecdf_vals <- sapply(x_range, function(q) mean(x$data <= q, na.rm = TRUE))

    # Safely compute theoretical CDF
    tcdf_vals <- tryCatch({
      pctp(x_range, x$estimates["a"], x$estimates["b"], x$estimates["gama"])
    }, error = function(e) {
      warning("Error computing theoretical CDF: ", e$message)
      rep(NA, length(x_range))
    })

    # Remove NA values
    valid_idx <- is.finite(ecdf_vals) & is.finite(tcdf_vals)
    x_range <- x_range[valid_idx]
    ecdf_vals <- ecdf_vals[valid_idx]
    tcdf_vals <- tcdf_vals[valid_idx]

    if (length(x_range) == 0) {
      stop("No valid data for CDF plot")
    }

    plot(x_range, ecdf_vals, type = "s", lwd = 2, col = "steelblue",
         main = "CTP Fit: Empirical vs Theoretical CDF",
         xlab = "Count", ylab = "Cumulative Probability",
         ylim = c(0, 1))
    lines(x_range, tcdf_vals, type = "s", lwd = 2, col = "coral", lty = 2)
    legend("bottomright", legend = c("Empirical", "Theoretical"),
           col = c("steelblue", "coral"), lwd = 2, lty = c(1, 2), bty = "n")

  } else if (type == "qq") {
    # Q-Q plot
    if (length(x$data) == 0) {
      stop("No data available for Q-Q plot")
    }

    n <- length(x$data)
    probs <- (1:n - 0.5) / n

    empirical_q <- sort(x$data)

    # Safely compute theoretical quantiles
    theoretical_q <- tryCatch({
      qctp(probs, x$estimates["a"], x$estimates["b"], x$estimates["gama"])
    }, error = function(e) {
      warning("Error computing theoretical quantiles: ", e$message)
      rep(NA, length(probs))
    })

    # Remove NA values
    valid_idx <- is.finite(theoretical_q)
    empirical_q <- empirical_q[valid_idx]
    theoretical_q <- theoretical_q[valid_idx]

    if (length(theoretical_q) == 0) {
      stop("No valid data for Q-Q plot")
    }

    plot(theoretical_q, empirical_q,
         main = "CTP Fit: Q-Q Plot",
         xlab = "Theoretical Quantiles", ylab = "Empirical Quantiles",
         pch = 16, col = "steelblue")
    abline(0, 1, col = "coral", lwd = 2, lty = 2)
  }
}
#' Plot method for zictpfit objects
#'
#' @description
#' Creates diagnostic plots for Zero-Modified CTP distribution fits,
#' including frequency comparisons, CDF plots, and Q-Q plots.
#'
#' @param x A zictpfit object from zictp.fit()
#' @param type Type of plot: "frequency" (default), "cdf", or "qq"
#' @param ... Additional graphical parameters (currently ignored)
#'
#' @return
#' No return value. Called for its side effect of producing diagnostic plots.
#'
#' @export
plot.zictpfit <- function(x, type = c("frequency", "cdf", "qq"), ...) {

  oldpar <- par(no.readonly = TRUE)
  on.exit(par(oldpar))
  par(mfrow = c(1, 2))

  type <- match.arg(type)


  if (type == "frequency") {
    freq_df <- x$fitted_freq

    # Handle edge cases
    if (is.null(freq_df) || nrow(freq_df) == 0) {
      stop("No frequency data available for plotting")
    }

    # Ensure columns exist
    if (!all(c("x", "Freq", "expected") %in% names(freq_df))) {
      stop("Frequency dataframe is missing required columns")
    }

    # Remove any NA or infinite values
    freq_df <- freq_df[is.finite(freq_df$x) & is.finite(freq_df$Freq) & is.finite(freq_df$expected), ]

    if (nrow(freq_df) == 0) {
      stop("No valid frequency data after removing NA/Inf values")
    }

    # Determine plotting range
    max_x_plot <- min(max(freq_df$x, na.rm = TRUE),
                      quantile(x$data, 0.99, na.rm = TRUE) + 5)
    freq_df <- freq_df[freq_df$x <= max_x_plot, ]

    if (nrow(freq_df) == 0) {
      stop("No data in plotting range")
    }

    counts_mat <- rbind(
      Observed = freq_df$Freq,
      Expected = freq_df$expected
    )

    # Ensure matrix is valid
    if (!is.matrix(counts_mat) || ncol(counts_mat) == 0) {
      stop("Unable to create valid plotting matrix")
    }

    colnames(counts_mat) <- as.character(freq_df$x)

    barplot(counts_mat, beside = TRUE,
            col = c("steelblue", "coral"),
            main = "ZM-CTP Fit: Observed vs Expected Frequencies",
            xlab = "Count", ylab = "Frequency",
            legend.text = TRUE,
            args.legend = list(x = "topright", bty = "n"))

  } else if (type == "cdf") {
    if (length(x$data) == 0) {
      stop("No data available for CDF plot")
    }

    x_range <- 0:max(x$data, na.rm = TRUE)

    ecdf_vals <- sapply(x_range, function(q) mean(x$data <= q, na.rm = TRUE))

    tcdf_vals <- tryCatch({
      pzictp(x_range, x$estimates["a"], x$estimates["b"],
             x$estimates["gama"], x$estimates["omega"])
    }, error = function(e) {
      warning("Error computing theoretical CDF: ", e$message)
      rep(NA, length(x_range))
    })

    # Remove NA values
    valid_idx <- is.finite(ecdf_vals) & is.finite(tcdf_vals)
    x_range <- x_range[valid_idx]
    ecdf_vals <- ecdf_vals[valid_idx]
    tcdf_vals <- tcdf_vals[valid_idx]

    if (length(x_range) == 0) {
      stop("No valid data for CDF plot")
    }

    plot(x_range, ecdf_vals, type = "s", lwd = 2, col = "steelblue",
         main = "ZM-CTP Fit: Empirical vs Theoretical CDF",
         xlab = "Count", ylab = "Cumulative Probability",
         ylim = c(0, 1))
    lines(x_range, tcdf_vals, type = "s", lwd = 2, col = "coral", lty = 2)
    legend("bottomright", legend = c("Empirical", "Theoretical"),
           col = c("steelblue", "coral"), lwd = 2, lty = c(1, 2), bty = "n")

  } else if (type == "qq") {
    if (length(x$data) == 0) {
      stop("No data available for Q-Q plot")
    }

    n <- length(x$data)
    probs <- (1:n - 0.5) / n

    empirical_q <- sort(x$data)

    theoretical_q <- tryCatch({
      qzictp(probs, x$estimates["a"], x$estimates["b"],
             x$estimates["gama"], x$estimates["omega"])
    }, error = function(e) {
      warning("Error computing theoretical quantiles: ", e$message)
      rep(NA, length(probs))
    })

    # Remove NA values
    valid_idx <- is.finite(theoretical_q)
    empirical_q <- empirical_q[valid_idx]
    theoretical_q <- theoretical_q[valid_idx]

    if (length(theoretical_q) == 0) {
      stop("No valid data for Q-Q plot")
    }

    plot(theoretical_q, empirical_q,
         main = "ZM-CTP Fit: Q-Q Plot",
         xlab = "Theoretical Quantiles", ylab = "Empirical Quantiles",
         pch = 16, col = "steelblue")
    abline(0, 1, col = "coral", lwd = 2, lty = 2)
  }
}
