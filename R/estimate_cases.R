#' Estimate cumulative cases from deaths under exponential growth
#'
#' Back-calculates the cumulative number of cases from observed cumulative deaths,
#' accounting for the delay from symptom onset to death in an exponentially growing
#' epidemic. Assumes exponential growth and a fixed case fatality ratio (CFR).
#'
#' The method assumes cases grow exponentially with rate \eqn{r}, and deaths at
#' time \eqn{T} come from cases that had symptom onset at earlier times \eqn{s},
#' distributed according to the delay distribution \eqn{f}. The relationship is:
#'
#' \eqn{D_T = CFR \times \int_0^T e^{rs} f(T-s) ds}
#'
#' Rearranging to estimate cases:
#'
#' \eqn{C_T = D_T / (CFR \times K_T)}
#'
#' where \eqn{K_T = e^{-rT} \int_0^T e^{rs} f(T-s) ds} is an adjustment factor.
#'
#' @param deaths Numeric. Cumulative number of observed deaths at time `time`.
#' @param delay_density Function. Probability density function of the delay from
#' symptom onset to death. For example, `function(x) dgamma(x, shape = 4.42, rate = 0.388)`.
#' @param cfr Numeric. Assumed case fatality ratio (0 < CFR <= 1).
#' @param time Numeric. Time point at which deaths are observed (days since outbreak start).
#' @param growth_rate Numeric. Exponential growth rate of the epidemic per day.
#' Either `growth_rate` or `doubling_time` must be provided.
#' @param doubling_time Numeric. Time in days for cases to double. If provided,
#' `growth_rate` is calculated as `log(2) / doubling_time`.
#'
#' @return An object of class `cfr_cases_estimate` containing:
#'   \item{cases}{Estimated cumulative cases at time `time`}
#'   \item{deaths}{Input cumulative deaths}
#'   \item{cfr}{Input case fatality ratio}
#'   \item{time}{Input observation time}
#'   \item{growth_rate}{Epidemic growth rate (per day)}
#'   \item{doubling_time}{Doubling time (days)}
#'   \item{adjustment_factor}{Dimensionless factor accounting for exponential growth and delays}
#'   \item{integral_value}{Numerical integral value used in calculation}
#'
#' @details
#' The adjustment factor \eqn{K_T} accounts for how the exponential growth of cases
#' and the delay distribution together affect the relationship between deaths and cases.
#' A larger adjustment factor indicates cases are underestimated more by observed deaths
#' alone (due to rapid exponential growth and reporting delays).
#'
#' The function uses numerical integration via [stats::integrate()], so efficiency is
#' not constrained and the method works with any delay distribution.
#'
#' @examples
#' # Estimate cases from deaths in early Ebola outbreak
#' estimate_cases(
#'   deaths = 100,
#'   delay_density = function(x) dgamma(x, shape = 4.42, rate = 0.388),
#'   cfr = 0.90,
#'   time = 30,
#'   doubling_time = 3
#' )
#'
#' @export
estimate_cases <- function(
  deaths,
  delay_density,
  cfr,
  time,
  growth_rate = NULL,
  doubling_time = NULL
) {
  # Input validation
  stopifnot(
    "deaths must be numeric and non-negative" = is.numeric(deaths) &&
      deaths >= 0,
    "cfr must be numeric, positive, and at most 1" = is.numeric(cfr) &&
      cfr > 0 &&
      cfr <= 1,
    "time must be numeric and positive" = is.numeric(time) && time > 0,
    "delay_density must be a function" = is.function(delay_density)
  )

  # Determine growth rate from doubling time or use directly
  if (!is.null(doubling_time)) {
    stopifnot(
      "doubling_time must be numeric and positive" = is.numeric(
        doubling_time
      ) &&
        doubling_time > 0
    )
    if (!is.null(growth_rate)) {
      warning("Both growth_rate and doubling_time provided; using growth_rate")
    } else {
      growth_rate <- log(2) / doubling_time
    }
  }

  if (is.null(growth_rate)) {
    stop("Either growth_rate or doubling_time must be provided")
  }

  stopifnot(
    "growth_rate must be numeric and positive" = is.numeric(growth_rate) &&
      growth_rate > 0
  )

  # Numerical integration of: integral = exp(r*s) * f(T - s) for s in [0, T]
  # This integrand gives the weighted delay distribution accounting for exponential growth
  integrand <- function(s) {
    exp(growth_rate * s) * delay_density(time - s)
  }

  integral_result <- stats::integrate(
    f = integrand,
    lower = 0,
    upper = time,
    rel.tol = 1e-6
  )

  if (integral_result$message != "OK") {
    warning(paste("Integration note:", integral_result$message))
  }

  # The adjustment factor accounts for both exponential growth and delay distribution
  # K_T = exp(-r*T) * integral_from_0_to_T
  adjustment_factor <- exp(-growth_rate * time) * integral_result$value

  # Back-calculate cases: C_T = D_T / (CFR * K_T)
  cases <- deaths / (cfr * adjustment_factor)

  # Return structured result
  result <- list(
    cases = cases,
    deaths = deaths,
    cfr = cfr,
    time = time,
    growth_rate = growth_rate,
    doubling_time = log(2) / growth_rate,
    adjustment_factor = adjustment_factor,
    integral_value = integral_result$value
  )

  class(result) <- c("cfr_cases_estimate", "list")
  return(result)
}

#' Estimate outbreak duration using likelihood profile
#'
#' Estimates the number of days an epidemic has been active (or when it started)
#' using a Poisson likelihood approach. Under the assumption of exponential growth
#' from a single initial case, the observed number of deaths constrains the possible
#' outbreak durations. This function creates a likelihood profile over possible
#' durations and extracts the maximum likelihood estimate and confidence interval.
#'
#' The method assumes the observed cumulative deaths \eqn{D_T} follow a Poisson
#' distribution with mean equal to the expected deaths under the model. For each
#' candidate duration \eqn{T}, the expected deaths are:
#'
#' \eqn{E[D_T] = CFR \times \int_0^T e^{rs} f(T-s) ds}
#'
#' The Poisson log-likelihood is maximized over \eqn{T} to find the MLE. The
#' confidence interval is derived from the likelihood profile using the
#' chi-squared distribution.
#'
#' @param deaths Numeric. Observed cumulative deaths.
#' @param delay_density Function. Probability density function of delay from
#'   symptom onset to death (e.g., `function(x) dgamma(x, shape = 4.42, rate = 0.388)`).
#' @param cfr Numeric. Assumed case fatality ratio (0 < CFR <= 1).
#' @param growth_rate Numeric. Exponential growth rate per day.
#'   Either `growth_rate` or `doubling_time` must be provided.
#' @param doubling_time Numeric. Time in days for cases to double. If provided,
#'   `growth_rate` is calculated as `log(2) / doubling_time`.
#' @param conf_level Numeric. Confidence level for the interval (default 0.95 for 95% CI).
#'
#' @return An object of class `cfr_time_estimate` containing:
#'   \item{deaths}{Input observed deaths}
#'   \item{cfr}{Input case fatality ratio}
#'   \item{growth_rate}{Epidemic growth rate}
#'   \item{doubling_time}{Doubling time in days}
#'   \item{mle_time}{Maximum likelihood estimate of outbreak duration (days)}
#'   \item{mle_cases}{Estimated cumulative cases at MLE (C_T = exp(r*T))}
#'   \item{median_time}{Median outbreak duration from likelihood profile (days)}
#'   \item{ci_lower}{Lower confidence limit for outbreak duration}
#'   \item{ci_upper}{Upper confidence limit for outbreak duration}
#'   \item{confidence_level}{Requested confidence level}
#'   \item{likelihood_profile}{Data frame with time, log-likelihood, and expected deaths}
#'
#' @details
#' Under exponential growth from a single case, \eqn{C_T = e^{rT}}, so the
#' duration uniquely determines the total case count. The confidence intervals
#' correspond to a \eqn{\chi^2_1} distribution threshold on the log-likelihood
#' (specifically, threshold = max(log L) - qchisq(conf_level, df=1)/2).
#'
#' @examples
#' # Estimate outbreak duration given observed deaths
#' result <- estimate_time_from_deaths(
#'   deaths = 100,
#'   delay_density = function(x) dgamma(x, shape = 4.42, rate = 0.388),
#'   cfr = 0.90,
#'   doubling_time = 3
#' )
#' print(result)
#'
#' @export
estimate_time_from_deaths <- function(
  deaths,
  delay_density,
  severity_baseline,
  growth_rate = NULL,
  doubling_time = NULL,
  conf_level = 0.95
) {
  # Determine growth rate
  if (!is.null(doubling_time)) {
    stopifnot(
      "doubling_time must be numeric and positive" = is.numeric(
        doubling_time
      ) &&
        doubling_time > 0
    )
    if (!is.null(growth_rate)) {
      warning("Both growth_rate and doubling_time provided; using growth_rate")
    } else {
      growth_rate <- log(2) / doubling_time
    }
  }

  if (is.null(growth_rate)) {
    stop("Either growth_rate or doubling_time must be provided")
  }

  # Function to compute expected deaths for a given T
  expected_deaths_fn <- function(time) {
    integrand <- function(s) {
      exp(growth_rate * s) * delay_density(time - s)
    }

    integral_value <- tryCatch(
      stats::integrate(
        f = integrand,
        lower = 0,
        upper = time,
        rel.tol = 1e-6
      )$value,
      error = function(e) NA_real_
    )

    if (is.na(integral_value) || integral_value <= 0) {
      return(NA_real_)
    }

    # expected deaths = severity_baseline * integral
    return(severity_baseline * integral_value)
  }

  # Log-likelihood function (Poisson)
  log_likelihood <- function(time) {
    expected <- expected_deaths_fn(time)
    # if (is.na(expected) || expected <= 0) {
    #   return(-Inf)
    # }
    # Poisson log-likelihood -λ + k*log(λ) (drop constant ln(k!))
    -expected + deaths * log(expected)
  }

  # Estimate a reasonable range for T
  # Rough estimate: CFR × integral ≈ deaths
  # For large T: integral ≈ e^{rT} × adjustment_factor
  # So: CFR × e^{rT} × adjustment_factor ≈ deaths
  # Conservative estimate (adjustment_factor ≈ 1): T ≈ log(deaths/CFR) / r
  t_min_estimate <- log(deaths / cfr) / growth_rate

  # Broader search range
  t_search_upper <- max(t_min_estimate * 3, t_min_estimate + 50)

  # Find maximum likelihood estimate
  mle_result <- stats::optimize(
    f = log_likelihood,
    interval = c(0.1, t_search_upper),
    maximum = TRUE,
    tol = 1e-6
  )

  mle_time <- mle_result$maximum
  max_log_likelihood <- mle_result$objective

  # Create likelihood profile over a range of T values
  t_values <- seq(0.1, mle_time * 2, length.out = 300)
  log_lik_values <- sapply(t_values, log_likelihood)

  # Find confidence interval using chi-squared threshold
  # For 1 degree of freedom: chi2(conf_level, df=1) / 2 is the threshold
  chi2_threshold <- stats::qchisq(conf_level, df = 1) / 2
  likelihood_threshold <- max_log_likelihood - chi2_threshold

  # Find where log-likelihood is above threshold
  above_threshold <- log_lik_values >= likelihood_threshold
  valid_times <- t_values[above_threshold]

  if (length(valid_times) > 0) {
    ci_lower <- min(valid_times)
    ci_upper <- max(valid_times)
  } else {
    ci_lower <- NA
    ci_upper <- NA
  }

  # Median: use likelihood-weighted quantiles
  log_lik_normalized <- log_lik_values - max(log_lik_values)
  weights <- exp(log_lik_normalized)
  weights <- weights / sum(weights)

  # Calculate weighted cumulative sum
  cumsum_weights <- cumsum(weights)

  # Find median (0.5 quantile)
  median_idx <- which.min(abs(cumsum_weights - 0.5))
  median_time <- t_values[median_idx]

  # Return result
  result <- list(
    deaths = deaths,
    cfr = cfr,
    growth_rate = growth_rate,
    doubling_time = log(2) / growth_rate,
    mle_time = mle_time,
    mle_cases = exp(growth_rate * mle_time),
    median_time = median_time,
    ci_lower = ci_lower,
    ci_upper = ci_upper,
    confidence_level = conf_level,
    likelihood_profile = data.frame(
      time = t_values,
      log_likelihood = log_lik_values,
      expected_deaths = sapply(t_values, expected_deaths_fn)
    )
  )

  class(result) <- c("cfr_time_estimate", "list")
  return(result)
}
