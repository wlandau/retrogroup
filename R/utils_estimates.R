#' @title Solve the censoring equation of one or more subgroup levels
#' @noRd
#' @description Vectorized Newton solver behind the "Prognostic effects"
#'   section of `vignette("estimates", package = "retrogroup")`.
#'   For each element, it solves \eqn{h(u) = q} for \eqn{u > 0}, where
#'   \deqn{h(u) := 1 - (1 - \bar{z}) e^{-u} - \bar{z} e^{-c u}.}
#'   In terms of the vignette, \eqn{q = \tilde{e}_k / n_k},
#'   \eqn{c = \exp(\beta_k)}, and \eqn{u = \Lambda_0(\tau_k)
#'   \exp(\hat{\gamma}_k)}.
#' @details \eqn{h} increases strictly from 0 to 1 and is concave, so a
#'   unique root exists for \eqn{0 < q < 1}. The starting point is the
#'   largest of three lower bounds on the root:
#'   * \eqn{-\log(1 - q) / (1 - \bar{z} + \bar{z} c)}, from Jensen's
#'     inequality, which is exact when \eqn{c = 1}.
#'   * \eqn{\log((1 - \bar{z}) / (1 - q))}, from dropping the second term
#'     of \eqn{1 - h}.
#'   * \eqn{\log(\bar{z} / (1 - q)) / c}, from dropping the first term
#'     of \eqn{1 - h}.
#'
#'   Starting at or below the root, every Newton step on a concave
#'   increasing function stays at or below the root, so the iterates
#'   increase monotonically and converge quadratically without
#'   overshooting or leaving the domain. `expm1()` keeps \eqn{h} accurate
#'   when \eqn{q} is close to 0.
#' @return Numeric vector of roots \eqn{u}, one per element of `q`.
#' @param q Numeric vector strictly between 0 and 1.
#' @param c Numeric vector of strictly positive values, same length as
#'   `q`.
#' @param zbar Number strictly between 0 and 1, the proportion
#'   \eqn{\bar{z}} of patients randomized to treatment.
#' @param iterations Positive integer, maximum number of Newton steps.
#' @param tolerance Positive number. Iteration stops when every step is
#'   at most `tolerance` times the current value of \eqn{u}.
#' @examples
#'   u <- estimates_root(q = c(0.1, 0.5, 0.9), c = c(0.5, 1, 2), zbar = 0.5)
#'   1 - 0.5 * exp(-u) - 0.5 * exp(-c(0.5, 1, 2) * u)
estimates_root <- function(q, c, zbar, iterations = 100L, tolerance = 1e-12) {
  s <- 1 - q
  u <- pmax(
    -log1p(-q) / (1 - zbar + zbar * c),
    log((1 - zbar) / s),
    log(zbar / s) / c,
    0
  )
  iteration <- 0L
  while (iteration < iterations) {
    iteration <- iteration + 1L
    e0 <- exp(-u)
    e1 <- exp(-c * u)
    h <- -(1 - zbar) * expm1(-u) - zbar * expm1(-c * u)
    step <- (q - h) / ((1 - zbar) * e0 + zbar * c * e1)
    # Rounding error near the root can make a step slightly negative.
    step <- pmax(step, 0)
    u <- u + step
    if (all(step <= tolerance * u)) {
      return(u)
    }
  }
  throw_error("Root finding for the prognostic effects did not converge.")
}

#' @title Estimate the prognostic effects of one subgroup variable
#' @noRd
#' @description Implements the "Prognostic effects" section of
#'   `vignette("estimates", package = "retrogroup")`: clamps each event
#'   count to \eqn{\tilde{e}_k = \max(1/2, \min(e_k, n_k - 1/2))}, then
#'   solves the censoring equation of every level.
#' @details The vignette first solves the equation of level 1 for
#'   \eqn{\Lambda_0(\tau_1)}, then solves the equation of each level
#'   \eqn{k > 1} for \eqn{\hat{\gamma}_k} with
#'   \eqn{\Lambda_0(\tau_k) = \Lambda_0(\tau_1)}. In terms of
#'   \eqn{u_k := \Lambda_0(\tau_1) \exp(\hat{\gamma}_k)}, the equations of
#'   all levels have the same form, so `estimates_root()` solves them all
#'   at once and \eqn{\hat{\gamma}_k = \log(u_k / u_1)}.
#' @return Numeric vector \eqn{\hat{\gamma}_1, \ldots, \hat{\gamma}_K}
#'   with \eqn{\hat{\gamma}_1 = 0}.
#' @param e Numeric vector, assumed number of events \eqn{e_k} of each
#'   level.
#' @param n Numeric vector, assumed number of patients \eqn{n_k} of each
#'   level.
#' @param beta Numeric vector, log of the assumed hazard ratio
#'   \eqn{\beta_k} of each level.
#' @param zbar Number strictly between 0 and 1, the proportion
#'   \eqn{\bar{z}} of patients randomized to treatment.
#' @examples
#'   estimates_gamma(
#'     e = c(40, 60),
#'     n = c(100, 100),
#'     beta = log(c(0.8, 0.8)),
#'     zbar = 0.5
#'   )
estimates_gamma <- function(e, n, beta, zbar) {
  e <- pmax(1 / 2, pmin(e, n - 1 / 2))
  u <- estimates_root(q = e / n, c = exp(beta), zbar = zbar)
  log(u / u[1L])
}

#' @title Modified Breslow estimate of the baseline cumulative hazard
#' @noRd
#' @description Implements the "Baseline cumulative hazard" section of
#'   `vignette("estimates", package = "retrogroup")`. With patients in
#'   increasing order of time, \eqn{H_0 = 0} and
#'   \deqn{H_i = H_{i - 1} + \frac{d_i}{r_{0i} m_0(H_{i - 1}) +
#'   r_{1i} m_1(H_{i - 1})}}
#'   where \eqn{r_{zi}} is the number of patients in arm \eqn{z} with
#'   \eqn{t_j \ge t_i} and \eqn{m_z(H)} is the conditional expected
#'   relative hazard. The estimate for patient \eqn{i} is
#'   \eqn{H_{N(t_i)}}, so tied patients share the same estimate.
#' @details Censored patients leave \eqn{H} unchanged, so the loop only
#'   visits patients with events. Patients need not be sorted: the
#'   function orders them internally and returns the estimates in the
#'   original order. Within tied times, the order of the patients does not
#'   change \eqn{H_{N(t)}} because tied patients share the same risk sets.
#' @return Numeric vector with \eqn{\hat{\Lambda}_0(t_i)} for each patient,
#'   in the same order as `t`.
#' @param z Integer vector, treatment indicator of each patient.
#' @param t Numeric vector, time of each patient.
#' @param d Integer vector, event indicator of each patient.
#' @param gamma Numeric vector, estimated prognostic effect
#'   \eqn{\hat{\gamma}_k} of each level.
#' @param beta Numeric vector, log of the assumed hazard ratio
#'   \eqn{\beta_k} of each level.
#' @param n Numeric vector, assumed number of patients \eqn{n_k} of each
#'   level, for the prior probabilities \eqn{\pi_k = n_k / n}.
#' @examples
#'   patient <- group_data_patient(
#'     group_example_patient(),
#'     arm = "arm",
#'     treatment = "Lev+5FU",
#'     time = "time",
#'     event = "event"
#'   )
#'   Lambda_0 <- estimates_breslow(
#'     z = patient$treatment,
#'     t = patient$time,
#'     d = patient$event,
#'     gamma = c(0, 0.2),
#'     beta = log(c(0.7, 0.6)),
#'     n = c(300, 315)
#'   )
#'   head(Lambda_0)
estimates_breslow <- function(z, t, d, gamma, beta, n) {
  order <- order(t)
  t_sorted <- t[order]
  # Risk sets r_{zi}: number of patients in arm z with t_j >= t_i.
  # findInterval(left.open = TRUE) counts the times strictly below t_i.
  t_0 <- sort(t[z == 0L])
  t_1 <- sort(t[z == 1L])
  events <- order[d[order] == 1L]
  t_events <- t[events]
  r_0 <- length(t_0) - findInterval(t_events, t_0, left.open = TRUE)
  r_1 <- length(t_1) - findInterval(t_events, t_1, left.open = TRUE)
  # Relative hazards a_{kz} = exp(gamma_k + beta_k z) and their offsets
  # from the minimum, which keep exp(-H * a) from underflowing in m_z(H).
  a_0 <- exp(gamma)
  a_1 <- exp(gamma + beta)
  shift_0 <- a_0 - min(a_0)
  shift_1 <- a_1 - min(a_1)
  pi <- n / sum(n)
  increment <- numeric(length(events))
  H <- 0
  for (i in seq_along(events)) {
    w_0 <- pi * exp(-H * shift_0)
    w_1 <- pi * exp(-H * shift_1)
    m_0 <- sum(a_0 * w_0) / sum(w_0)
    m_1 <- sum(a_1 * w_1) / sum(w_1)
    increment[i] <- 1 / (r_0[i] * m_0 + r_1[i] * m_1)
    H <- H + increment[i]
  }
  # H_{N(t)}: the running sum after the last event at or before t.
  cumulative <- c(0, cumsum(increment))
  cumulative[findInterval(t, t_events) + 1L]
}
