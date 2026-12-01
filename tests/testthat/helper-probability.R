probability_example <- function() {
  patient <- group_data_patient(
    group_example_patient(),
    arm = "arm",
    treatment = "Lev+5FU",
    time = "time",
    event = "event"
  )
  summary <- group_data_summary(
    group_example_summary(),
    variable = "variable",
    level = "level",
    patients = "patients",
    events = "events",
    hazard_ratio = "hazard_ratio"
  )
  list(patient = patient, summary = summary)
}

probability_small <- function() {
  patient <- tibble::tibble(
    treatment = c(0L, 1L, 0L, 1L, 0L, 1L),
    time = c(1, 2, 2, 3, 4, 0.5),
    event = c(1L, 1L, 0L, 0L, 1L, 1L)
  )
  summary <- tibble::tibble(
    variable = c("age", "age", "sex", "sex", "sex"),
    level = c("young", "old", "male", "female", "other"),
    patients = c(2L, 4L, 1L, 2L, 3L),
    events = c(1L, 3L, 1L, 1L, 2L),
    hazard_ratio = exp(c(-0.5, 0.3, 0.2, -0.1, 0))
  )
  list(patient = patient, summary = summary)
}

# Two-step root finding from the "Prognostic effects" section of
# vignette("estimates"): solve level 1 for Lambda_0(tau_1), then each other
# level for gamma_k.
gamma_reference <- function(e, n, beta, zbar) {
  e <- pmax(1 / 2, pmin(e, n - 1 / 2))
  s <- 1 - e / n
  f <- \(H, gamma, k) {
    (1 - zbar) *
      exp(-H * exp(gamma)) +
      zbar * exp(-H * exp(gamma + beta[k])) -
      s[k]
  }
  H <- stats::uniroot(
    f,
    c(0, 1e4),
    gamma = 0,
    k = 1L,
    tol = 1e-14
  )$root
  gamma <- vapply(
    seq_along(e)[-1L],
    \(k) stats::uniroot(f, c(-50, 50), H = H, k = k, tol = 1e-14)$root,
    numeric(1L)
  )
  c(0, gamma)
}

# Literal recursion from the "Baseline cumulative hazard" section of
# vignette("estimates").
breslow_reference <- function(z, t, d, gamma, beta, n) {
  pi <- n / sum(n)
  m <- \(H, z) {
    a <- exp(gamma + beta * z)
    w <- pi * exp(-H * a)
    sum(a * w) / sum(w)
  }
  order <- order(t)
  H <- numeric(length(t) + 1L)
  for (i in seq_along(order)) {
    j <- order[i]
    r_0 <- sum(t >= t[j] & z == 0)
    r_1 <- sum(t >= t[j] & z == 1)
    H[i + 1L] <- H[i] + d[j] / (r_0 * m(H[i], 0) + r_1 * m(H[i], 1))
  }
  vapply(t, \(t_i) H[sum(t <= t_i) + 1L], numeric(1L))
}
