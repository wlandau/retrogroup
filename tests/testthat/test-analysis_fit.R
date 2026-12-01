# Exhaustive checks of the compiled Cox fit behind analysis_fit() and the
# optimizers. Every finite estimate is checked three ways:
#   1. Against survival::coxph(ties = "efron") with a very strict
#      convergence tolerance.
#   2. Against an independent pure R reference that writes the Efron
#      partial likelihood score patient by patient, straight from the
#      definition, and finds its root with stats::uniroot().
#   3. By the reference score at the estimate, which must be zero up to
#      rounding error.
# Where the partial likelihood has no finite maximum, the fit must be NA,
# and the reference score must not change sign on a wide interval.

# Score of the Efron log partial likelihood at beta, from the definition:
# for each distinct event time with D tied deaths, the l-th death
# (l = 0, ..., D - 1) has risk set weight
# sum_{at risk} w - (l / D) sum_{tied deaths} w, with w = exp(beta z).
# This loop is slow (patients x events), so it only cross-checks the
# vectorized efron_score() below on small datasets.
efron_score_loop <- function(beta, z, t, d) {
  w <- exp(beta * z)
  score <- 0
  for (time in unique(t[d == 1L])) {
    risk <- t >= time
    tied <- t == time & d == 1L
    deaths <- sum(tied)
    score <- score + sum(z[tied])
    for (l in seq_len(deaths) - 1L) {
      f <- l / deaths
      denominator <- sum(w[risk]) - f * sum(w[tied])
      numerator <- sum((z * w)[risk]) - f * sum((z * w)[tied])
      score <- score - numerator / denominator
    }
  }
  score
}

# Same score in O(n log n): risk set sums are reverse cumulative sums over
# patients sorted by time, and tied death sums come from rowsum().
efron_score <- function(beta, z, t, d) {
  if (!any(d == 1L)) {
    return(0)
  }
  o <- order(t)
  z <- z[o]
  t <- t[o]
  d <- d[o]
  w <- exp(beta * z)
  times <- unique(t[d == 1L])
  first <- match(times, t)
  risk_w <- rev(cumsum(rev(w)))[first]
  risk_zw <- rev(cumsum(rev(z * w)))[first]
  event <- d == 1L
  group <- factor(t[event], levels = times)
  tied_w <- rowsum(w[event], group, reorder = TRUE)[, 1L]
  tied_zw <- rowsum((z * w)[event], group, reorder = TRUE)[, 1L]
  deaths <- tabulate(group, nbins = length(times))
  # One row per death: its event time j and its index l = 0, ..., D_j - 1.
  j <- rep(seq_along(times), deaths)
  l <- sequence(deaths) - 1L
  f <- l / deaths[j]
  sum(z[event]) -
    sum((risk_zw[j] - f * tied_zw[j]) / (risk_w[j] - f * tied_w[j]))
}

efron_reference <- function(z, t, d, bound = 40) {
  if (!length(t)) {
    return(NA_real_)
  }
  f <- function(beta) efron_score(beta, z, t, d)
  lower <- f(-bound)
  upper <- f(bound)
  if (!(lower > 0 && upper < 0)) {
    return(NA_real_)
  }
  stats::uniroot(f, c(-bound, bound), tol = 1e-14, maxiter = 1000L)$root
}

# Estimate of survival::coxph(ties = "efron") with a very strict tolerance,
# and a bound on its own numerical error. coxph() accumulates its risk set
# sums in one running pass, so on large datasets its estimate can sit
# slightly off the root of the score. The Newton error bound
# |U(beta)| / I(beta) measures that, with U from efron_score() and
# 1 / I(beta) from coxph()'s own variance.
coxph_reference <- function(z, t, d) {
  fit <- suppressWarnings(
    survival::coxph(
      survival::Surv(t, d) ~ z,
      ties = "efron",
      control = survival::coxph.control(
        eps = 1e-14,
        toler.chol = 1e-15,
        iter.max = 1000L
      )
    )
  )
  beta <- unname(stats::coef(fit))
  list(
    beta = beta,
    error = abs(efron_score(beta, z, t, d)) * fit$var[1L, 1L]
  )
}

# Check one dataset. Returns the estimate invisibly.
expect_fit <- function(z, t, d, label = "") {
  fit <- retrogroup:::analysis_fit(z, t, d)
  reference <- efron_reference(z, t, d)
  if (is.na(reference)) {
    expect_identical(fit, NA_real_, label = label)
    return(invisible(fit))
  }
  expect_true(is.finite(fit), label = label)
  coxph <- coxph_reference(z, t, d)
  expect_lte(
    abs(fit - coxph$beta),
    1e-9 * (1 + abs(fit)) + 2 * coxph$error,
    label = paste(label, "vs coxph")
  )
  # coxph()'s own error is tiny, so the comparison above stays strict.
  expect_lte(
    coxph$error,
    1e-7 * (1 + abs(fit)),
    label = paste(label, "coxph error")
  )
  expect_lte(
    abs(fit - reference),
    1e-8 * (1 + abs(fit)),
    label = paste(label, "vs reference")
  )
  information <- sum(d) # Crude scale for the score.
  expect_lte(
    abs(efron_score(fit, z, t, d)),
    1e-9 * information,
    label = paste(label, "score")
  )
  invisible(fit)
}

# Binary covariate versions of the datasets in the survival package.
survival_datasets <- function() {
  colon <- survival::colon
  pbc <- survival::pbc[!is.na(survival::pbc$trt), ]
  heart <- survival::heart
  out <- list(
    lung = with(
      survival::lung,
      list(z = as.integer(sex == 2), t = time, d = as.integer(status == 2))
    ),
    veteran = with(
      survival::veteran,
      list(z = as.integer(trt == 2), t = time, d = status)
    ),
    ovarian = with(
      survival::ovarian,
      list(z = as.integer(rx == 2), t = futime, d = fustat)
    ),
    pbc = with(
      pbc,
      list(z = as.integer(trt == 2), t = time, d = as.integer(status == 2))
    ),
    aml = with(
      survival::aml,
      list(z = as.integer(x == "Maintained"), t = time, d = status)
    ),
    rats = with(survival::rats, list(z = rx, t = time, d = status)),
    retinopathy = with(
      survival::retinopathy,
      list(z = trt, t = futime, d = status)
    ),
    cgd = with(
      survival::cgd[survival::cgd$enum == 1, ],
      list(z = as.integer(treat == "rIFN-g"), t = tstop, d = status)
    ),
    heart = with(
      heart[!duplicated(heart$id, fromLast = TRUE), ],
      list(z = as.integer(transplant == "1"), t = stop, d = as.integer(event))
    )
  )
  arms <- list(c("Obs", "Lev"), c("Obs", "Lev+5FU"), c("Lev", "Lev+5FU"))
  for (etype in 1:2) {
    for (arm in arms) {
      data <- colon[colon$etype == etype & colon$rx %in% arm, ]
      name <- paste0("colon_", etype, "_", arm[1L], "_", arm[2L])
      out[[name]] <- list(
        z = as.integer(data$rx == arm[2L]),
        t = data$time,
        d = data$status
      )
    }
  }
  out
}

test_that("the Cox fit reproduces the closed form Efron example", {
  # Test data 1 of the "Software validation" vignette of the survival
  # package (Therneau, vignette("validate", package = "survival")):
  # the Efron estimate is log(r) for the positive root r of a cubic.
  phi <- acos((45 / 23) * sqrt(3 / 23))
  r <- 2 * sqrt(23 / 3) * cos(phi / 3)
  expect_equal(
    retrogroup:::analysis_fit(
      z = c(1L, 1L, 1L, 0L, 0L, 0L),
      t = c(1, 1, 6, 6, 8, 9),
      d = c(1L, 0L, 1L, 1L, 0L, 1L)
    ),
    log(r),
    tolerance = 1e-14
  )
  expect_equal(log(r), 1.676857, tolerance = 1e-6)
})

test_that("the vectorized reference score matches the definition", {
  set.seed(5)
  for (rep in seq_len(200L)) {
    n <- sample(c(3L, 10L, 40L), 1L)
    z <- stats::rbinom(n, 1L, 0.5)
    t <- sample(c(1:5, stats::runif(5L, 0, 6)), n, replace = TRUE)
    d <- stats::rbinom(n, 1L, 0.7)
    beta <- stats::rnorm(1L, sd = 2)
    expect_equal(
      efron_score(beta, z, t, d),
      efron_score_loop(beta, z, t, d),
      tolerance = 1e-12
    )
  }
})

test_that("the Cox fit matches survival on the survival datasets", {
  for (name in names(datasets <- survival_datasets())) {
    data <- datasets[[name]]
    fit <- expect_fit(data$z, data$t, data$d, label = name)
    expect_true(is.finite(fit), label = name)
  }
})

test_that("the Cox fit matches survival on random subsets of real data", {
  datasets <- survival_datasets()[c("lung", "colon_2_Obs_Lev+5FU", "pbc")]
  set.seed(0)
  for (name in names(datasets)) {
    data <- datasets[[name]]
    n <- length(data$t)
    for (rep in seq_len(300L)) {
      size <- sample(c(2:10, 20L, 50L, 100L, n %/% 2L, n), 1L)
      members <- sample.int(n, min(size, n))
      expect_fit(
        data$z[members],
        data$t[members],
        data$d[members],
        label = paste(name, rep)
      )
    }
  }
})

test_that("the Cox fit matches survival on simulated stress cases", {
  set.seed(1)
  simulate <- function(n, beta, ties = Inf, censor = 0.3, p = 0.5) {
    z <- stats::rbinom(n, 1L, p)
    t <- stats::rexp(n, exp(beta * z))
    if (is.finite(ties)) {
      t <- ceiling(t * ties / stats::quantile(t, 0.9))
    }
    d <- stats::rbinom(n, 1L, 1 - censor)
    list(z = z, t = t, d = d)
  }
  cases <- list(
    heavy_ties = simulate(200L, 0.5, ties = 3),
    extreme_ties = simulate(300L, -0.7, ties = 1),
    moderate_ties = simulate(500L, 0.2, ties = 20),
    no_ties = simulate(500L, -0.3),
    imbalanced = simulate(400L, 0.4, p = 1 / 21),
    imbalanced_reverse = simulate(400L, 0.4, p = 20 / 21),
    large_positive = simulate(300L, 4),
    large_negative = simulate(300L, -4),
    heavy_censoring = simulate(300L, 0.3, censor = 0.9),
    no_censoring = simulate(300L, 0.3, censor = 0),
    tiny = simulate(4L, 0, censor = 0),
    large_n = simulate(20000L, 0.25, ties = 50)
  )
  # All events at one time, with censoring tied at the same time.
  cases$one_time <- list(
    z = rep(0:1, 10L),
    t = rep(5, 20L),
    d = rep(c(1L, 1L, 0L, 1L, 0L), 4L)
  )
  # Censoring tied with events at every time.
  cases$tied_censoring <- list(
    z = rep(0:1, each = 2L, times = 5L),
    t = rep(1:5, each = 4L),
    d = rep(c(1L, 0L), 10L)
  )
  # One event per arm.
  cases$single_events <- list(
    z = c(0L, 0L, 0L, 1L, 1L, 1L),
    t = c(1, 2, 3, 1.5, 2.5, 3.5),
    d = c(0L, 1L, 0L, 0L, 1L, 0L)
  )
  for (name in names(cases)) {
    data <- cases[[name]]
    expect_fit(data$z, data$t, data$d, label = name)
  }
  for (rep in seq_len(500L)) {
    data <- simulate(
      sample(c(5L, 10L, 30L, 100L), 1L),
      stats::rnorm(1L, sd = 1.5),
      ties = sample(c(1, 2, 5, Inf), 1L),
      censor = stats::runif(1L, 0, 0.8),
      p = stats::runif(1L, 0.1, 0.9)
    )
    expect_fit(data$z, data$t, data$d, label = paste("random", rep))
  }
})

test_that("the Cox fit is NA when the partial likelihood has no maximum", {
  fit <- retrogroup:::analysis_fit
  # Every treated death happens while no control is at risk.
  z <- c(0L, 0L, 1L, 1L, 1L)
  t <- c(1, 2, 3, 4, 5)
  d <- c(1L, 0L, 1L, 1L, 0L)
  expect_identical(fit(z, t, d), NA_real_)
  expect_warning(
    survival::coxph(survival::Surv(t, d) ~ z),
    "infinite|converge"
  )
  # Every control death happens while no treated patient is at risk.
  expect_identical(fit(1L - z, t, d), NA_real_)
  # No events in one arm, no events at all, one arm empty, no patients.
  expect_identical(fit(c(0L, 0L, 1L, 1L), 1:4, c(1L, 1L, 0L, 0L)), NA_real_)
  expect_identical(fit(c(0L, 1L), 1:2, c(0L, 0L)), NA_real_)
  expect_identical(fit(c(1L, 1L), 1:2, c(1L, 1L)), NA_real_)
  expect_identical(fit(integer(0L), numeric(0L), integer(0L)), NA_real_)
  # Over random small subsets, NA exactly when the reference score does
  # not change sign, and survival then warns or runs off to a huge value.
  set.seed(2)
  data <- survival_datasets()$lung
  infinite <- 0L
  for (rep in seq_len(2000L)) {
    members <- sample.int(length(data$t), sample(3:8, 1L))
    z <- data$z[members]
    t <- data$t[members]
    d <- data$d[members]
    estimate <- fit(z, t, d)
    reference <- efron_reference(z, t, d)
    expect_identical(is.na(estimate), is.na(reference))
    if (is.na(estimate) && any(d[z == 0] == 1) && any(d[z == 1] == 1)) {
      infinite <- infinite + 1L
      warned <- FALSE
      beta <- withCallingHandlers(
        unname(stats::coef(survival::coxph(survival::Surv(t, d) ~ z))),
        warning = function(condition) {
          warned <<- TRUE
          invokeRestart("muffleWarning")
        }
      )
      expect_true(warned || abs(beta) > 10)
    }
  }
  expect_gt(infinite, 10L)
})

test_that("the Cox fit does not depend on the order of the patients", {
  data <- survival_datasets()$`colon_2_Obs_Lev+5FU`
  fit <- retrogroup:::analysis_fit(data$z, data$t, data$d)
  set.seed(3)
  for (rep in seq_len(20L)) {
    order <- sample.int(length(data$t))
    expect_equal(
      retrogroup:::analysis_fit(data$z[order], data$t[order], data$d[order]),
      fit,
      tolerance = 1e-12
    )
  }
  expect_identical(
    retrogroup:::analysis_fit(as.double(data$z), data$t, as.double(data$d)),
    fit
  )
})

test_that("the masked fit of the optimizers equals analysis_fit()", {
  data <- probability_example()$patient
  problem <- retrogroup:::optimize_problem(
    z = data$treatment,
    t = data$time,
    d = data$event,
    hazard_ratio = 1,
    patients = nrow(data),
    events = sum(data$event)
  )
  set.seed(4)
  for (rep in seq_len(200L)) {
    members <- stats::runif(nrow(data)) < stats::runif(1L, 0.01, 1)
    expect_identical(
      .Call(
        retrogroup:::retrogroup_cox_fit,
        problem$z,
        problem$t,
        problem$d,
        members[problem$order]
      ),
      retrogroup:::analysis_fit(
        data$treatment[members],
        data$time[members],
        data$event[members]
      )
    )
  }
})

test_that("the compiled Cox fit rejects invalid arguments", {
  call <- function(z = c(0, 1), t = c(1, 2), d = c(1L, 1L), m = c(TRUE, TRUE)) {
    .Call(retrogroup:::retrogroup_cox_fit, z, t, d, m)
  }
  expect_true(is.na(call()))
  expect_error(call(z = c(0L, 1L)), "z must be a double")
  expect_error(call(t = c(1L, 2L)), "t must be a double")
  expect_error(call(d = c(1, 1)), "d must be an integer")
  expect_error(call(m = c(1L, 1L)), "members must be a logical")
  expect_error(call(z = 0), "same length")
  expect_error(call(t = c(2, 1)), "sorted")
  expect_error(call(t = c(1, Inf)), "finite")
  expect_error(call(t = c(1, NA)), "finite")
  expect_error(call(z = c(0, 2)), "only 0 and 1")
  expect_error(call(z = c(0, NA)), "only 0 and 1")
  expect_error(call(d = c(1L, 2L)), "only 0 and 1")
  expect_error(call(d = c(1L, NA)), "only 0 and 1")
  expect_error(call(m = c(TRUE, NA)), "missing")
  expect_identical(
    .Call(
      retrogroup:::retrogroup_cox_fit,
      numeric(0L),
      numeric(0L),
      integer(0L),
      logical(0L)
    ),
    NA_real_
  )
})
