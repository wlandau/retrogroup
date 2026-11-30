test_that("group_analysis_probability() has the expected structure", {
  data <- probability_example()
  x <- group_analysis_probability(data$patient, data$summary)
  expect_type(x, "list")
  expect_equal(names(x), c("age", "node4", "sex"))
  for (variable in names(x)) {
    p <- x[[variable]]
    expect_true(is.matrix(p))
    expect_type(p, "double")
    expect_equal(nrow(p), nrow(data$patient))
    expect_identical(
      colnames(p),
      data$summary$level[data$summary$variable == variable]
    )
    expect_false(anyNA(p))
    expect_true(all(p > 0 & p < 1))
    expect_equal(unname(rowSums(p)), rep(1, nrow(p)))
  }
})

test_that("group_analysis_probability() column order follows summary", {
  data <- probability_small()
  summary <- data$summary[c(4, 2, 5, 1, 3), ]
  x <- group_analysis_probability(data$patient, summary)
  expect_equal(names(x), c("sex", "age"))
  expect_identical(colnames(x$sex), c("female", "other", "male"))
  expect_identical(colnames(x$age), c("old", "young"))
  y <- group_analysis_probability(data$patient, data$summary)
  expect_equal(x$sex, y$sex[, c("female", "other", "male")])
  expect_equal(x$age, y$age[, c("old", "young")])
})

test_that("group_analysis_probability() rows follow the rows of patient", {
  data <- probability_small()
  order <- c(3, 6, 1, 5, 2, 4)
  x <- group_analysis_probability(data$patient[order, ], data$summary)
  y <- group_analysis_probability(data$patient, data$summary)
  expect_equal(x$age, y$age[order, ])
  expect_equal(x$sex, y$sex[order, ])
})

test_that("group_analysis_probability() matches a direct loop over the formula", {
  data <- probability_small()
  patient <- data$patient
  summary <- data$summary
  z <- patient$treatment
  t <- patient$time
  d <- patient$event
  m <- nrow(patient)
  x <- group_analysis_probability(patient, summary)
  for (variable in unique(summary$variable)) {
    rows <- summary$variable == variable
    n <- summary$patients[rows]
    beta <- log(summary$hazard_ratio[rows])
    gamma <- gamma_reference(summary$events[rows], n, beta, mean(z))
    Lambda_0 <- breslow_reference(z, t, d, gamma, beta, n)
    expected <- matrix(0, m, sum(rows))
    for (i in seq_len(m)) {
      eta <- gamma + beta * z[i]
      w <- log(n) + d[i] * eta - Lambda_0[i] * exp(eta)
      expected[i, ] <- exp(w) / sum(exp(w))
    }
    colnames(expected) <- summary$level[rows]
    expect_equal(x[[variable]], expected)
  }
})

test_that("group_analysis_probability() uses the event counts", {
  data <- probability_example()
  summary <- data$summary
  x <- group_analysis_probability(data$patient, summary)
  rows <- summary$variable == "node4"
  summary$events[rows] <- summary$events[rows] + c(50L, -50L)
  y <- group_analysis_probability(data$patient, summary)
  expect_false(isTRUE(all.equal(x$node4, y$node4)))
  expect_equal(x$age, y$age)
})

test_that("group_analysis_probability() allows zero event counts", {
  data <- probability_small()
  summary <- data$summary
  summary$events <- c(0L, 4L, 1L, 0L, 3L)
  x <- group_analysis_probability(data$patient, summary)
  expect_true(all(vapply(x, \(p) all(is.finite(p)), logical(1))))
})

test_that("estimates_root() solves the censoring equation", {
  grid <- expand.grid(
    q = c(1e-6, 1 / 1200, 0.01, 0.3, 0.7, 0.99, 1 - 1e-6),
    c = c(0.01, 0.05, 0.5, 1, 2, 20, 100),
    zbar = c(0.05, 0.5, 0.95)
  )
  u <- retrogroup:::estimates_root(grid$q, grid$c, grid$zbar)
  expect_true(all(is.finite(u) & u > 0))
  h <- 1 - (1 - grid$zbar) * exp(-u) - grid$zbar * exp(-grid$c * u)
  expect_equal(h, grid$q, tolerance = 1e-10)
  reference <- mapply(
    \(q, c, zbar) {
      f <- \(u) 1 - (1 - zbar) * exp(-u) - zbar * exp(-c * u) - q
      stats::uniroot(f, c(0, 1e4), tol = 1e-14)$root
    },
    grid$q,
    grid$c,
    grid$zbar
  )
  expect_equal(u, reference, tolerance = 1e-6)
})

test_that("estimates_root() is exact when the hazard ratio is 1", {
  q <- c(0.01, 0.4, 0.95)
  expect_equal(
    retrogroup:::estimates_root(q, c = rep(1, 3), zbar = 0.3),
    -log(1 - q)
  )
})

test_that("estimates_root() respects iterations and tolerance", {
  root <- retrogroup:::estimates_root
  expect_error(
    root(0.5, 2, 0.5, iterations = 1L, tolerance = 0),
    "did not converge",
    class = "retrogroup_error"
  )
  expect_error(
    root(0.5, 2, 0.5, iterations = 0L),
    "did not converge",
    class = "retrogroup_error"
  )
  expect_equal(
    root(0.5, 2, 0.5, tolerance = 1e-3),
    root(0.5, 2, 0.5),
    tolerance = 1e-6
  )
})

test_that("estimates_gamma() matches a two-step root finding reference", {
  e <- c(40, 70, 12.5, 30)
  n <- c(100, 120, 40, 90)
  beta <- log(c(0.7, 1.2, 0.5, 2))
  expect_equal(
    retrogroup:::estimates_gamma(e, n, beta, 0.45),
    gamma_reference(e, n, beta, 0.45),
    tolerance = 1e-8
  )
})

test_that("estimates_gamma() has the expected qualitative behavior", {
  gamma <- retrogroup:::estimates_gamma
  expect_identical(gamma(c(30, 50), c(100, 100), log(c(0.8, 1.1)), 0.5)[1], 0)
  expect_equal(gamma(c(30, 30), c(100, 100), log(c(0.8, 0.8)), 0.5), c(0, 0))
  expect_gt(gamma(c(30, 60), c(100, 100), log(c(0.8, 0.8)), 0.5)[2], 0)
  expect_lt(gamma(c(30, 10), c(100, 100), log(c(0.8, 0.8)), 0.5)[2], 0)
})

test_that("estimates_gamma() clamps the event counts", {
  gamma <- retrogroup:::estimates_gamma
  n <- c(10, 20, 20)
  beta <- log(c(0.8, 1.1, 0.9))
  expect_equal(
    gamma(c(0, 20, 50), n, beta, 0.5),
    gamma(c(0.5, 19.5, 19.5), n, beta, 0.5)
  )
  expect_true(all(is.finite(gamma(c(0, 0, 20), n, beta, 0.5))))
})

test_that("estimates_breslow() reduces to pooled Nelson-Aalen", {
  set.seed(0)
  n <- 200L
  z <- rep(0:1, length.out = n)
  t <- round(stats::rexp(n), 1)
  d <- stats::rbinom(n, 1, 0.7)
  out <- retrogroup:::estimates_breslow(
    z = z,
    t = t,
    d = d,
    gamma = c(0, 0),
    beta = c(0, 0),
    n = c(120, 80)
  )
  fit <- survival::survfit(survival::Surv(t, d) ~ 1, ctype = 1)
  step <- stats::stepfun(fit$time, c(0, fit$cumhaz))
  expect_equal(out, step(t))
})

test_that("estimates_breslow() matches a direct loop over the recursion", {
  set.seed(1)
  n <- 150L
  z <- stats::rbinom(n, 1, 0.5)
  t <- round(stats::rexp(n), 1)
  d <- stats::rbinom(n, 1, 0.6)
  gamma <- c(0, 0.7, -0.4)
  beta <- log(c(0.6, 1.3, 0.9))
  n_k <- c(50, 60, 40)
  expect_equal(
    retrogroup:::estimates_breslow(z, t, d, gamma, beta, n_k),
    breslow_reference(z, t, d, gamma, beta, n_k)
  )
})

test_that("group_analysis_probability() validates patient", {
  data <- probability_small()
  expect_error(
    group_analysis_probability(as.list(data$patient), data$summary),
    "data frame",
    class = "retrogroup_error"
  )
  expect_error(
    group_analysis_probability(
      data$patient[, c("time", "event")],
      data$summary
    ),
    "missing column",
    class = "retrogroup_error"
  )
  patient <- data$patient
  patient$treatment[1] <- 2L
  expect_error(
    group_analysis_probability(patient, data$summary),
    "only 0 and 1",
    class = "retrogroup_error"
  )
  patient <- data$patient
  patient$treatment <- 1L
  expect_error(
    group_analysis_probability(patient, data$summary),
    "patient is invalid",
    class = "retrogroup_error"
  )
  patient <- data$patient
  patient$time[1] <- -1
  expect_error(
    group_analysis_probability(patient, data$summary),
    "group_data_patient",
    class = "retrogroup_error"
  )
})

test_that("group_analysis_probability() validates summary", {
  data <- probability_small()
  expect_error(
    group_analysis_probability(data$patient, as.list(data$summary)),
    "data frame",
    class = "retrogroup_error"
  )
  for (column in c("events", "hazard_ratio")) {
    expect_error(
      group_analysis_probability(
        data$patient,
        data$summary[, setdiff(colnames(data$summary), column)]
      ),
      paste0("missing column.*\"", column, "\""),
      class = "retrogroup_error"
    )
  }
  summary <- data$summary
  summary$patients[1] <- 0L
  expect_error(
    group_analysis_probability(data$patient, summary),
    "summary is invalid",
    class = "retrogroup_error"
  )
})

test_that("group_analysis_probability() checks patient and summary together", {
  data <- probability_small()
  summary <- data$summary
  summary$patients <- c(3L, 4L, 2L, 2L, 3L)
  expect_error(
    group_analysis_probability(data$patient, summary),
    "must equal the number of rows of patient",
    class = "retrogroup_error"
  )
  expect_error(
    group_analysis_probability(data$patient, summary),
    "nrow\\(patient\\) = 6. Totals by subgroup variable: age = 7, sex = 7",
    class = "retrogroup_error"
  )
  summary <- data$summary
  summary$events <- c(2L, 3L, 1L, 2L, 2L)
  expect_error(
    group_analysis_probability(data$patient, summary),
    "must equal the number of events in patient",
    class = "retrogroup_error"
  )
  expect_error(
    group_analysis_probability(data$patient, summary),
    "sum\\(patient\\$event\\) = 4. Totals by subgroup variable: age = 5, sex = 5",
    class = "retrogroup_error"
  )
})

test_that("group_analysis_probability() rejects numerically zero probabilities", {
  data <- probability_small()
  summary <- data$summary
  summary$hazard_ratio[1] <- exp(50)
  expect_error(
    group_analysis_probability(data$patient, summary),
    "sqrt\\(.Machine\\$double.eps\\)",
    class = "retrogroup_error"
  )
})
