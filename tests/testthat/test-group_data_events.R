events_example <- function() {
  patient <- group_data_patient(
    group_example_patient(),
    arm = "arm",
    treatment = "Lev+5FU",
    time = "time",
    event = "event"
  )
  data <- group_example_summary()
  summary <- group_data_summary(
    data,
    variable = "variable",
    level = "level",
    patients = "patients",
    events = NULL,
    hazard_ratio = "hazard_ratio"
  )
  list(patient = patient, data = data, summary = summary)
}

test_that("events_approximate() matches the formula", {
  hazard_ratio <- c(0.8, 1.2, 0.5)
  bound <- c(1.1, 1.6, 0.3)
  proportion <- 0.4
  c <- qnorm(0.975)
  expected <- c^2 /
    (proportion * (1 - proportion) * (log(bound) - log(hazard_ratio))^2)
  expect_equal(
    retrogroup:::events_approximate(hazard_ratio, bound, proportion, 0.95),
    expected
  )
  expect_equal(
    retrogroup:::events_approximate(1, exp(c / 10), 0.5, 0.95),
    400
  )
})

test_that("events_approximate() gives the same result for either bound", {
  hazard_ratio <- c(0.8, 1.2)
  width <- c(0.3, 0.1)
  lower <- exp(log(hazard_ratio) - width)
  upper <- exp(log(hazard_ratio) + width)
  expect_equal(
    retrogroup:::events_approximate(hazard_ratio, lower, 0.5, 0.95),
    retrogroup:::events_approximate(hazard_ratio, upper, 0.5, 0.95)
  )
})

test_that("events_approximate() scales with the squared normal quantile", {
  ratio <- retrogroup:::events_approximate(0.8, 1.1, 0.5, 0.9) /
    retrogroup:::events_approximate(0.8, 1.1, 0.5, 0.95)
  expect_equal(ratio, (qnorm(0.95) / qnorm(0.975))^2)
})

test_that("events_approximate() is close to the true counts of the example", {
  data <- events_example()
  estimate <- retrogroup:::events_approximate(
    data$data$hazard_ratio,
    data$data$upper,
    mean(data$patient$treatment),
    0.95
  )
  expect_true(all(abs(estimate - data$data$events) / data$data$events < 0.1))
})

test_that("group_data_events() returns the structure of group_data_summary()", {
  data <- events_example()
  out <- group_data_events(data$patient, data$summary, data$data$upper)
  expect_s3_class(out, "tbl_df")
  expect_identical(
    colnames(out),
    c("variable", "level", "patients", "events", "hazard_ratio")
  )
  expect_type(out$events, "double")
  expect_identical(out[, -4L], data$summary[, -4L])
  expect_identical(
    group_data_summary(
      out,
      variable = "variable",
      level = "level",
      patients = "patients",
      events = "events",
      hazard_ratio = "hazard_ratio"
    ),
    out
  )
  expect_no_error(retrogroup:::assert_probability_summary(out))
  expect_no_error(retrogroup:::assert_probability_joint(data$patient, out))
  set.seed(0)
  sample <- group_sample_constrained(data$patient, out)
  expect_equal(
    as.integer(table(sample$age)),
    out$patients[out$variable == "age"]
  )
})

test_that("group_data_events() returns the approximations as is", {
  data <- events_example()
  out <- group_data_events(data$patient, data$summary, data$data$lower)
  expect_identical(
    out$events,
    retrogroup:::events_approximate(
      hazard_ratio = data$summary$hazard_ratio,
      bound = data$data$lower,
      proportion = mean(data$patient$treatment),
      confidence = 0.95
    )
  )
  expect_true(all(abs(out$events - data$data$events) / data$data$events < 0.1))
})

test_that("group_data_events() is deterministic and uses either bound", {
  data <- events_example()
  upper <- group_data_events(data$patient, data$summary, data$data$upper)
  expect_identical(
    group_data_events(data$patient, data$summary, data$data$upper),
    upper
  )
  even <- seq_len(nrow(data$data)) %% 2L == 0L
  mixed <- ifelse(even, data$data$lower, data$data$upper)
  expect_equal(
    group_data_events(data$patient, data$summary, mixed),
    upper
  )
})

test_that("group_data_events() honors confidence", {
  data <- events_example()
  bound <- data$data$upper
  expect_false(identical(
    group_data_events(data$patient, data$summary, bound, confidence = 0.95),
    group_data_events(data$patient, data$summary, bound, confidence = 0.9)
  ))
})

test_that("group_data_events() ignores the events in summary", {
  data <- events_example()
  expected <- group_data_events(data$patient, data$summary, data$data$upper)
  valid <- group_data_summary(
    data$data,
    variable = "variable",
    level = "level",
    patients = "patients",
    events = "events",
    hazard_ratio = "hazard_ratio"
  )
  expect_identical(
    group_data_events(data$patient, valid, data$data$upper),
    expected
  )
  invalid <- data$summary
  invalid$events <- c(0L, 1000L, 3L, -1L, 2.5, NA)
  expect_identical(
    group_data_events(data$patient, invalid, data$data$upper),
    expected
  )
  missing <- data$summary[, setdiff(colnames(data$summary), "events")]
  expect_identical(
    group_data_events(data$patient, missing, data$data$upper),
    expected
  )
})

test_that("group_data_events() validates bound", {
  data <- events_example()
  bound <- data$data$upper
  for (bad in list(bound[-1L], as.character(bound), NULL)) {
    expect_error(
      group_data_events(data$patient, data$summary, bad),
      "one element per row of summary",
      class = "retrogroup_error"
    )
  }
  for (value in c(NA, Inf)) {
    bad <- bound
    bad[2L] <- value
    expect_error(
      group_data_events(data$patient, data$summary, bad),
      "finite",
      class = "retrogroup_error"
    )
  }
  for (value in c(0, -0.5)) {
    bad <- bound
    bad[2L] <- value
    expect_error(
      group_data_events(data$patient, data$summary, bad),
      "strictly positive",
      class = "retrogroup_error"
    )
  }
  bad <- bound
  bad[c(2L, 5L)] <- data$summary$hazard_ratio[c(2L, 5L)]
  expect_error(
    group_data_events(data$patient, data$summary, bad),
    "age = \"60 or over\", sex = \"female\"",
    class = "retrogroup_error"
  )
})

test_that("group_data_events() validates confidence", {
  data <- events_example()
  for (confidence in list(0, 1, -0.5, 1.5, NA_real_, c(0.9, 0.95), "0.95")) {
    expect_error(
      group_data_events(
        data$patient,
        data$summary,
        data$data$upper,
        confidence = confidence
      ),
      "confidence",
      class = "retrogroup_error"
    )
  }
})

test_that("group_data_events() validates patient and summary", {
  data <- events_example()
  expect_error(
    group_data_events(group_example_patient(), data$summary, data$data$upper),
    class = "retrogroup_error"
  )
  expect_error(
    group_data_events(data$patient[-1L, ], data$summary, data$data$upper),
    "must equal the number of rows of patient",
    class = "retrogroup_error"
  )
  bad <- data$summary
  bad$hazard_ratio[1L] <- -1
  expect_error(
    group_data_events(data$patient, bad, data$data$upper),
    "summary is invalid",
    class = "retrogroup_error"
  )
  expect_error(
    group_data_events(data$patient, as.list(data$summary), data$data$upper),
    "data frame",
    class = "retrogroup_error"
  )
})

test_that("downstream functions reject a summary without events", {
  data <- events_example()
  expect_error(
    group_sample_constrained(data$patient, data$summary),
    "summary is invalid",
    class = "retrogroup_error"
  )
  expect_error(
    group_analysis_probability(data$patient, data$summary),
    "summary is invalid",
    class = "retrogroup_error"
  )
})
