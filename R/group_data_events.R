#' @title Approximate subgroup event counts
#' @export
#' @family data
#' @description Approximate the number of events in each subgroup level
#'   from the confidence intervals of the hazard ratios, for
#'   publications that do not report subgroup event counts.
#' @details `group_data_events()` implements
#'   `vignette("events", package = "retrogroup")`, separately for each
#'   subgroup variable. It assumes the confidence interval of each hazard
#'   ratio is a Wald interval computed on the log scale, so the interval
#'   of the log hazard ratio \eqn{\beta_k} is symmetric about
#'   \eqn{\beta_k} with half-width \eqn{c \sigma_k}. Equating
#'   \eqn{\sigma_k^2} with the variance approximation of Schoenfeld (1983),
#'   as in Parmar et al. (1998), the approximate number of events in
#'   subgroup level \eqn{k} is
#'   \deqn{\hat{e}_k = \frac{1}{\bar{z} (1 - \bar{z})}
#'   \frac{4 c^2}{(\log(b_k^+) - \log(b_k^-))^2}}
#'   where \eqn{b_k^-} is `lower`, \eqn{b_k^+} is `upper`, \eqn{c} is the
#'   \eqn{1 - \alpha / 2} quantile of the standard normal distribution for
#'   `confidence` \eqn{= 1 - \alpha}, and \eqn{\bar{z}} is the proportion
#'   of patients in `patient` randomized to treatment. Using \eqn{\bar{z}}
#'   for every level assumes the treatment allocation within each level
#'   matches the overall allocation, which randomization supports.
#'   The approximation does not use the hazard ratios in `summary`.
#'
#'   The approximate counts do not necessarily add up to the total number
#'   of events in `patient`, and they may exceed the number of patients
#'   of the level. So `group_data_events()` rounds each
#'   \eqn{\hat{e}_k} to the nearest integer and clamps it to between 0
#'   and \eqn{n_k}. Then it makes passes over the levels in the order of
#'   `summary`, adding 1 to (or subtracting 1 from) each level that has
#'   room, until the counts of each subgroup variable add up to the total
#'   number of events in `patient`. The result satisfies all the
#'   requirements on event counts of [group_data_summary()].
#'
#'   This is only one of many possible ways to choose event counts. The
#'   choice is a decision about the reconstruction, and it is your
#'   responsibility. Please disclose the event counts used and how they
#'   were chosen wherever the reconstructed data or downstream results are
#'   reported.
#'
#'   `summary` must satisfy the requirements of
#'   [group_analysis_probability()], except that its event counts are
#'   ignored. Usually `summary` is the output of [group_data_summary()]
#'   with `events = NULL`.
#' @return A tibble with the same rows and columns as the output of
#'   [group_data_summary()], in the same order as `summary`. The `events`
#'   column has the reconciled event counts. All other columns are the
#'   same as in `summary`.
#' @references
#'   Parmar MKB, Torri V, Stewart L (1998). Extracting summary statistics
#'   to perform meta-analyses of the published literature for survival
#'   endpoints. Statistics in Medicine, 17(24), 2815-2834.
#'   \doi{10.1002/(SICI)1097-0258(19981230)17:24<2815::AID-SIM110>3.0.CO;2-8}
#'
#'   Schoenfeld DA (1983). Sample-size formula for the
#'   proportional-hazards regression model. Biometrics, 39(2), 499-503.
#'   \doi{10.2307/2531021}
#' @inheritParams group_analysis_probability
#' @param summary Summary subgroup statistics, the output of
#'   [group_data_summary()], usually with `events = NULL`. The event counts
#'   in `summary`, if any, are ignored.
#' @param lower Numeric vector with one element per row of `summary`: the
#'   lower bound \eqn{b_k^-} of the two-sided confidence interval of the
#'   hazard ratio of each subgroup level, on the natural scale (not the log
#'   scale). Every element must be finite and strictly positive.
#' @param upper Numeric vector with one element per row of `summary`: the
#'   upper bound \eqn{b_k^+} of the two-sided confidence interval of the
#'   hazard ratio of each subgroup level, on the natural scale (not the log
#'   scale). Every element must be finite, strictly positive, and strictly
#'   greater than the corresponding element of `lower`.
#' @param confidence Number strictly between 0 and 1, the confidence level
#'   \eqn{1 - \alpha} of the confidence intervals.
#' @examples
#'   patient <- group_data_patient(
#'     group_example_patient(),
#'     arm = "arm",
#'     treatment = "Lev+5FU",
#'     time = "time",
#'     event = "event"
#'   )
#'   data <- group_example_summary()
#'   summary <- group_data_summary(
#'     data,
#'     variable = "variable",
#'     level = "level",
#'     patients = "patients",
#'     events = NULL,
#'     hazard_ratio = "hazard_ratio"
#'   )
#'   summary
#'   group_data_events(
#'     patient,
#'     summary,
#'     lower = data$lower,
#'     upper = data$upper
#'   )
#'   data[, c("variable", "level", "events")]
group_data_events <- function(
  patient,
  summary,
  lower,
  upper,
  confidence = 0.95
) {
  assert_probability_patient(patient)
  assert_probability_summary(summary, events = FALSE)
  assert_probability_joint(patient, summary, events = FALSE)
  assert_data_events(summary, lower, upper, confidence)
  estimate <- events_approximate(
    lower = lower,
    upper = upper,
    proportion = mean(patient$treatment),
    confidence = confidence
  )
  events <- integer(nrow(summary))
  total <- sum(patient$event)
  for (variable in unique(summary$variable)) {
    rows <- summary$variable == variable
    events[rows] <- events_adjust(
      estimate = estimate[rows],
      n = summary$patients[rows],
      total = total,
      variable = variable
    )
  }
  tibble::tibble(
    variable = as.character(summary$variable),
    level = as.character(summary$level),
    patients = as.integer(summary$patients),
    events = events,
    hazard_ratio = as.numeric(summary$hazard_ratio)
  )
}

#' @title Approximate event counts before adjustment
#' @noRd
#' @return Numeric vector with one element per subgroup level: the
#'   approximate number of events \eqn{\hat{e}_k} from the Schoenfeld
#'   variance approximation, before rounding and adjustment.
#' @param lower Numeric vector, lower confidence bound of the hazard ratio
#'   of each level.
#' @param upper Numeric vector, upper confidence bound of the hazard ratio
#'   of each level.
#' @param proportion Number, the proportion \eqn{\bar{z}} of patients
#'   randomized to treatment.
#' @param confidence Number, the confidence level of the intervals.
#' @examples
#'   events_approximate(
#'     lower = c(0.6, 0.9),
#'     upper = c(1.1, 1.6),
#'     proportion = 0.5,
#'     confidence = 0.95
#'   )
events_approximate <- function(lower, upper, proportion, confidence) {
  c <- stats::qnorm(1 - (1 - confidence) / 2)
  4 * c^2 / (proportion * (1 - proportion) * (log(upper) - log(lower))^2)
}

#' @title Reconcile approximate event counts
#' @noRd
#' @return Integer vector with one element per level of one subgroup
#'   variable: the event counts, with sum `total` and each element between
#'   0 and the corresponding element of `n`.
#' @details Rounds `estimate` to integers, clamps each element to
#'   between 0 and `n`, then makes passes over the levels in order. Each
#'   pass adds 1 to (or subtracts 1 from) each level with room, in order,
#'   until the sum equals `total`.
#' @param estimate Numeric vector, approximate event count of each level.
#' @param n Integer vector, number of patients of each level.
#' @param total Non-negative integer, the total number of events.
#' @param variable Character string, name of the subgroup variable for
#'   error messages.
#' @examples
#'   events_adjust(c(10.4, 3.6, 0.2), n = c(20L, 4L, 6L), total = 12L)
#'   events_adjust(c(10.4, 3.6, 0.2), n = c(20L, 4L, 6L), total = 20L)
events_adjust <- function(estimate, n, total, variable = "variable") {
  n <- as.integer(n)
  if (total < 0L || total > sum(n)) {
    throw_error(
      c(
        paste(
          "The total number of events must be non-negative and at most",
          "the number of patients of each subgroup variable."
        ),
        x = paste0(
          "Subgroup variable \"",
          variable,
          "\" has ",
          sum(n),
          " patients, but there are ",
          total,
          " events."
        )
      )
    )
  }
  events <- as.integer(pmin(pmax(round(estimate), 0), n))
  difference <- total - sum(events)
  while (difference != 0L) {
    open <- if (difference > 0L) {
      which(events < n)
    } else {
      which(events > 0L)
    }
    change <- open[seq_len(min(abs(difference), length(open)))]
    events[change] <- events[change] + as.integer(sign(difference))
    difference <- total - sum(events)
  }
  events
}

#' @title Validate the arguments of `group_data_events()`
#' @noRd
#' @return `NULL` (invisibly). Throws an error if `lower`, `upper`, or
#'   `confidence` is invalid.
#' @inheritParams group_data_events
#' @examples
#'   data <- group_example_summary()
#'   assert_data_events(data, data$lower, data$upper, 0.95)
#'   try(assert_data_events(data, data$upper, data$lower, 0.95))
assert_data_events <- function(summary, lower, upper, confidence) {
  assert_data_events_bound(summary, lower, "lower")
  assert_data_events_bound(summary, upper, "upper")
  invalid <- lower >= upper
  if (any(invalid)) {
    throw_error(
      c(
        paste(
          "Each element of lower must be strictly less than the",
          "corresponding element of upper. Otherwise, the approximate",
          "number of events is infinite or undefined."
        ),
        x = paste0(
          "Subgroup level(s) with lower >= upper: ",
          paste0(
            summary$variable[invalid],
            " = \"",
            summary$level[invalid],
            "\"",
            collapse = ", "
          ),
          "."
        )
      )
    )
  }
  if (
    !is.numeric(confidence) ||
      length(confidence) != 1L ||
      is.na(confidence) ||
      confidence <= 0 ||
      confidence >= 1
  ) {
    throw_error("confidence must be a single number strictly between 0 and 1.")
  }
  invisible()
}

#' @title Validate one confidence bound argument of `group_data_events()`
#' @noRd
#' @return `NULL` (invisibly). Throws an error if `bound` is invalid.
#' @inheritParams group_data_events
#' @param bound Numeric vector, `lower` or `upper`.
#' @param name Character string, name of the argument for error messages.
#' @examples
#'   data <- group_example_summary()
#'   assert_data_events_bound(data, data$lower, "lower")
#'   try(assert_data_events_bound(data, -data$lower, "lower"))
assert_data_events_bound <- function(summary, bound, name) {
  if (!is.numeric(bound) || length(bound) != nrow(summary)) {
    throw_error(
      c(
        paste(
          name,
          "must be a numeric vector with one element per row of summary."
        ),
        x = paste0(
          "length(",
          name,
          ") = ",
          length(bound),
          " and nrow(summary) = ",
          nrow(summary),
          "."
        )
      )
    )
  }
  if (anyNA(bound) || !all(is.finite(bound))) {
    throw_error(paste(name, "must be finite with no missing values."))
  }
  if (any(bound <= 0)) {
    throw_error(
      c(
        paste(name, "must be strictly positive."),
        i = paste(
          "Confidence bounds must be on the natural scale of the hazard",
          "ratio, not the log scale."
        )
      )
    )
  }
  invisible()
}
