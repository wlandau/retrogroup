#' @title Approximate subgroup event counts
#' @export
#' @family data
#' @description Approximate the number of events in each subgroup level
#'   from the confidence intervals of the assumed hazard ratios, for
#'   publications that do not report subgroup event counts.
#' @details `group_data_events()` implements
#'   `vignette("events", package = "retrogroup")`, separately for each
#'   subgroup level. Assuming the confidence interval of each hazard
#'   ratio is a Wald interval that is symmetric on the log scale, and using
#'   the variance approximation of Schoenfeld (1983) as in Parmar et al.
#'   (1998), the approximate
#'   number of events in subgroup level \eqn{k} is
#'   \deqn{\hat{e}_k = \frac{1}{\bar{z} (1 - \bar{z})}
#'   \frac{c^2}{(\log(b_k) - \beta_k)^2}}
#'   where \eqn{\exp(\beta_k)} is `summary$hazard_ratio`, \eqn{b_k} is
#'   `bound`, \eqn{c} is the \eqn{1 - \alpha / 2} quantile of the standard
#'   normal distribution for `confidence` \eqn{= 1 - \alpha}, and
#'   \eqn{\bar{z}} is the proportion of patients in `patient` randomized to
#'   treatment.
#'
#'   `group_data_events()` returns these approximate event counts as is.
#'   They are generally not whole numbers, they do not necessarily add up
#'   to the total number of events in `patient`, and they may exceed the
#'   number of patients of the level. This may be sufficient for
#'   estimating prognostic effects, as in
#'   `vignette("estimates", package = "retrogroup")`, but the final choice
#'   is your responsibility. Please disclose the event counts used and how
#'   they were chosen wherever the reconstructed data or downstream results
#'   are reported.
#'
#'   `summary` must satisfy the requirements of
#'   [group_analysis_probability()], except that its event counts are
#'   ignored. Usually `summary` is the output of [group_data_summary()]
#'   with `events = NULL`.
#' @return A tibble with the same rows and columns as the output of
#'   [group_data_summary()], in the same order as `summary`. The `events`
#'   column has the approximate event counts \eqn{\hat{e}_k}, without rounding.
#'   All other columns are the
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
#' @param bound Numeric vector with one element per row of `summary`: the
#'   lower or upper bound \eqn{b_k} of the two-sided confidence interval of
#'   the hazard ratio of each subgroup level, on the natural scale (not
#'   the log scale). The lower and upper bounds give the same result, so
#'   each element may be either one. Every element must be finite,
#'   strictly positive, and different from the hazard ratio of its level.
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
#'   group_data_events(patient, summary, bound = data$upper)
#'   data[, c("variable", "level", "events")]
group_data_events <- function(patient, summary, bound, confidence = 0.95) {
  assert_probability_patient(patient)
  assert_probability_summary(summary, events = FALSE)
  assert_probability_joint(patient, summary)
  assert_data_events(summary, bound, confidence)
  events <- events_approximate(
    hazard_ratio = summary$hazard_ratio,
    bound = bound,
    proportion = mean(patient$treatment),
    confidence = confidence
  )
  tibble::tibble(
    variable = as.character(summary$variable),
    level = as.character(summary$level),
    patients = as.integer(summary$patients),
    events = events,
    hazard_ratio = as.numeric(summary$hazard_ratio)
  )
}

#' @title Approximate event counts
#' @noRd
#' @return Numeric vector with one element per subgroup level: the
#'   approximate number of events \eqn{\hat{e}_k} from the Schoenfeld
#'   variance approximation.
#' @param hazard_ratio Numeric vector, assumed hazard ratio of each level.
#' @param bound Numeric vector, lower or upper confidence bound of the
#'   hazard ratio of each level.
#' @param proportion Number, the proportion \eqn{\bar{z}} of patients
#'   randomized to treatment.
#' @param confidence Number, the confidence level of the intervals.
#' @examples
#'   events_approximate(
#'     hazard_ratio = c(0.8, 1.2),
#'     bound = c(1.1, 1.6),
#'     proportion = 0.5,
#'     confidence = 0.95
#'   )
events_approximate <- function(hazard_ratio, bound, proportion, confidence) {
  c <- stats::qnorm(1 - (1 - confidence) / 2)
  c^2 / (proportion * (1 - proportion) * (log(bound) - log(hazard_ratio))^2)
}

#' @title Validate the arguments of `group_data_events()`
#' @noRd
#' @return `NULL` (invisibly). Throws an error if `bound` or `confidence`
#'   is invalid.
#' @inheritParams group_data_events
#' @examples
#'   data <- group_example_summary()
#'   assert_data_events(data, data$upper, 0.95)
#'   try(assert_data_events(data, data$hazard_ratio, 0.95))
assert_data_events <- function(summary, bound, confidence) {
  if (!is.numeric(bound) || length(bound) != nrow(summary)) {
    throw_error(
      c(
        "bound must be a numeric vector with one element per row of summary.",
        x = paste0(
          "length(bound) = ",
          length(bound),
          " and nrow(summary) = ",
          nrow(summary),
          "."
        )
      )
    )
  }
  if (anyNA(bound) || !all(is.finite(bound))) {
    throw_error("bound must be finite with no missing values.")
  }
  if (any(bound <= 0)) {
    throw_error(
      c(
        "bound must be strictly positive.",
        i = paste(
          "Confidence bounds must be on the natural scale of the hazard",
          "ratio, not the log scale."
        )
      )
    )
  }
  same <- bound == summary$hazard_ratio
  if (any(same)) {
    throw_error(
      c(
        paste(
          "Each element of bound must differ from the hazard ratio of",
          "its subgroup level. Otherwise, the approximate number of",
          "events is infinite."
        ),
        x = paste0(
          "Subgroup level(s) with bound equal to the hazard ratio: ",
          paste0(
            summary$variable[same],
            " = \"",
            summary$level[same],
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
