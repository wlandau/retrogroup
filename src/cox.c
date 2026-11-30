/*
 * Cox proportional hazards fit with one binary covariate and Efron's
 * method for ties (Efron 1977, JASA 72(359):557-565).
 *
 * Written in strict ISO C99 with no compiler extensions. The code also
 * compiles unchanged under C11, C17, and C23.
 *
 * Method. Patients are sorted by increasing time. At each distinct event
 * time j among the members of the subgroup level, let r0 and r1 be the
 * number of members at risk (time >= t_j) in the control and treatment
 * arms, and let d0 and d1 be the number of deaths in each arm at t_j.
 * With D = d0 + d1 and l = 0, ..., D - 1, Efron's approximation removes
 * the fraction f = l / D of the tied deaths from the risk set:
 *   a0 = r0 - f d0,  a1 = r1 - f d1,  p = a1 e^b / (a0 + a1 e^b).
 * The score of the log partial likelihood is U(b) = d1_total - sum(p) and
 * the information is I(b) = sum(p (1 - p)). U is decreasing.
 *
 * A finite maximum exists exactly when U(-Inf) > 0 > U(+Inf), where
 *   U(+Inf) = d1_total - #{(j, l) : r1 > 0},
 *   U(-Inf) = d1_total - #{(j, l) : r0 = 0},
 * because a1 > 0 exactly when r1 > 0 and a0 = 0 exactly when r0 = 0.
 * Otherwise the fit returns NA. If a finite maximum exists, Newton's method
 * from b = 0 finds the root of U, safeguarded by a bracket and bisection.
 */

#include <R.h>
#include <Rinternals.h>
#include <math.h>

#include "retrogroup.h"

#define COX_ITERATIONS 200
#define COX_TOLERANCE 1e-10

/* Score and information of the Efron log partial likelihood at b. */
static void cox_score(
  double b,
  const double *r0,
  const double *r1,
  const double *d0,
  const double *d1,
  R_xlen_t times,
  double treated,
  double *score,
  double *information
) {
  double c = exp(-b);
  double u = treated;
  double v = 0.0;
  for (R_xlen_t j = 0; j < times; ++j) {
    double deaths = d0[j] + d1[j];
    for (double l = 0.0; l < deaths; l += 1.0) {
      double f = l / deaths;
      double a0 = r0[j] - f * d0[j];
      double a1 = r1[j] - f * d1[j];
      /* a1 / (a0 e^-b + a1) cannot overflow. */
      double p = a1 / (a0 * c + a1);
      u -= p;
      v += p * (1.0 - p);
    }
  }
  *score = u;
  *information = v;
}

SEXP retrogroup_cox_fit(SEXP z, SEXP t, SEXP d, SEXP members) {
  if (TYPEOF(z) != REALSXP) {
    Rf_error("z must be a double vector.");
  }
  if (TYPEOF(t) != REALSXP) {
    Rf_error("t must be a double vector.");
  }
  if (TYPEOF(d) != INTSXP) {
    Rf_error("d must be an integer vector.");
  }
  if (TYPEOF(members) != LGLSXP) {
    Rf_error("members must be a logical vector.");
  }
  R_xlen_t n = XLENGTH(t);
  if (XLENGTH(z) != n || XLENGTH(d) != n || XLENGTH(members) != n) {
    Rf_error("z, t, d, and members must have the same length.");
  }
  const double *zz = REAL(z);
  const double *tt = REAL(t);
  const int *dd = INTEGER(d);
  const int *mm = LOGICAL(members);
  for (R_xlen_t i = 0; i < n; ++i) {
    if (!R_FINITE(tt[i])) {
      Rf_error("t must be finite.");
    }
    if (i > 0 && tt[i] < tt[i - 1]) {
      Rf_error("t must be sorted in increasing order.");
    }
    if (zz[i] != 0.0 && zz[i] != 1.0) {
      Rf_error("z must contain only 0 and 1.");
    }
    if (dd[i] != 0 && dd[i] != 1) {
      Rf_error("d must contain only 0 and 1.");
    }
    if (mm[i] == NA_LOGICAL) {
      Rf_error("members must not be missing.");
    }
  }
  /* Counts at each distinct event time, from the last time backward. */
  double *r0 = (double *) R_alloc((size_t) n + 1, sizeof(double));
  double *r1 = (double *) R_alloc((size_t) n + 1, sizeof(double));
  double *d0 = (double *) R_alloc((size_t) n + 1, sizeof(double));
  double *d1 = (double *) R_alloc((size_t) n + 1, sizeof(double));
  R_xlen_t times = 0;
  double at_risk_0 = 0.0;
  double at_risk_1 = 0.0;
  double treated = 0.0;
  double limit_upper = 0.0; /* #{(j, l) : r1 > 0} */
  double limit_lower = 0.0; /* #{(j, l) : r0 = 0} */
  R_xlen_t i = n - 1;
  while (i >= 0) {
    double time = tt[i];
    double deaths_0 = 0.0;
    double deaths_1 = 0.0;
    for (; i >= 0 && tt[i] == time; --i) {
      if (!mm[i]) {
        continue;
      }
      if (zz[i] == 1.0) {
        at_risk_1 += 1.0;
        deaths_1 += (double) dd[i];
      } else {
        at_risk_0 += 1.0;
        deaths_0 += (double) dd[i];
      }
    }
    double deaths = deaths_0 + deaths_1;
    if (deaths > 0.0) {
      r0[times] = at_risk_0;
      r1[times] = at_risk_1;
      d0[times] = deaths_0;
      d1[times] = deaths_1;
      ++times;
      treated += deaths_1;
      if (at_risk_1 > 0.0) {
        limit_upper += deaths;
      }
      if (at_risk_0 == 0.0) {
        limit_lower += deaths;
      }
    }
  }
  /* No finite maximum of the partial likelihood. */
  if (!(treated - limit_lower > 0.0 && treated - limit_upper < 0.0)) {
    return Rf_ScalarReal(NA_REAL);
  }
  /* Safeguarded Newton's method. lower < root < upper throughout. */
  double lower = R_NegInf;
  double upper = R_PosInf;
  double b = 0.0;
  for (int iteration = 0; iteration < COX_ITERATIONS; ++iteration) {
    double score;
    double information;
    cox_score(b, r0, r1, d0, d1, times, treated, &score, &information);
    if (score == 0.0) {
      return Rf_ScalarReal(b);
    }
    if (score > 0.0) {
      lower = b;
    } else {
      upper = b;
    }
    double next = b + score / information;
    if (!(next > lower && next < upper)) {
      if (R_FINITE(lower) && R_FINITE(upper)) {
        next = lower + 0.5 * (upper - lower);
      } else if (score > 0.0) {
        next = b + fmax(1.0, fabs(b));
      } else {
        next = b - fmax(1.0, fabs(b));
      }
    }
    if (fabs(next - b) <= COX_TOLERANCE * (1.0 + fabs(b))) {
      return Rf_ScalarReal(next);
    }
    b = next;
  }
  return Rf_ScalarReal(NA_REAL);
}
