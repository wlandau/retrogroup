# retrogroup

Patient-level survival outcomes for a whole clinical trial are
frequently available alongside published subgroup hazard ratios, while
the subgroup membership of each patient is not. `retrogroup`
reconstructs subgroup membership from these two sources of information.
A Bayesian survival model estimates the posterior probability that each
patient belongs to each subgroup level, and a sampling method uses these
probabilities to impute a subgroup level for each patient.

## Installation

To install the latest release version of `retrogroup`, open R and run:

``` r

install.packages("pak")
pak::pak("wlandau/retrogroup@*release")
```

To install the development version of `retrogroup`:

``` r

pak::pak("wlandau/retrogroup")
```

## Documentation

The [documentation website](https://wlandau.github.io/retrogroup/)
provides a [function
reference](https://wlandau.github.io/retrogroup/reference/index.html),
usage tutorial, and
[vignettes](https://wlandau.github.io/retrogroup/articles/index.html).
The vignettes explain the method and check its performance:

- Methods
  - [The motivating
    problem](https://wlandau.github.io/retrogroup/articles/framing.html)
  - [The model and
    posterior](https://wlandau.github.io/retrogroup/articles/model.html)
  - [Sampling
    subgroups](https://wlandau.github.io/retrogroup/articles/sampling.html)
  - [Optimizing subgroup
    levels](https://wlandau.github.io/retrogroup/articles/optimization.html)
- Verification
  - [Sampling
    benchmarks](https://wlandau.github.io/retrogroup/articles/benchmarks_sampling.html)
  - [Optimization
    benchmarks](https://wlandau.github.io/retrogroup/articles/benchmarks_optimization.html)
  - [Prognostic
    benchmarks](https://wlandau.github.io/retrogroup/articles/prognostic.html)
- Appendix
  - [Approximating event
    counts](https://wlandau.github.io/retrogroup/articles/events.html)
  - [Estimates of unknown model
    parameters](https://wlandau.github.io/retrogroup/articles/estimates.html)

## Usage

A typical workflow has four steps: gather the patient-level data and the
published subgroup statistics, convert them to the standard format of
`retrogroup`, sample subgroup membership for each patient, and
optionally optimize the sampled subgroups to match the assumed
statistics.

### Example data

The example below uses the `colon` dataset from the `survival` package,
which comes from the adjuvant colon cancer trial of levamisole plus
fluorouracil (Moertel et al., 1990).
[`group_example_patient()`](https://wlandau.github.io/retrogroup/reference/group_example_patient.md)
returns the patient-level survival data, with no subgroup information:

``` r

library(retrogroup)
group_example_patient()
#> # A tibble: 619 × 3
#>    arm      time event
#>    <chr>   <dbl> <int>
#>  1 Lev+5FU  1521     1
#>  2 Lev+5FU  3087     0
#>  3 Obs       963     1
#>  4 Lev+5FU   293     1
#>  5 Obs       659     1
#>  6 Lev+5FU  1767     1
#>  7 Obs      3192     0
#>  8 Lev+5FU  3308     0
#>  9 Lev+5FU  3309     0
#> 10 Obs      2085     1
#> # ℹ 609 more rows
```

[`group_example_summary()`](https://wlandau.github.io/retrogroup/reference/group_example_summary.md)
returns subgroup statistics like the ones a publication would report.
For each level of age, nodal status, and sex, it gives the number of
patients, the number of events, the hazard ratio of treatment versus
control, and the 95% confidence interval of the hazard ratio.

``` r

group_example_summary()
#> # A tibble: 6 × 7
#>   variable level      patients events hazard_ratio lower upper
#>   <chr>    <chr>         <int>  <int>        <dbl> <dbl> <dbl>
#> 1 age      under 60        280    129        0.844 0.596 1.20 
#> 2 age      60 or over      339    162        0.579 0.423 0.792
#> 3 node4    no              453    177        0.659 0.489 0.889
#> 4 node4    yes             166    114        0.732 0.505 1.06 
#> 5 sex      female          312    152        0.863 0.628 1.19 
#> 6 sex      male            307    139        0.519 0.365 0.737
```

### Pre-processing

[`group_data_patient()`](https://wlandau.github.io/retrogroup/reference/group_data_patient.md)
and
[`group_data_summary()`](https://wlandau.github.io/retrogroup/reference/group_data_summary.md)
check the input data for consistency and convert it to the standard
format the rest of the package expects. You supply the column names of
your own data and state which study arm is the treatment arm. In the
summary, the patient counts must add up to the number of patients in the
patient-level data for every subgroup variable.

``` r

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
```

### Event counts (optional)

Some publications report confidence intervals of the subgroup hazard
ratios, but not the subgroup event counts. In that case,
[`group_data_events()`](https://wlandau.github.io/retrogroup/reference/group_data_events.md)
can approximate the event counts from the confidence bounds. First, call
[`group_data_summary()`](https://wlandau.github.io/retrogroup/reference/group_data_summary.md)
with `events = NULL` to skip the event counts.

``` r

summary_no_events <- group_data_summary(
  group_example_summary(),
  variable = "variable",
  level = "level",
  patients = "patients",
  events = NULL,
  hazard_ratio = "hazard_ratio"
)
```

Then pass the lower and upper confidence bounds of each hazard ratio to
[`group_data_events()`](https://wlandau.github.io/retrogroup/reference/group_data_events.md).
It returns a new summary object with approximate event counts.

``` r

summary_approximate <- group_data_events(
  patient,
  summary_no_events,
  lower = group_example_summary()$lower,
  upper = group_example_summary()$upper
)
summary_approximate
#> # A tibble: 6 × 5
#>   variable level      patients events hazard_ratio
#>   <chr>    <chr>         <int>  <int>        <dbl>
#> 1 age      under 60        280    131        0.844
#> 2 age      60 or over      339    160        0.579
#> 3 node4    no              453    176        0.659
#> 4 node4    yes             166    115        0.732
#> 5 sex      female          312    159        0.863
#> 6 sex      male            307    132        0.519
```

The approximate event counts are close to the true counts in `summary`,
but they are not exact. Choosing event counts is a decision about the
reconstruction, so please disclose the counts used and how they were
chosen. See [Approximating event
counts](https://wlandau.github.io/retrogroup/articles/events.html) for
the method. The rest of this example uses `summary`, which has the true
event counts.

### Sampling

[`group_sample_unconstrained()`](https://wlandau.github.io/retrogroup/reference/group_sample_unconstrained.md)
estimates[^1] the posterior probability that each patient belongs to
each subgroup level, then samples a subgroup level independently for
each patient.
[`group_sample_constrained()`](https://wlandau.github.io/retrogroup/reference/group_sample_constrained.md)
is similar, but it ensures that the number of patients in each subgroup
level exactly matches `summary$patients`.

``` r

set.seed(0)
sample <- group_sample_constrained(patient, summary)
```

``` r

sample
#> # A tibble: 619 × 6
#>    treatment  time event age        node4 sex   
#>        <int> <dbl> <int> <fct>      <fct> <fct> 
#>  1         1  1521     1 60 or over no    male  
#>  2         1  3087     0 under 60   yes   female
#>  3         0   963     1 under 60   no    male  
#>  4         1   293     1 60 or over no    male  
#>  5         0   659     1 60 or over no    male  
#>  6         1  1767     1 under 60   no    male  
#>  7         0  3192     0 60 or over no    female
#>  8         1  3308     0 60 or over no    female
#>  9         1  3309     0 60 or over no    male  
#> 10         0  2085     1 60 or over no    female
#> # ℹ 609 more rows
```

Each sampled dataset is one random draw, so its subgroup hazard ratios
differ somewhat from the assumed ones. Across many draws, however, they
match the assumed hazard ratios on average. The [sampling
benchmarks](https://wlandau.github.io/retrogroup/articles/benchmarks_sampling.html)
show this for both the colon cancer example and simulated data.

The model includes a prognostic effect for each subgroup level,
estimated from the assumed event counts, but the sampled event counts
are not guaranteed to match `summary$events`.

### Optimization

Optimization refines a single sampled dataset so that its subgroup
hazard ratios match the assumed ones. Optimization proposes two kinds of
moves: a flip moves one patient to the subgroup level that best reduces
the discrepancy, and a swap exchanges the subgroup levels of two
patients.
[`group_optimize_unconstrained()`](https://wlandau.github.io/retrogroup/reference/group_optimize_unconstrained.md)
starts from the output of
[`group_sample_unconstrained()`](https://wlandau.github.io/retrogroup/reference/group_sample_unconstrained.md)
and mixes flips and swaps.
[`group_optimize_constrained()`](https://wlandau.github.io/retrogroup/reference/group_optimize_constrained.md)
starts from the output of
[`group_sample_constrained()`](https://wlandau.github.io/retrogroup/reference/group_sample_constrained.md)
and uses only swaps, so the number of patients in each subgroup level
never changes. Both optimizers target hazard ratios only, so the event
counts are not guaranteed to match `summary$events`.

``` r

set.seed(0)
optimized <- group_optimize_constrained(sample, summary)
```

[`group_analysis_summary()`](https://wlandau.github.io/retrogroup/reference/group_analysis_summary.md)
computes the subgroup statistics of a patient-level dataset.

``` r

group_analysis_summary(optimized)
#> # A tibble: 6 × 5
#>   variable level      patients events hazard_ratio
#>   <chr>    <chr>         <int>  <int>        <dbl>
#> 1 age      under 60        280    125        0.845
#> 2 age      60 or over      339    166        0.579
#> 3 node4    no              453    174        0.660
#> 4 node4    yes             166    117        0.732
#> 5 sex      female          312    157        0.863
#> 6 sex      male            307    134        0.520
```

The optimized dataset matches the assumed patient counts and hazard
ratios in `summary`.

``` r

summary
#> # A tibble: 6 × 5
#>   variable level      patients events hazard_ratio
#>   <chr>    <chr>         <int>  <int>        <dbl>
#> 1 age      under 60        280    129        0.844
#> 2 age      60 or over      339    162        0.579
#> 3 node4    no              453    177        0.659
#> 4 node4    yes             166    114        0.732
#> 5 sex      female          312    152        0.863
#> 6 sex      male            307    139        0.519
```

Optimization targets the hazard ratios of treatment versus control only.
It does not reproduce the timing of events within the subgroup levels of
the original data. We make no claims about the prognostic information of
optimized subgroups, but the [prognostic
benchmarks](https://wlandau.github.io/retrogroup/articles/prognostic.html)
examine it empirically. A reconstructed dataset is not the original
data, and the statistician who uses it in an analysis, for example for
covariate adjustment, is responsible for the consequences.

See [Optimizing subgroup
levels](https://wlandau.github.io/retrogroup/articles/optimization.html)
for the method and the [optimization
benchmarks](https://wlandau.github.io/retrogroup/articles/benchmarks_optimization.html)
for its performance.

## Code of conduct

Please note that this package is released with a [Contributor Code of
Conduct](https://wlandau.github.io/retrogroup/CODE_OF_CONDUCT.md).

## AI usage

This package was designed and implemented with the help of generative
AI. The human author used Claude Fable 5.2 to search for the statistical
resources that serve as the foundation of the methodology (including but
not limited to Rodríguez (2010), Lin (2007), and Klein and Moeschberger
(2003)) and discuss their contents. Then, the human author wrote almost
all the primary methodology vignettes from scratch, with only a light
touch of GitHub Copilot (powered by Claude Sonnet 5) just to catch
spelling and notation errors:

- [The motivating
  problem](https://wlandau.github.io/retrogroup/articles/framing.html)
- [The model and
  posterior](https://wlandau.github.io/retrogroup/articles/model.html)
- [Sampling
  subgroups](https://wlandau.github.io/retrogroup/articles/sampling.html)
- [Approximating event
  counts](https://wlandau.github.io/retrogroup/articles/events.html)
- [Estimates of unknown model
  parameters](https://wlandau.github.io/retrogroup/articles/estimates.html)

The remaining vignettes were drafted by Claude Fable 5.2 and Claude Opus
5.5, then carefully reviewed by the human author for correctness and
consistency:

- [The usage guide](https://wlandau.github.io/retrogroup/#usage)
- [Optimizing subgroup
  levels](https://wlandau.github.io/retrogroup/articles/optimization.html)
- [Sampling
  benchmarks](https://wlandau.github.io/retrogroup/articles/benchmarks_sampling.html)
- [Optimization
  benchmarks](https://wlandau.github.io/retrogroup/articles/benchmarks_optimization.html)
- [Prognostic
  benchmarks](https://wlandau.github.io/retrogroup/articles/prognostic.html)

The vignettes dictate every part of the method from a combination of
first principles and explicitly cited sources. Together, they form a
complete specification of all the methods and algorithms implemented in
the package, with the exception of `retrogroup:::analysis_fit()`, which
is already specified by Efron (1977) and tested extensively in
`tests/testthat/test-analysis_fit.R` against
`survival::coxph(ties = "efron")`, tests thoroughly reviewed by the
human author. Using the vignettes and Efron (1977) as guides, Claude
Opus 5.5 with Claude Code version 2.1.326 implemented the remaining
functions, function documentation pages, and tests of the package, which
were then carefully reviewed by the human author for correctness and
consistency. The human author takes full responsibility for the
correctness and consistency of the statistical methodology and its
implementation.

## Citation

``` r

citation("targets")
```

## References

Efron, Bradley. 1977. “The Efficiency of Cox’s Likelihood Function for
Censored Data.” *Journal of the American Statistical Association* 72
(359): 557–65. <https://doi.org/10.1080/01621459.1977.10480613>.

Klein, John P., and Melvin L. Moeschberger. 2003. *Survival Analysis:
Techniques for Censored and Truncated Data*. 2nd ed. Statistics for
Biology and Health. Springer. <https://doi.org/10.1007/b97377>.

Lin, D. Y. 2007. “On the Breslow Estimator.” *Lifetime Data Analysis* 13
(4): 471–80. <https://doi.org/10.1007/s10985-007-9048-y>.

Rodríguez, Germán. 2010. *Parametric Survival Models*.
<https://grodri.github.io/survival/ParametricSurvival.pdf>.

[^1]: via
    [`group_analysis_probability()`](https://wlandau.github.io/retrogroup/reference/group_analysis_probability.md)
