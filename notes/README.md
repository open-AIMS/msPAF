# Notes

Explanations of how msPAF behaves, written while reviewing or changing it. They are
source material for a future FAQ and vignettes, and are not part of the built package
(`notes/` is in `.Rbuildignore`).

Each topic has its own folder holding the explainer and the script that produced its
numbers. An entry records the package versions the numbers were computed with, because
behaviour may change after them.

| Topic | Folder | Date | Computed with | Possible use |
|---|---|---|---|---|
| Censored hazard concentrations from `bayesnec` fits (PR #30) | `censored-ecx/` | 2026-12-08 | PR #30 branch `7c6fc4a`; toxval 2.0.0 (`predev`, `2e4c057`); bayesnec 3.0.0 | FAQ on why a co-dependence curve ends early; vignette section on censoring |
| Intervals for the joint proportion affected (PR #43) | `uncertainty-intervals/` | 2026-12-18 | PR #43 branch `af5c5a8`; ssdtools 2.7.0; toxval 2.0.0 (`predev`, `9f7ec3a`); bayesnec 3.0.0 | FAQ on why two published intervals cannot be combined; vignette section on the interval of a free stressor |
| The co-dependence surface returned for three or more free stressors (PR #52) | `free-stressor-output/` | 2026-12-21 | `predev` `bbbb00e`; ssdtools 2.7.0; ssddata 2.0.0.9000; R 4.5.1 | FAQ on why a third free stressor cannot be plotted as a curve; vignette section on what to fix before plotting |
| Independent Action and concentration addition compared | `concentration-addition/` | 2026-12-21 | `feature/48-concentration-addition`; ssdtools 2.7.0; ssddata 2.0.0.9000; toxval 2.0.0.9000; R 4.5.1 | The mixture models vignette planned on #42; FAQ on which model applies and how far the two answers differ |
| Solving the joint proportion affected in every draw (#60) | `ca-joint-draws/` | 2026-12-23 | `feature/60-ca-hp-intervals`; ssdtools 2.7.0; ssddata 2.0.0.9000; toxval 2.0.0.9000; R 4.5.1 | FAQ on why a concentration addition interval takes longer than an Independent Action one; vignette section on reading the joint interval |

## censored-ecx

`explainer.html` is a self-contained page; open it in a browser. A copy is also published
as a private Claude artefact: <https://claude.ai/artifact/AVEBENDyf2WpeBQMkegqcz>.

It covers how toxval censors individual posterior draws, the share of censored draws at
which `hc_fun()` returns `Inf` for each limit, the path of an `Inf` through
`additive_predict()` and `additive_hc()`, the truncation of a co-dependence curve on
`manec_example`, and six consequences for fits censored at the top of the tested range.
Its last section lists changes proposed for PR #30.

`demo.R` reproduces every number in the page.

## uncertainty-intervals

`explainer.md` covers three choices made while intervals were added to the additive
functions. It gives the reason that combining each stressor's published interval limits
through Independent Action is not a confidence interval for the joint proportion at any
level, the reason that `additive_hc()` propagates the uncertainty of a stressor fixed
by concentration instead of holding it at its point estimate, including why the resulting
lower limit for a free stressor can be zero, and the reason that it computes intervals
only when every stressor but one is fixed, with the conditional interval to use instead.

`demo.R` reproduces every number in the page. It replaces the planning documents for
issue #16, which were removed once the work was done.

## free-stressor-output

`explainer.md` covers what `additive_hc()` returns where three or more stressors are free.
It gives the dimension of the set on which the target is met, the order in which the rows
are returned and the count of direction reversals that shows it is not a path, the kinds of
row a grid slice can return, the number of rows returned at each of four targets, and the
accuracy of the returned concentrations checked against Independent Action recomputed from
`ssdtools::ssd_hp()`. Its last section records why the row counts on issue #14 are no longer
reproduced: as many crossings are found as before, but #7 placed each interpolated point at
its crossing, where the `diff_error` filter no longer drops it.

`demo.R` reproduces every number in the page except those of that last section, which
`superseded_counts.R` reproduces by running the code the counts came from.

## concentration-addition

`explainer.md` compares the two mixture models on three photosystem II inhibiting
herbicide distributions. It gives the two definitions and the hazard concentrations the
toxic units are measured against, the two co-dependence curves at a target of 0.05 and the
factor by which they differ, the joint proportion affected at sixteen combinations of
concentrations under both models, the log-scale spread at which the two models cross and
why that rules out a test asserting a direction between them, the precision of the
interpolated root in `additive_predict()` against `stats::uniroot()`, the contribution
split, and what is returned for a third free stressor.

`demo.R` reproduces every number in the page.
