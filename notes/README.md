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
