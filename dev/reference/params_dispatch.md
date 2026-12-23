# Parameter Descriptions for the msPAF Dispatch Layer

Descriptions of the arguments of
[`hp_fun()`](https://open-aims.github.io/msPAF/dev/reference/hp_fun.md),
[`hc_fun()`](https://open-aims.github.io/msPAF/dev/reference/hc_fun.md)
and
[`predict_fun()`](https://open-aims.github.io/msPAF/dev/reference/predict_fun.md),
which take one fitted model rather than the named list the additive
functions take.

## Arguments

- x:

  A single fitted model: an SSD of class "fitdists" as fitted by
  [`ssdtools::ssd_fit_dists()`](https://bcgov.github.io/ssdtools/reference/ssd_fit_dists.html),
  or a concentration-response fit of class "bnecfit" as fitted by
  [`bayesnec::bnec()`](https://open-aims.github.io/bayesnec/reference/bnec.html),
  "drc" as fitted by
  [`drc::drm()`](https://rdrr.io/pkg/drc/man/drm.html), "glm" as fitted
  by [`stats::glm()`](https://rdrr.io/r/stats/glm.html), or "brmsfit" as
  fitted by
  [`brms::brm()`](https://paulbuerkner.com/brms/reference/brm.html).
