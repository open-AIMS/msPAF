# Hazard concentrations over a grid of proportions affected

Hazard concentrations over a grid of proportions affected

## Usage

``` r
predict_fun(x, proportion, ...)
```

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

- proportion:

  A numeric vector of proportion values to estimate hazard
  concentrations for. These are proportion of the community in the case
  of a fitted ssd, or effect proportions relative to the control in the
  case of a concentration-response fitted model.

- ...:

  Additional arguments passed through to the underlying method,
  ultimately to
  [`ssdtools::ssd_hc()`](https://bcgov.github.io/ssdtools/reference/ssd_hc.html),
  [`ssdtools::ssd_hp()`](https://bcgov.github.io/ssdtools/reference/ssd_hp.html),
  [`toxval::ecx()`](https://open-aims.github.io/toxval/reference/ecx.html)
  or
  [`toxval::effect_at()`](https://open-aims.github.io/toxval/reference/effect_at.html)
  depending on the class of `x`.

## Details

For an SSD of class `fitdists` this calls the
[`predict()`](https://rdrr.io/r/stats/predict.html) method of ssdtools.
For a concentration-response fit of class `bnecfit`, `drc`, `glm` or
`brmsfit` it returns the result of
[`hc_fun()`](https://open-aims.github.io/msPAF/dev/reference/hc_fun.md),
which takes the ECx from
[`toxval::ecx()`](https://open-aims.github.io/toxval/reference/ecx.html).

This function requires a single curve. Use
[`additive_predict()`](https://open-aims.github.io/msPAF/dev/reference/additive_predict.md)
to treat each level of a grouped or joint bayesnec fit as a separate
stressor. A `bnec_hurdle()` fit gives its combined endpoint, and `which`
is refused.
