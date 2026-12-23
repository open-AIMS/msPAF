# Hazard concentration at a given proportion affected

Hazard concentration at a given proportion affected

## Usage

``` r
hc_fun(x, proportion, ...)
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

For an SSD this is the concentration at which the given fraction of the
community is affected. For a concentration-response fit it is the
concentration at which the endpoint is affected by the given proportion,
relative to the control.

Methods are provided for SSDs of class `fitdists` (ssdtools) and for
concentration-response fits of class `bnecfit` (bayesnec), `drc` (drc),
`glm` (stats) and `brmsfit` (brms). For the concentration-response
classes the hazard concentration is the ECx from
[`toxval::ecx()`](https://open-aims.github.io/toxval/reference/ecx.html)
for a decreasing response. toxval computes the ECx of each posterior
draw or bootstrap replicate (each realisation) from that realisation's
own control and span, and `est`, `lcl` and `ucl` are the median and the
2.5% and 97.5% quantiles of those ECx values; the argument `prob_vals`
sets other quantiles. With `type = "absolute"` (the default) or
`type = "relative"` the proportion is taken of the control response or
the fitted response range, respectively. `"relative"` is passed to
[`toxval::ecx()`](https://open-aims.github.io/toxval/reference/ecx.html)
as its `"range"` type.
[`hp_fun()`](https://open-aims.github.io/msPAF/dev/reference/hp_fun.md)
uses the same realisations and spans, through
[`toxval::effect_at()`](https://open-aims.github.io/toxval/reference/effect_at.html).

For `drc` and `glm` fits toxval draws parametric bootstrap replicates.
msPAF passes `seed = 1` unless another `seed` is given, so that repeated
calls return the same values; `n_boot` sets the number of replicates
(toxval's default is 1,000). For `glm` and `brmsfit` fits the
concentration variable `x_var` is taken from the fit where it has one
candidate, and must otherwise be supplied.

A realisation whose curve has no ECx for the target within the
concentrations evaluated is censored. Where the median or a limit is a
censored realisation, it is returned as `Inf` rather than as the highest
concentration evaluated, with a warning, and the `censored` column gives
the share of realisations censored. Other arguments in `...`, such as
`x_range` and `extrapolate`, are passed to
[`toxval::ecx()`](https://open-aims.github.io/toxval/reference/ecx.html).
The optional `xform` function must map finite draws to finite values in
increasing order. Summary quantiles are computed on the transformed
scale, with censored draws ranked above finite concentrations. Results
with left-censored draws are unsupported.

This function requires a single curve. Use
[`additive_hc()`](https://open-aims.github.io/msPAF/dev/reference/additive_hc.md),
or
[`additive_predict()`](https://open-aims.github.io/msPAF/dev/reference/additive_predict.md)
for a grid, to treat each level of a grouped or joint bayesnec fit as a
separate stressor. A `bnec_hurdle()` fit gives its combined endpoint,
and `which` is refused.
