# Proportion affected at a given concentration

Proportion affected at a given concentration

## Usage

``` r
hp_fun(x, conc, ...)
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

- conc:

  A names list of numeric vectors of concentrations to calculate the
  hazard proportions for.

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

For an SSD this is the fraction of the community affected at the
supplied concentration. For a concentration-response fit it is the
proportional effect on the endpoint at that concentration, relative to
the control. The result has one row per input concentration, in input
order, including duplicates.

Methods are provided for SSDs of class `fitdists` (ssdtools) and for
concentration-response fits of class `bnecfit` (bayesnec), `drc` (drc),
`glm` (stats) and `brmsfit` (brms). For the concentration-response
classes the effect comes from
[`toxval::effect_at()`](https://open-aims.github.io/toxval/reference/effect_at.html)
for a decreasing response, the inverse of the
[`toxval::ecx()`](https://open-aims.github.io/toxval/reference/ecx.html)
calculation used by
[`hc_fun()`](https://open-aims.github.io/msPAF/dev/reference/hc_fun.md).
The effect is calculated for each posterior draw or bootstrap replicate
(each realisation) from that realisation's own control and span, and
`est`, `lcl` and `ucl` are the median and the 2.5% and 97.5% quantiles
of those effects; `prob_vals` in `...` sets other quantiles. With
`type = "absolute"` (the default) the effect is
`1 - response / control`; with `type = "relative"` the span is the
fitted response range over the concentrations evaluated, passed to
toxval as its `"range"` type. Other arguments in `...`, such as
`x_range`, `x_control` and `extrapolate`, are passed to
[`toxval::effect_at()`](https://open-aims.github.io/toxval/reference/effect_at.html).

For `drc` and `glm` fits toxval draws parametric bootstrap replicates.
msPAF passes `seed = 1` unless another `seed` is given, so repeated
calls, and calls to
[`hc_fun()`](https://open-aims.github.io/msPAF/dev/reference/hc_fun.md)
with the same `seed` and `n_boot`, use the same replicates. For `glm`
and `brmsfit` fits the concentration variable `x_var` is taken from the
fit where it has one candidate, and must otherwise be supplied.

Proportions are bounded to \[0, 1\], the range the Independent Action
equation requires (Negri et al. 2020). A value below 0, from a response
above the control as under hormesis, is set to 0. A value above 1 is set
to 1; under `type = "absolute"` a median above 1 means the predicted
response is below zero, and a warning is given. A concentration below
the control concentration has an effect of 0. A concentration above the
highest concentration evaluated returns `NA`, with a warning, unless
`extrapolate` extends the range.

This function requires a single curve. Use
[`additive_hp()`](https://open-aims.github.io/msPAF/dev/reference/additive_hp.md)
to treat each level of a grouped or joint bayesnec fit as a separate
stressor. A `bnec_hurdle()` fit gives its combined endpoint, and `which`
is refused.

## References

Negri, A.P., Smith, R.A., King, O., Frangos, J., Warne, M.St.J. and
Uthicke, S. (2020). Adjusting tropical marine water quality guideline
values for elevated ocean temperatures. *Environmental Science &
Technology*, 54(2), 1102-1110.
[doi:10.1021/acs.est.9b05961](https://doi.org/10.1021/acs.est.9b05961)
