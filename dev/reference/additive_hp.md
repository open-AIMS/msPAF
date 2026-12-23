# Additive proportion affected by fixed stressors

Additive proportion affected by fixed stressors

## Usage

``` r
additive_hp(
  x,
  fixed_conc = NA,
  expand = TRUE,
  ...,
  fixed_prop = NA,
  model = c("ia", "ca"),
  xform = identity,
  ci = FALSE,
  level = 0.95,
  nboot = 1000
)
```

## Arguments

- x:

  A named list of ssd's of class "fitdists" as fitted by
  [`ssdtools::ssd_fit_dists()`](https://bcgov.github.io/ssdtools/reference/ssd_fit_dists.html),
  concentration-response fits of class "bnecfit" as fitted by
  [`bayesnec::bnec()`](https://open-aims.github.io/bayesnec/reference/bnec.html),
  "drc" as fitted by
  [`drc::drm()`](https://rdrr.io/pkg/drc/man/drm.html), "glm" as fitted
  by [`stats::glm()`](https://rdrr.io/r/stats/glm.html), or "brmsfit" as
  fitted by
  [`brms::brm()`](https://paulbuerkner.com/brms/reference/brm.html). The
  additive functions take SSDs only or concentration-response fits only,
  and refuse a list that mixes them: both mixture models combine
  quantities of one kind, the fraction of species affected for an SSD or
  the effect on one species' endpoint for a concentration-response fit.
  Concentration-response fits combined in one list should describe the
  same species and endpoint. Both models combine exposures that occur
  together, Independent Action by multiplying their unaffected fractions
  and concentration addition by summing their toxic units, and that
  assumption applies to every stressor in `x`. Nothing in msPAF checks
  that they co-occur.

  The additive functions also accept `bayesnecgroupfit` and
  `bayesnecjointfit` objects from `bayesnec::bnec_group()` and
  `bayesnec::bnec_joint()`. Supply each object once, for example
  `x = list(metals = fit)`. Its levels replace the list entry in fitted
  order. For levels named copper and zinc, use
  `fixed_conc = list(copper = 1, zinc = 2)`. The enclosing name `metals`
  is discarded. All resulting stressor names must be unique.

  A fitted grouping factor often fails the co-occurrence assumption
  above: plates, time points and climate scenarios are alternative
  conditions rather than exposures that occur together, and a product
  over them has no meaning. Levels are evaluated separately
  (`pool = "none"`), by default relative to each level's own control. A
  numeric extrapolation limit must cover all levels of the fit.

  A `bayesnechurdlefit` from `bayesnec::bnec_hurdle()` is one stressor,
  not several, and is read as its combined endpoint: the expected
  response per unit exposed, measured against the control as bayesnec
  calculates it. The `which` argument of toxval is refused, because the
  forward and inverse calculations must measure the same endpoint. To
  use one part of a hurdle fit, supply that part as a stressor of its
  own, as in `x = list(copper = fit$survival, zinc = other_fit)`; each
  part is an ordinary `bayesnecfit` or `bayesmanecfit`.

  Both effect types are defined on a hurdle fit's combined curve.
  `bayesnec` refuses its own `type = "relative"` there, because the
  combined curve has no single fitted asymptote, but msPAF's
  `type = "relative"` is passed to toxval as its `"range"` type, the
  span from the combined control to the lowest combined response over
  the concentrations evaluated, which needs no asymptote.

- fixed_conc:

  A named list of concentration vectors for fixed stressors.

- expand:

  If `TRUE`, cross all values supplied in `fixed_conc` and `fixed_prop`.
  If `FALSE`, pair the values elementwise. All vectors must have the
  same length for elementwise pairing.

- ...:

  Additional arguments passed through to the underlying method,
  ultimately to
  [`ssdtools::ssd_hc()`](https://bcgov.github.io/ssdtools/reference/ssd_hc.html),
  [`ssdtools::ssd_hp()`](https://bcgov.github.io/ssdtools/reference/ssd_hp.html),
  [`toxval::ecx()`](https://open-aims.github.io/toxval/reference/ecx.html)
  or
  [`toxval::effect_at()`](https://open-aims.github.io/toxval/reference/effect_at.html)
  depending on the class of `x`.

- fixed_prop:

  A named list of proportion vectors for fixed stressors.

- model:

  The mixture model: `"ia"` for Independent Action (response addition),
  the default, or `"ca"` for concentration addition. Independent Action
  multiplies the unaffected fractions, `1 - prod(1 - p)`, and applies
  where the stressors act by different modes of action. Concentration
  addition takes the joint concentrations at a proportion affected `p`
  to be those satisfying `sum(C_i / HC_p,i) = 1`, each `HC_p,i` being
  that stressor's own hazard concentration at `p`, and applies where the
  stressors share a mode of action. The result gains no column, because
  the model is a property of the call. No existing call changes its
  result.

  The two models differ in a second respect as well. Solving
  `sum(C_i / HC_p,i) = 1` reads the `p`-th percentile of every
  stressor's distribution, which is one species only where species
  tolerance is completely positively correlated across the stressors,
  and the product Independent Action takes instead assumes the species
  rankings are independent (de Zwart and Posthuma 2005). Both conditions
  are properties of the stressors rather than of the fits, and msPAF
  checks neither. For a concentration-response fit there is one species,
  so no such assumption arises and `"ca"` is Loewe additivity as
  ordinarily defined.

  A toxic unit presumes that zero concentration means no effect and that
  potency scales from zero, so `"ca"` requires every element of `x` to
  be fitted on a concentration scale with that origin. Temperature in
  degrees has none, and nothing in a fitted object reveals its units, so
  this is a requirement on the caller rather than a check. `"ca"` also
  assumes the inversion-consistent hazard concentration, which ssdtools
  obtains by solving `G(u) = p` on the model-averaged cumulative
  distribution function and msPAF takes from its `multi_est = TRUE`
  default. A `multi_est = FALSE` in `...` is passed to
  [`ssdtools::ssd_hc()`](https://bcgov.github.io/ssdtools/reference/ssd_hc.html)
  for every stressor and estimates each hazard concentration as a
  weighted mean of the component distributions' own values, which is not
  in general a quantile of the model-averaged distribution, so the
  proportion affected at `HC_p` is then not `p`.

- xform:

  Increasing function that transforms finite hazard-concentration draws.
  The additive functions require `identity`.

- ci:

  If `TRUE`, add lower and upper interval limits after each estimated
  quantity. Draws stay matched across levels of a joint posterior.
  Separate fits, including levels fitted separately by `bnec_group()`,
  are assumed independent. If they share a control, positive dependence
  can make intervals for the joint effect too narrow. Use
  [`set.seed()`](https://rdrr.io/r/base/Random.html) before the call to
  reproduce random pairing and bootstraps.

- level:

  Central interval probability, strictly between 0 and 1. With
  `ci = TRUE`, use this instead of `prob_vals`.

- nboot:

  Number of bootstrap replicates for intervals and maximum number of
  draws to pair, at least 10. Fewer than 100 may give unstable limits.
  Pairing uses the smallest available draw count, without replacement.
  More replicates take longer. If supplied, `n_boot` must agree with
  `nboot` when computing intervals.

## Details

Supply each stressor in exactly one of `fixed_conc` and `fixed_prop`.
Supply `fixed_prop` by name. Each fixed vector must contain at least one
value. Fixed proportions must be numeric and non-missing, on \[0, 1\].
The result has one concentration column per stressor in the order of
`x`, followed by `additive_proportions`. For `fixed_prop`,
[`predict_fun()`](https://open-aims.github.io/msPAF/dev/reference/predict_fun.md)
supplies the concentration and the input proportion is used directly in
Independent Action. A proportion of 0 is reported at concentration 0. An
SSD concentration at proportion 1 can be `Inf`.

Under `model = "ca"` the joint proportion affected is the `p` at which
the scenario's concentrations are one toxic unit in total, found by
solving `sum(C_i / HC_p,i) = 1` with
[`stats::uniroot()`](https://rdrr.io/r/stats/uniroot.html). The sum
decreases strictly in `p`, so the root is unique. Each stressor's own
proportion affected is not used, and none is predicted for a stressor
fixed by concentration. The root is searched between 1e-10 and 1 -
1e-10; a scenario whose toxic-unit sum does not cross 1 within those
bounds is returned at the bound it fell outside, with a warning. A
scenario with no toxic units at all is returned at 0.

For a concentration-response fit, a hazard concentration above the
highest concentration evaluated is returned as `Inf` (see
[`hc_fun()`](https://open-aims.github.io/msPAF/dev/reference/hc_fun.md)).
The row and its supplied proportion are retained, and one warning lists
the stressors and proportions with censored concentrations. Under
`model = "ca"` such a row has no toxic-unit sum, so its joint proportion
affected is `NA`. A hazard concentration of `Inf` at the proportion
being solved for is a stressor with no effect, which contributes a toxic
unit of zero.

Arguments in `...` go to
[`hp_fun()`](https://open-aims.github.io/msPAF/dev/reference/hp_fun.md)
for `fixed_conc` and
[`predict_fun()`](https://open-aims.github.io/msPAF/dev/reference/predict_fun.md)
for `fixed_prop`, so options such as `type`, `x_range` and `x_control`
give both directions the same control and span.

With `ci = TRUE`, the joint limits (`additive_proportions_lcl` and
`additive_proportions_ucl`) are quantiles of the mixture model applied
within each draw, to draws paired randomly between fits and matched
within a joint fit. Each pairing is reused across scenarios. Supplied
proportions stay fixed and their estimated concentrations receive `_lcl`
and `_ucl` limits. A limit can be `Inf` even when the estimate is
finite, and an SSD limit at a proportion of 1 can be `Inf`. Supplied
concentrations have no concentration interval. Generating draws adds a
second prediction for each fit.

Under `model = "ia"`, both joint limits equal the estimate where every
stressor is fixed by proportion, because each fixed proportion is then
an exact input.

Under `model = "ca"` the joint proportion affected is solved in every
draw. Each stressor's hazard concentrations are drawn once on a shared
grid of 200 proportions, evenly spaced on the normal quantile scale
across the proportions searched, and each draw's crossing of one toxic
unit is interpolated on that grid, because solving every draw exactly
would need a hazard concentration per draw per iteration. On two
`ssddata` distributions the grid departed from the
[`stats::uniroot()`](https://rdrr.io/r/stats/uniroot.html) estimate by
1.3e-05 in relative terms. A draw whose crossing falls outside the
proportions searched is held at the bound it fell outside, as the point
estimate is, and one warning gives the share of draws this affected. A
stressor fixed by proportion contributes its own drawn concentration at
that proportion, which varies between draws, so the joint limits are
wider than a fixed concentration would make them even where every
stressor is fixed by proportion.
