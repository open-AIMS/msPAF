# Additive hazard concentrations across a range of proportions affected

Additive hazard concentrations across a range of proportions affected

## Usage

``` r
additive_predict(
  x,
  proportion = 1:99/100,
  ...,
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

These are the concentrations at which two or more stressors, supplied as
a named list of SSDs or concentration-response fits, together affect
each proportion of the community or of the endpoint in `proportion`.

Under `model = "ca"` the grid of concentrations is the same, and the
joint proportion affected is the `p` at which the concentrations of a
row are one toxic unit in total. It is interpolated on a grid of 200
proportions, spaced evenly on the normal quantile scale between the
smallest value in `proportion` and 1, because solving each row exactly
would take one hazard concentration per stressor per iteration and the
default `proportion` crosses to 9,801 rows for two stressors. On the
pairs of SSDs in `notes/`, the interpolated value is within 3e-5 of the
exact root in relative terms. Use
[`additive_hp()`](https://open-aims.github.io/msPAF/dev/reference/additive_hp.md),
which solves each scenario with
[`stats::uniroot()`](https://rdrr.io/r/stats/uniroot.html), where the
exact value is wanted.

A hazard concentration of a concentration-response fit that is above the
highest concentration evaluated is returned as `Inf` (see
[`hc_fun()`](https://open-aims.github.io/msPAF/dev/reference/hc_fun.md)).
Such rows are kept, the `censored` column marks them, and one warning
names the stressors and proportions affected. Under `model = "ca"` such
a row has no toxic-unit sum, so its joint proportion affected is `NA`.
Arguments in `...` are passed to
[`predict_fun()`](https://open-aims.github.io/msPAF/dev/reference/predict_fun.md)
for every element of `x`. Use the fitted concentration units throughout
the grid. The names `additive_proportions` and `censored` are reserved
for result columns.

With `ci = TRUE`, each stressor's concentration is followed by its
`_lcl` and `_ucl` limits. Each fit is evaluated at the requested
proportions before expanding the grid, so bootstrap work scales with the
number of fits. The joint proportion has no interval under either model.
Under `model = "ia"` it depends only on the supplied proportions; under
`model = "ca"` it is the root at the median hazard concentrations. A
limit can be `Inf` even when the estimate is finite. Only censored
estimates set the `censored` flag. `nboot` sets the number of bootstrap
replicates for an SSD, a `drc` fit or a `glm` fit. The limits of a
posterior fit (`bnecfit` or `brmsfit`) are quantiles of all its draws,
so `nboot` does not change them. Where `nboot` is not toxval's own
default, a `drc` or `glm` fit is bootstrapped twice: once at that
default for the estimate, and once at `nboot` for the limits. Pass
`n_boot = nboot` as well to bootstrap once, so that the estimate comes
from the same replicates.
