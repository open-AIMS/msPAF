# Contributions of each stressor to the joint proportion affected

Contributions of each stressor to the joint proportion affected

## Usage

``` r
additive_contribution(
  x,
  fixed_conc = NA,
  expand = TRUE,
  ...,
  fixed_prop = NA,
  model = c("ia", "ca"),
  method = c("proportional", "log"),
  xform = identity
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

- method:

  How the joint proportion affected is divided among stressors under
  `model = "ia"`: `"proportional"` (in proportion to each stressor's
  proportion affected) or `"log"` (in proportion to `-log(1 - p)`). It
  is refused under `model = "ca"`, where each stressor's share is its
  toxic unit. See `additive_contribution()`.

- xform:

  Increasing function that transforms finite hazard-concentration draws.
  The additive functions require `identity`.

## Value

A base data frame with one row per scenario per stressor, ordered by
scenario and then by stressor in the order of `x`.

- `scenario`:

  Integer row number of the corresponding
  [`additive_hp()`](https://open-aims.github.io/msPAF/dev/reference/additive_hp.md)
  result.

- `stressor`:

  Character stressor name from `x`.

- `conc`:

  Stressor concentration as in
  [`additive_hp()`](https://open-aims.github.io/msPAF/dev/reference/additive_hp.md),
  including `Inf` for a censored concentration-response concentration.

- `proportion`:

  Stressor proportion affected. Under `model = "ia"` this is the weight;
  under `model = "ca"` it is reported but not used.

- `additive_proportions`:

  Scenario msPAF, repeated for each stressor.

- `relative_contribution`:

  Stressor share of the summed weights, as a percentage from 0 to 100.

- `absolute_contribution`:

  Stressor contribution on \[0, 1\].

## Details

Supply each stressor in exactly one of `fixed_conc` and `fixed_prop`,
using the same inputs as
[`additive_hp()`](https://open-aims.github.io/msPAF/dev/reference/additive_hp.md).
For a scenario with stressor proportions `p`, Independent Action gives
`msPAF = 1 - prod(1 - p)`. Each stressor has a weight `w[i]`, its
relative contribution is `w[i] / sum(w) * 100`, and its absolute
contribution is `relative_contribution[i] / 100 * msPAF`. Absolute
contributions sum to the scenario's msPAF.

With `method = "proportional"`, the default, `w = p`: each stressor's
proportion affected is divided by the sum of the stressors' proportions,
not by the msPAF, which is smaller than that sum whenever two or more
proportions are above zero. This is the per cent relative contribution
of Warne et al. (2020). With `method = "log"`, `w = -log(1 - p)`.
Because `1 - msPAF = prod(1 - p)`, these weights sum to
`-log(1 - msPAF)`, so each is the stressor's additive part of the joint
effect on that scale. Under the log method, if any stressor in a
scenario has `p = 1`, the stressors at 1 share the msPAF equally. The
two methods agree closely when the proportions are small. At larger
proportions the log method gives a greater share to the stressor with
the larger proportion.

Under `model = "ca"` the weight of stressor `i` is its toxic unit
`C_i / HC_p,i` at the scenario's joint proportion affected `p`, and
`msPAF` is that `p`. The weights sum to 1 by construction, because `p`
is the proportion at which they do, so each relative contribution is the
stressor's toxic unit as a percentage. `method` divides the joint
proportion under Independent Action only and is refused here.

If every proportion in a scenario is zero, relative contributions are
`NA` and absolute contributions are zero, and so they are under
`model = "ca"` where every toxic unit is zero. Hormesis requires no
separate handling because
[`hp_fun()`](https://open-aims.github.io/msPAF/dev/reference/hp_fun.md)
bounds predicted proportions to \[0, 1\] and supplied proportions must
be in the same range.

This function does not compute intervals, and it rejects `ci`, `level`
and `nboot`. The relative contributions computed from one posterior or
bootstrap draw sum to 100%, but limits taken separately for each
stressor across draws do not: the lower limits sum to less than 100% and
the upper limits to more. Use
[`additive_hp()`](https://open-aims.github.io/msPAF/dev/reference/additive_hp.md)
with `ci = TRUE` for limits on the msPAF itself.

## References

Warne, M.St.J., Neelamraju, C., Strauss, J., Smith, R.A., Turner, R.D.R.
and Mann, R.M. (2020). *Development of a method for estimating the
toxicity of pesticide mixtures and a Pesticide Risk Baseline for the
Reef 2050 Water Quality Improvement Plan*. Department of Environment and
Science, Queensland Government, Brisbane.

## Examples

``` r
if (requireNamespace("ssddata", quietly = TRUE)) {
  fits <- list(
    boron = ssdtools::ssd_fit_dists(ssddata::ccme_boron),
    cadmium = ssdtools::ssd_fit_dists(ssddata::ccme_cadmium)
  )
  additive_contribution(fits, fixed_prop = list(boron = 0.2, cadmium = 0.6))
  additive_contribution(fits, fixed_prop = list(boron = 0.2, cadmium = 0.6),
                        method = "log")
  additive_contribution(fits, fixed_conc = list(boron = 1, cadmium = 0.1),
                        model = "ca")
}
#>   scenario stressor conc proportion additive_proportions relative_contribution
#> 1        1    boron  1.0 0.03898781           0.07723057              53.45845
#> 2        1  cadmium  0.1 0.02997140           0.07723057              46.54155
#>   absolute_contribution
#> 1            0.04128626
#> 2            0.03594430
```
