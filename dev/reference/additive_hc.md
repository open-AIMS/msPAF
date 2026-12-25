# Additive hazard concentrations at target proportions affected

Additive hazard concentrations at target proportions affected

## Usage

``` r
additive_hc(
  x,
  proportion = c(0.01, 0.05, 0.1, 0.2),
  n_prop = 100,
  diff_error = 1,
  fixed_prop = NA,
  fixed_conc = NA,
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

- n_prop:

  Under `model = "ia"`, the number of proportions at which each free
  stressor is evaluated in the search for the target. With `k` free
  stressors the search has `n_prop^k` points, so larger values give more
  precise curves and take longer. Under `model = "ca"` the target is met
  on a plane that is solved exactly, and `n_prop` instead sets how many
  points are returned along it for each free stressor after the first.
  It is ignored, with a warning, where one stressor is free.

- diff_error:

  Percentage error in estimated additive_proportion affected considered
  acceptable as a valid HC estimate. It has no meaning under
  `model = "ca"`, which solves for each target exactly, and is ignored
  there with a warning.

- fixed_prop:

  A named list of proportion vectors for fixed stressors.

- fixed_conc:

  A named list of concentration vectors for fixed stressors.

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
a named list of SSDs or concentration-response fits, together affect the
target proportion of the community or of the endpoint.

A stressor named in neither `fixed_prop` nor `fixed_conc` is free:
`additive_hc()` solves for its concentration, while each fixed stressor
is held at the values supplied for it.

Under `model = "ca"` the target is met wherever the concentrations are
one toxic unit in total, `sum(C_i / HC_p,i) = 1`, which is a plane in
the free concentrations. There is no grid search: each fixed stressor's
toxic units are subtracted from 1 and the remainder is divided among the
free stressors, so `n_prop` sets how many divisions are returned rather
than the precision, and `diff_error` has no meaning. With one free
stressor the answer is `HC_p,free` times the remainder. With two, the
curve is the straight line in linear concentration space between the two
axis points, which are the single-stressor hazard concentrations where
no stressor is fixed. Each free stressor's axis point is one of the
divisions, so none is appended separately. No point is returned for a
combination of fixed values that already reaches the target. A free
stressor whose own hazard concentration at the target is above the
highest concentration evaluated can take no share of the toxic units, so
it is held at 0 and the plane is solved over the other free stressors;
where it is the only free stressor, no point is returned. A fixed
stressor whose hazard concentration at the target is above it
contributes a toxic unit of zero, which is the correct limit and needs
no special case.

With two or more free stressors, the result at each target includes axis
points: for each free stressor, the point at which every other free
stressor is at concentration 0 and the fixed stressors are at their
fixed values. The remaining free stressor is at its own hazard
concentration for the effect the fixed stressors leave to reach the
target, computed directly with
[`predict_fun()`](https://open-aims.github.io/msPAF/dev/reference/predict_fun.md)
rather than by the grid search. The axis points assume zero represents
absence in the fitted concentration units. No axis point is returned
where the fixed stressors alone reach the target. Within each target the
rows are grouped by the fixed concentrations. With two free stressors
each curve starts where the first free stressor is at 0 and ends at its
own axis point. Use
[`ggplot2::geom_path()`](https://ggplot2.tidyverse.org/reference/geom_path.html)
to draw the points in this order. A log-scaled axis cannot show a
concentration of 0: ggplot2 transforms it to `-Inf`, warns, and draws
the axis point on the edge of the panel. Keep only rows with positive
concentrations in each column plotted on a log scale.

Under Independent Action with exactly two free stressors, additional
points extend each curve towards both axes for plotting on logarithmic
scales. Increasing `n_prop` leaves the lower limit of the grid
unchanged. This limit is the smaller of 0.0001 and the target proportion
divided by twice the total number of stressors. No points are added if
the limit is at or below 1e-08.

For each combination of fixed values, one free stressor takes
proportions spaced evenly on a logarithmic scale from 1e-08 up to, but
excluding, the lower limit. The other free stressor must supply the
remaining effect. Where this effect is positive,
[`predict_fun()`](https://open-aims.github.io/msPAF/dev/reference/predict_fun.md)
gives both concentrations directly. Each free stressor takes each of the
two roles in turn. Where the fixed stressors account for almost all of
the target, the two sets of points can overlap. The smaller of the two
free effects determines which end of the curve each point belongs to. At
the join with the grid, a concentration can briefly reverse direction. A
grid point accepted within `diff_error` or a concentration interpolated
between grid rows can exceed the adjacent concentration predicted
directly.

With three or more free stressors the target is met on a surface rather
than a curve. Three free stressors give a two-dimensional surface in the
three concentrations, and `k` free stressors a surface of `k - 1`
dimensions. The returned rows are the points found by solving for each
free stressor in turn, together with one axis point per free stressor,
and they are sorted by the first free stressor and then by the rest.
That order is not a path across the surface: within each group of fixed
values the first free stressor increases down the rows while the others
reverse direction repeatedly, so
[`ggplot2::geom_path()`](https://ggplot2.tidyverse.org/reference/geom_path.html)
draws a line that doubles back on itself and misrepresents the result.
Draw the points with
[`ggplot2::geom_point()`](https://ggplot2.tidyverse.org/reference/geom_point.html),
or fix all but two stressors through `fixed_conc` to obtain curves that
can be drawn as paths. Each combination of the fixed concentrations
gives its own curve, so a vector of concentrations for a fixed stressor
returns several curves in one result. Group or facet by the fixed
columns before drawing a path, which otherwise runs from the end of one
curve to the start of the next.

The proportions at which each free stressor is evaluated are drawn
afresh for each target, from near zero to a little above the target, so
each target searches its own concentrations. The search solves for one
free stressor at a time. It divides the grid into slices, one for each
combination of the values of the other stressors, and reads the joint
effect along the free stressor's concentrations within each slice. A
slice returns one row for each interval in which the joint effect
crosses the target, placed between the two grid rows that bracket the
crossing by linear interpolation, and one row for any grid row whose
joint effect equals the target exactly. A slice whose joint effect does
not cross the target returns its grid row closest to the target, where
the joint effect there is within `diff_error` of it, and no row
otherwise. The number of rows therefore differs between targets as well
as with `n_prop`.

A hazard concentration of a concentration-response fit that is above the
highest concentration evaluated is `Inf` (see
[`hc_fun()`](https://open-aims.github.io/msPAF/dev/reference/hc_fun.md)).
Grid points with such a concentration are not used in the search for the
target, and points on or near an axis with such a concentration are
omitted. One warning names the stressors and target proportions whose
point estimates were affected. An interval limit can still be `Inf`.

With `ci = TRUE`, leave exactly one stressor free. The free stressor and
each stressor fixed by proportion receive concentration limits in
columns ending in `_lcl` and `_ucl`. When a stressor has both types of
fixed values, its limits are `NA` on the rows with a supplied
concentration. To find the free stressor's limits, the function pairs
draws randomly between fits, keeps draws matched within a joint fit and
solves for the remaining effect in each draw. Under `model = "ca"` that
solution needs no search: the free stressor's concentration is its own
hazard concentration at the target times the toxic units the fixed
stressors leave, evaluated draw by draw. A draw gives zero concentration
when the fixed stressors alone reach the target. Limits can be `Inf`
when draws are censored. Use
[`set.seed()`](https://rdrr.io/r/base/Random.html) before the call to
reproduce the pairing and any SSD bootstraps. The limits apply at each
returned row and are conditional on the fixed values supplied in the
call. To obtain limits along a co-dependence curve, pass a sequence of
concentrations for one stressor through `fixed_conc` and leave the other
stressor free: each row is then one point of the curve, with limits on
the free stressor at the stated concentration of the fixed one.
Computing intervals can take several seconds or longer depending on
`nboot`, `n_prop`, and the fitted models.

Arguments in `...` go to
[`predict_fun()`](https://open-aims.github.io/msPAF/dev/reference/predict_fun.md)
for free stressors and `fixed_prop` values, and to
[`hp_fun()`](https://open-aims.github.io/msPAF/dev/reference/hp_fun.md)
for `fixed_conc` values, so options such as `type`, `x_range` and
`x_control` give both directions the same control and span. Each SSD
must give one concentration per proportion. To use `average = FALSE`,
select a single distribution for each stressor. `resolution` sets the
number of concentrations on which
[`toxval::ecx()`](https://open-aims.github.io/toxval/reference/ecx.html)
and
[`toxval::effect_at()`](https://open-aims.github.io/toxval/reference/effect_at.html)
evaluate each concentration-response curve (500 by default). They locate
a small ECx of a curve with a threshold, such as an NEC model, only to
within one step of that grid, so a finer grid gives a more precise
result and takes longer. Arguments that only concentration-response fits
take are not passed to SSDs. Concentrations in `fixed_conc` enter the
grid at their supplied values, paired with the effects calculated by
[`hp_fun()`](https://open-aims.github.io/msPAF/dev/reference/hp_fun.md).
Use the fitted concentration units throughout the grid.
