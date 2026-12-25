# Changelog

## msPAF 1.0.0.9000

### New features

- [`additive_predict()`](https://open-aims.github.io/msPAF/dev/reference/additive_predict.md),
  [`additive_hc()`](https://open-aims.github.io/msPAF/dev/reference/additive_hc.md),
  [`additive_hp()`](https://open-aims.github.io/msPAF/dev/reference/additive_hp.md)
  and
  [`additive_contribution()`](https://open-aims.github.io/msPAF/dev/reference/additive_contribution.md)
  gain a `model` argument choosing the mixture model: `"ia"` for
  Independent Action, the default, or `"ca"` for concentration addition.
  Concentration addition takes the joint concentrations at a proportion
  affected `p` to be those satisfying `sum(C_i / HC_p,i) = 1`, each
  `HC_p,i` coming from that stressor’s own fit at `p`, and applies where
  the stressors share a mode of action. It requires every stressor to be
  fitted on a concentration scale on which zero means absence. No
  existing call changes its result
  ([\#48](https://github.com/open-AIMS/msPAF/issues/48)).

- `additive_hp(model = "ca", ci = TRUE)` now returns limits on the joint
  proportion affected, where it previously stopped. The crossing of one
  toxic unit is solved within each draw by interpolating on a shared
  grid of 200 proportions, which departed from the
  [`uniroot()`](https://rdrr.io/r/stats/uniroot.html) estimate by
  1.3e-05 in relative terms on two `ssddata` distributions. A stressor
  fixed by proportion contributes its own drawn concentration, so unlike
  Independent Action the limits separate from the estimate even where
  every stressor is fixed by proportion
  ([\#60](https://github.com/open-AIMS/msPAF/issues/60)).

- A `bnec_hurdle()` fit is now accepted as one stressor, read as its
  combined endpoint: the expected response per unit exposed, measured
  against the control as bayesnec calculates it. msPAF offers no
  argument selecting a part, and refuses toxval’s `which`; to use one
  part, supply `fit$growth` or `fit$survival` as a stressor of its own
  ([\#41](https://github.com/open-AIMS/msPAF/issues/41)).

- Each level of a `bnec_group()` or `bnec_joint()` fit can now represent
  one stressor in the additive functions. Supply the fit once and use
  the level names in `fixed_conc` and `fixed_prop`. Draws stay matched
  across the levels of one joint fit. Separately fitted levels are
  paired independently
  ([\#40](https://github.com/open-AIMS/msPAF/issues/40)).

- `additive_hp(ci = TRUE)` combines draws from independently fitted
  stressors and returns interval limits for the joint effect, and limits
  on concentrations estimated from fixed proportions.
  [`additive_contribution()`](https://open-aims.github.io/msPAF/dev/reference/additive_contribution.md)
  rejects interval options
  ([\#16](https://github.com/open-AIMS/msPAF/issues/16)).

- `additive_predict(ci = TRUE)` adds concentration limits to the grid.
  The supplied proportions determine the joint effect exactly
  ([\#16](https://github.com/open-AIMS/msPAF/issues/16)).

- With one free stressor, `additive_hc(ci = TRUE)` propagates
  uncertainty through the remaining effect required to reach each
  target, and returns concentration limits for the free stressor and for
  stressors fixed by proportion. Point estimates and default output
  columns are unchanged
  ([\#16](https://github.com/open-AIMS/msPAF/issues/16)).

- [`hp_fun()`](https://open-aims.github.io/msPAF/dev/reference/hp_fun.md),
  [`hc_fun()`](https://open-aims.github.io/msPAF/dev/reference/hc_fun.md)
  and
  [`predict_fun()`](https://open-aims.github.io/msPAF/dev/reference/predict_fun.md)
  gain methods for concentration-response fits of class `drc` (from
  [`drc::drm()`](https://rdrr.io/pkg/drc/man/drm.html)), `glm` (from
  [`stats::glm()`](https://rdrr.io/r/stats/glm.html)) and `brmsfit`
  (from
  [`brms::brm()`](https://paulbuerkner.com/brms/reference/brm.html)), so
  these fits can be stressors in
  [`additive_predict()`](https://open-aims.github.io/msPAF/dev/reference/additive_predict.md),
  [`additive_hp()`](https://open-aims.github.io/msPAF/dev/reference/additive_hp.md),
  [`additive_hc()`](https://open-aims.github.io/msPAF/dev/reference/additive_hc.md)
  and
  [`additive_contribution()`](https://open-aims.github.io/msPAF/dev/reference/additive_contribution.md),
  alone or with each other. For every concentration-response class,
  [`hc_fun()`](https://open-aims.github.io/msPAF/dev/reference/hc_fun.md)
  takes the ECx from
  [`toxval::ecx()`](https://open-aims.github.io/toxval/reference/ecx.html)
  and
  [`hp_fun()`](https://open-aims.github.io/msPAF/dev/reference/hp_fun.md)
  takes the effect from
  [`toxval::effect_at()`](https://open-aims.github.io/toxval/reference/effect_at.html),
  both for a decreasing response and with each realisation measured
  against its own control and span. toxval bootstraps `drc` and `glm`
  fits; msPAF passes `seed = 1` unless another `seed` is given, so that
  repeated calls, and the two directions, use the same replicates.
  `n_boot` sets the number of replicates. For `glm` and `brmsfit` fits
  the concentration variable is taken from the fit where there is one
  candidate; otherwise supply `x_var`. drc is suggested, not imported
  ([\#18](https://github.com/open-AIMS/msPAF/issues/18)).

- [`additive_contribution()`](https://open-aims.github.io/msPAF/dev/reference/additive_contribution.md)
  apportions the joint proportion affected (the msPAF) among stressors.
  It takes the same inputs as
  [`additive_hp()`](https://open-aims.github.io/msPAF/dev/reference/additive_hp.md)
  and returns one row per scenario and stressor, with each stressor’s
  relative contribution (a percentage) and absolute contribution; the
  absolute contributions in a scenario sum to the msPAF. With
  `method = "proportional"`, the default, each stressor’s share is its
  proportion affected divided by the sum over stressors, not by the
  msPAF: the per cent relative contribution of Warne et al. (2020). With
  `method = "log"`, the share is in proportion to `-log(1 - p)`, the
  stressor’s additive part of the joint effect on the scale on which
  Independent Action adds
  ([\#17](https://github.com/open-AIMS/msPAF/issues/17)).

- Input errors from
  [`additive_hp()`](https://open-aims.github.io/msPAF/dev/reference/additive_hp.md)
  now begin with the function name.

### Changes in behaviour

- Under Independent Action with two free stressors,
  [`additive_hc()`](https://open-aims.github.io/msPAF/dev/reference/additive_hc.md)
  returns additional points towards both axes of each co-dependence
  curve. These points extend the curve on logarithmic scales, where zero
  cannot be shown. The proportions for one free stressor are spaced
  logarithmically from 1e-08 to the lower limit of the grid, where that
  limit exceeds 1e-08. The other free stressor supplies the remaining
  effect. For single lognormal distributions fitted to `ccme_boron` and
  `ccme_silver` at a target of 0.1 and `n_prop = 100`, the lowest
  positive concentrations decreased from 0.128 to 0.0122 for boron and
  from 0.0112 to 0.0008 for silver
  ([\#67](https://github.com/open-AIMS/msPAF/issues/67)).

- [`additive_hc()`](https://open-aims.github.io/msPAF/dev/reference/additive_hc.md)
  rejects a stressor named `additive_proportions`, `proportion` or
  `diff_vals`, the names it uses for its own columns, as
  [`additive_hp()`](https://open-aims.github.io/msPAF/dev/reference/additive_hp.md)
  and
  [`additive_predict()`](https://open-aims.github.io/msPAF/dev/reference/additive_predict.md)
  already rejected theirs. With a stressor named `proportion` or
  `diff_vals`, the result previously held the target proportion or the
  search difference in place of that stressor’s concentrations, and with
  one named `additive_proportions` the call aborted with an internal
  error about vector sizes
  ([\#16](https://github.com/open-AIMS/msPAF/issues/16)).

- [`additive_hc()`](https://open-aims.github.io/msPAF/dev/reference/additive_hc.md)’s
  argument `resolution`, the number of proportions searched for each
  free stressor, is renamed `n_prop`. `resolution` now passes through
  `...` to
  [`toxval::ecx()`](https://open-aims.github.io/toxval/reference/ecx.html)
  and
  [`toxval::effect_at()`](https://open-aims.github.io/toxval/reference/effect_at.html),
  where it sets the number of concentrations on which each
  concentration-response curve is evaluated, as it already did in
  [`hc_fun()`](https://open-aims.github.io/msPAF/dev/reference/hc_fun.md),
  [`hp_fun()`](https://open-aims.github.io/msPAF/dev/reference/hp_fun.md),
  [`additive_predict()`](https://open-aims.github.io/msPAF/dev/reference/additive_predict.md)
  and
  [`additive_hp()`](https://open-aims.github.io/msPAF/dev/reference/additive_hp.md).
  A finer grid places a small ECx of a curve with a threshold, such as
  `nec4param`, more precisely, and takes longer. A call written for the
  old argument, such as `additive_hc(fits, resolution = 50)`, now gives
  an error when no fit uses toxval, and a warning when the value is
  below toxval’s default of 500; positional calls are unchanged
  ([\#15](https://github.com/open-AIMS/msPAF/issues/15)).

- [`additive_predict()`](https://open-aims.github.io/msPAF/dev/reference/additive_predict.md),
  [`additive_hp()`](https://open-aims.github.io/msPAF/dev/reference/additive_hp.md),
  [`additive_hc()`](https://open-aims.github.io/msPAF/dev/reference/additive_hc.md)
  and
  [`additive_contribution()`](https://open-aims.github.io/msPAF/dev/reference/additive_contribution.md)
  refuse a list that mixes SSDs with concentration-response fits.
  Independent Action combines proportions of one kind: for an SSD the
  proportion is the fraction of species affected, and for a
  concentration-response fit it is the effect on one species’ endpoint
  relative to control. A list such as
  `list(boron = <fitdists>, ryegrass = <drc>)` ran before and returned a
  joint proportion with no meaning
  ([\#15](https://github.com/open-AIMS/msPAF/issues/15)).

- [`additive_hp()`](https://open-aims.github.io/msPAF/dev/reference/additive_hp.md)
  gains `fixed_prop`, so each stressor can be fixed by concentration or
  by proportion affected, in any mixture, for example
  `additive_hp(fits, fixed_conc = list(boron = 1), fixed_prop = list(cadmium = 0.02))`.
  Every stressor must be named in exactly one of the two lists; a
  stressor in both or in neither is an error. For a stressor fixed by
  proportion, Independent Action uses that proportion, and its
  concentration column gives the concentration from
  [`predict_fun()`](https://open-aims.github.io/msPAF/dev/reference/predict_fun.md),
  which is `Inf` for a censored `bnecfit` concentration, with one
  warning ([\#11](https://github.com/open-AIMS/msPAF/issues/11)).

- msPAF now requires toxval 2.0.0 or later, installed from GitHub. Under
  toxval 2.0.0
  [`hc_fun()`](https://open-aims.github.io/msPAF/dev/reference/hc_fun.md),
  [`predict_fun()`](https://open-aims.github.io/msPAF/dev/reference/predict_fun.md),
  [`additive_predict()`](https://open-aims.github.io/msPAF/dev/reference/additive_predict.md)
  and
  [`additive_hc()`](https://open-aims.github.io/msPAF/dev/reference/additive_hc.md)
  failed on every `bnecfit`, because
  [`toxval::ecx()`](https://open-aims.github.io/toxval/reference/ecx.html)
  deprecates `ecx_val` and returns a tibble with one row per proportion
  and direction.
  [`hc_fun()`](https://open-aims.github.io/msPAF/dev/reference/hc_fun.md)
  now passes `proportion` on \[0, 1\] and reads the rows for a
  decreasing response
  ([\#27](https://github.com/open-AIMS/msPAF/issues/27)).

- A `bnecfit` hazard concentration above the highest concentration
  evaluated (a censored estimate) is now returned as `Inf`.
  [`toxval::ecx()`](https://open-aims.github.io/toxval/reference/ecx.html)
  returns such an estimate as the highest concentration evaluated, or as
  `NA` where no draw has an ECx within the range evaluated.
  [`hc_fun()`](https://open-aims.github.io/msPAF/dev/reference/hc_fun.md)
  and
  [`predict_fun()`](https://open-aims.github.io/msPAF/dev/reference/predict_fun.md)
  return the share of censored draws in a new `censored` column, and
  warn.
  [`additive_predict()`](https://open-aims.github.io/msPAF/dev/reference/additive_predict.md)
  keeps censored rows and marks them in a new logical `censored` column,
  with one warning naming the stressors and proportions. In
  [`additive_hc()`](https://open-aims.github.io/msPAF/dev/reference/additive_hc.md),
  grid points with an infinite concentration are not used in the search
  for the target, so no censored concentration is returned, and one
  warning names the stressors and targets. Where the installed toxval
  revision supports `extrapolate`, users can request a wider search
  ([\#27](https://github.com/open-AIMS/msPAF/issues/27)).

- [`additive_predict()`](https://open-aims.github.io/msPAF/dev/reference/additive_predict.md)
  and
  [`additive_hc()`](https://open-aims.github.io/msPAF/dev/reference/additive_hc.md)
  gain `...` for prediction options such as `x_range`. In
  [`additive_hc()`](https://open-aims.github.io/msPAF/dev/reference/additive_hc.md),
  values in `fixed_conc` enter the grid at their supplied
  concentrations, with effects from
  [`hp_fun()`](https://open-aims.github.io/msPAF/dev/reference/hp_fun.md).
  Both additive functions use fitted concentration units
  ([\#27](https://github.com/open-AIMS/msPAF/issues/27)).

- [`hc_fun()`](https://open-aims.github.io/msPAF/dev/reference/hc_fun.md)
  on a `bnecfit` gains `type` and `prob_vals`. With `type = "relative"`,
  [`hc_fun()`](https://open-aims.github.io/msPAF/dev/reference/hc_fun.md)
  passes `type = "range"` to
  [`toxval::ecx()`](https://open-aims.github.io/toxval/reference/ecx.html),
  which computes the response span per posterior draw. A supplied
  `xform` must preserve the order and finiteness of the concentrations
  it transforms ([\#27](https://github.com/open-AIMS/msPAF/issues/27)).

- [`hp_fun()`](https://open-aims.github.io/msPAF/dev/reference/hp_fun.md)
  on a `bnecfit` now takes the effect from
  [`toxval::effect_at()`](https://open-aims.github.io/toxval/reference/effect_at.html).
  Each posterior draw is measured against its own control and span, the
  same draws and spans
  [`hc_fun()`](https://open-aims.github.io/msPAF/dev/reference/hc_fun.md)
  uses, where msPAF previously took quantiles of the predicted response
  and measured them against the median control. On the `nec4param` and
  `ecx4param` models of
  [`bayesnec::manec_example`](https://open-aims.github.io/bayesnec/reference/manec_example.html),
  at concentrations from 0.03 to 2 under both types, the median
  proportion affected changed by at most 0.0023. The limits changed by
  up to 0.072: where every draw has the control response, as below the
  NEC, both limits are now 0, and the upper limit was 0.02 to 0.07. A
  concentration below the control concentration now has an effect of 0.
  One above the highest concentration evaluated now returns `NA` with a
  warning, unless `extrapolate` is passed
  ([\#18](https://github.com/open-AIMS/msPAF/issues/18)).

- Prediction options such as `x_range` and `x_control` now reach
  [`hp_fun()`](https://open-aims.github.io/msPAF/dev/reference/hp_fun.md)
  as well as
  [`hc_fun()`](https://open-aims.github.io/msPAF/dev/reference/hc_fun.md),
  so
  [`additive_hc()`](https://open-aims.github.io/msPAF/dev/reference/additive_hc.md)
  and
  [`additive_hp()`](https://open-aims.github.io/msPAF/dev/reference/additive_hp.md)
  no longer refuse them for a `bnecfit` fixed by concentration
  ([\#18](https://github.com/open-AIMS/msPAF/issues/18)).

- bayesnec and brms are now suggested rather than imported, and tidyr is
  no longer a dependency
  ([\#18](https://github.com/open-AIMS/msPAF/issues/18)).

- [`hc_fun()`](https://open-aims.github.io/msPAF/dev/reference/hc_fun.md)
  and
  [`hp_fun()`](https://open-aims.github.io/msPAF/dev/reference/hp_fun.md)
  refuse a `bayesnecgroupfit`, `bayesnechurdlefit` or `bayesnecjointfit`
  with an error naming the class. Each contains more than one curve, and
  [`toxval::ecx()`](https://open-aims.github.io/toxval/reference/ecx.html)
  does not accept them
  ([\#27](https://github.com/open-AIMS/msPAF/issues/27)).

- Hazard concentrations of a `bnecfit` at proportions of 0.01 and below
  differ from those under toxval 1.0.0, which measured every draw
  against the median control and dropped 35-50% of draws there. In the
  comparison recorded on
  [\#27](https://github.com/open-AIMS/msPAF/issues/27), the EC0.01 of
  the `ecx4param` model in
  [`bayesnec::manec_example`](https://open-aims.github.io/bayesnec/reference/manec_example.html)
  was 0.544 under toxval 1.0.0 and 0.037 under toxval 2.0.0, and at
  proportions of 0.1 to 0.99 the two versions agreed to within 0.001.

- With two or more free stressors (those named in neither `fixed_prop`
  nor `fixed_conc`, whose concentrations
  [`additive_hc()`](https://open-aims.github.io/msPAF/dev/reference/additive_hc.md)
  solves for), each co-dependence curve from
  [`additive_hc()`](https://open-aims.github.io/msPAF/dev/reference/additive_hc.md)
  now includes its end points on the axes. For each free stressor, one
  row per combination of fixed values places every other free stressor
  at concentration 0 and the free stressor at its own hazard
  concentration for the effect the fixed stressors leave, computed with
  [`predict_fun()`](https://open-aims.github.io/msPAF/dev/reference/predict_fun.md).
  The grid search alone returns no point on an axis: for `ccme_boron`
  and `ccme_cadmium` at the default targets and `resolution`, the lowest
  concentrations it returned were 0.00227 for boron and 0.000637 for
  cadmium. No axis point is returned where the fixed stressors alone
  give the target effect, or where the axis concentration is censored.
  Rows within each target are now ordered along the curve, so
  [`ggplot2::geom_path()`](https://ggplot2.tidyverse.org/reference/geom_path.html)
  draws a two-stressor curve from one axis to the other. Keep only rows
  with positive concentrations in each column plotted on a log scale
  ([\#19](https://github.com/open-AIMS/msPAF/issues/19)).

### Bug fixes

- [`additive_hc()`](https://open-aims.github.io/msPAF/dev/reference/additive_hc.md)
  now requires one curve per stressor. With `average = FALSE` and
  several distributions per SSD, the grid combined predictions from
  different distributions and the axis points used only the first.
  Select one distribution per SSD or use the default model average.

- A stressor named `p` or `diff_error` could change which points
  [`additive_hc()`](https://open-aims.github.io/msPAF/dev/reference/additive_hc.md)
  retained under Independent Action. With a stressor named `p`, the
  `proportion` column also contained its concentrations. The filter now
  uses the supplied tolerance and the target proportion, and each row is
  labelled with its target.

- [`hp_fun()`](https://open-aims.github.io/msPAF/dev/reference/hp_fun.md)
  on a `bnecfit` now returns `lcl` below `ucl`. The two were reversed,
  because the proportion affected falls as the response rises
  ([\#20](https://github.com/open-AIMS/msPAF/issues/20)).

- [`hp_fun()`](https://open-aims.github.io/msPAF/dev/reference/hp_fun.md)
  on a `bnecfit` now bounds proportions to \[0, 1\], the range the
  Independent Action equation requires. Values below 0 (hormesis) were
  already set to 0; values above 1, which a gaussian fit gives where the
  predicted response is below zero, are now set to 1 with a warning
  ([\#6](https://github.com/open-AIMS/msPAF/issues/6)). An unknown
  `type` is now an error rather than being treated as `"relative"`.

- [`additive_hp()`](https://open-aims.github.io/msPAF/dev/reference/additive_hp.md)
  reports each stressor and its vector length when `fixed_conc` vectors
  have unequal lengths with `expand = FALSE`
  ([\#12](https://github.com/open-AIMS/msPAF/issues/12)). It also passes
  `...` to
  [`hp_fun()`](https://open-aims.github.io/msPAF/dev/reference/hp_fun.md),
  so SSD fits reject unknown arguments
  ([\#10](https://github.com/open-AIMS/msPAF/issues/10)).

- [`additive_hc()`](https://open-aims.github.io/msPAF/dev/reference/additive_hc.md)
  validates target proportions, keeps its search grid below 1, and
  returns hazard concentrations when `x` holds a single stressor. Both
  [`additive_hc()`](https://open-aims.github.io/msPAF/dev/reference/additive_hc.md)
  and
  [`additive_predict()`](https://open-aims.github.io/msPAF/dev/reference/additive_predict.md)
  require all stressors to be named
  ([\#21](https://github.com/open-AIMS/msPAF/issues/21)).

- [`hp_fun()`](https://open-aims.github.io/msPAF/dev/reference/hp_fun.md)
  on a `fitdists` now returns proportions on \[0, 1\] rather than
  percentages, by passing `proportion = TRUE` to
  [`ssdtools::ssd_hp()`](https://bcgov.github.io/ssdtools/reference/ssd_hp.html),
  and no longer gives the ssdtools deprecation warning or a logical
  `proportion` column. As a result
  [`additive_hp()`](https://open-aims.github.io/msPAF/dev/reference/additive_hp.md)
  now returns proportions where it returned negative values, and
  `additive_hc(fixed_conc = )` now returns hazard concentrations where
  it aborted.
  [`additive_hc()`](https://open-aims.github.io/msPAF/dev/reference/additive_hc.md)
  also now accepts `fixed_prop` and `fixed_conc` vectors of equal length
  together; [`mapply()`](https://rdrr.io/r/base/mapply.html) had merged
  them into a matrix, and the function failed with
  `subscript out of bounds` whenever a stressor was named in neither
  `fixed_prop` nor `fixed_conc`
  ([\#1](https://github.com/open-AIMS/msPAF/issues/1),
  [\#2](https://github.com/open-AIMS/msPAF/issues/2),
  [\#3](https://github.com/open-AIMS/msPAF/issues/3)).

- [`additive_hp()`](https://open-aims.github.io/msPAF/dev/reference/additive_hp.md)
  now supports `bnecfit` inputs by predicting once per stressor.
  [`hp_fun()`](https://open-aims.github.io/msPAF/dev/reference/hp_fun.md)
  accepts a single concentration and retains input order and duplicates
  for both fit types
  ([\#13](https://github.com/open-AIMS/msPAF/issues/13)).

- [`additive_hc()`](https://open-aims.github.io/msPAF/dev/reference/additive_hc.md)
  now places each point on a co-dependence curve by linear interpolation
  between the two grid rows that bracket the target. The previous
  weights placed every point two thirds to three quarters of the way to
  the second row, and the `diff_error` filter then dropped many of them:
  for `ccme_boron` and `ccme_cadmium` at proportion 0.05, 36, 90 and 182
  rows are now returned at `resolution` 20, 50 and 100, where 0, 74 and
  180 were. A grid slice that crosses the target more than once now
  returns one row per crossing rather than none. Where a slice does not
  cross the target, the grid point closest to it is returned if its
  proportion is within `diff_error` of the target; this point was
  previously computed and then discarded
  ([\#4](https://github.com/open-AIMS/msPAF/issues/4),
  [\#7](https://github.com/open-AIMS/msPAF/issues/7)).

- [`additive_hc()`](https://open-aims.github.io/msPAF/dev/reference/additive_hc.md)
  now keeps distinct predictions separate when their concentrations are
  equal, does not interpolate across a missing or non-finite prediction,
  and returns hazard concentrations for targets as small as `1e-20`. The
  grid now starts below the target, and Independent Action is evaluated
  with [`log1p()`](https://rdrr.io/r/base/Log.html) and
  [`expm1()`](https://rdrr.io/r/base/Log.html) so that small proportions
  are not lost to rounding. The crossing is computed directly from the
  two bracketing rows, and msPAF no longer imports modelbased
  ([\#4](https://github.com/open-AIMS/msPAF/issues/4),
  [\#7](https://github.com/open-AIMS/msPAF/issues/7)).

- The help pages no longer write “effected” where “affected” is meant,
  which appeared in four titles and in the opening sentence of
  [`hp_fun()`](https://open-aims.github.io/msPAF/dev/reference/hp_fun.md),
  [`hc_fun()`](https://open-aims.github.io/msPAF/dev/reference/hc_fun.md),
  [`additive_hc()`](https://open-aims.github.io/msPAF/dev/reference/additive_hc.md)
  and
  [`additive_predict()`](https://open-aims.github.io/msPAF/dev/reference/additive_predict.md).
  Those opening sentences now say what the function returns for an SSD
  and for a concentration-response fit; the previous text was garbled.
  Every title is now a noun phrase without a closing full stop, which
  also clears two `R CMD check` notes.

### Documentation

- Four vignettes are now included, written in Quarto and divided by the
  class of fitted object rather than by mixture model. *Getting started*
  covers installing the package, the two mixture models, the classes of
  fitted object accepted and the additive functions, without a worked
  example. *Mixture models* gives what Independent Action and
  concentration addition each assume, how a mixture is assigned to one
  of them, and why neither gives the larger joint proportion affected in
  general; it fits nothing. *Species sensitivity distributions*
  estimates under both models from `ssddata` distributions, using boron
  and cadmium for stressors acting by different modes of action and the
  freshwater photosystem II herbicides for stressors sharing one.
  *Concentration-response curves* estimates from two herbicide curves
  fitted to one species with `drc`, and covers the two effect types,
  censoring where a curve levels off above the effect asked for, and the
  arguments each fitted class accepts. `VignetteBuilder: quarto` is set
  in `DESCRIPTION`, so building the package needs the Quarto command
  line as well as the `quarto` R package
  ([\#42](https://github.com/open-AIMS/msPAF/issues/42)).

- A pkgdown site is configured in `_pkgdown.yml` and built by
  `.github/workflows/pkgdown.yaml`, the repository’s first GitHub
  Action. The function reference is grouped as the additive functions
  and the dispatch layer generics. Publication waits on GitHub Pages
  being enabled for the repository
  ([\#42](https://github.com/open-AIMS/msPAF/issues/42)).

## msPAF 1.0.0.0

### Housekeeping

Functional and packaging cleanup only. No calculation was changed: the
outputs of
[`hp_fun()`](https://open-aims.github.io/msPAF/dev/reference/hp_fun.md),
[`hc_fun()`](https://open-aims.github.io/msPAF/dev/reference/hc_fun.md),
[`predict_fun()`](https://open-aims.github.io/msPAF/dev/reference/predict_fun.md),
[`additive_predict()`](https://open-aims.github.io/msPAF/dev/reference/additive_predict.md),
[`additive_hp()`](https://open-aims.github.io/msPAF/dev/reference/additive_hp.md)
and
[`additive_hc()`](https://open-aims.github.io/msPAF/dev/reference/additive_hc.md)
are bit-identical to the previous commit for the `ccme_boron` /
`ccme_cadmium` baseline.

- [`additive_hc()`](https://open-aims.github.io/msPAF/dev/reference/additive_hc.md)
  now runs without dplyr attached. `arrange_all()` and `group_split()`
  were called unqualified and missing from the NAMESPACE, so the
  function failed with `could not find function "arrange_all"` in a
  clean session. The superseded `arrange_all(.vars = cols)` (whose
  `.vars` argument was silently ignored) is replaced by the equivalent
  `arrange(across(everything()))`.

- `DESCRIPTION` now declares every package the NAMESPACE imports.
  `bayesnec`, `brms`, `tibble`, `toxval` and `stats` were imported but
  undeclared, which was an `R CMD check` ERROR.

- `ssdtools` moved from `Depends` to `Imports`, and `ssddata` to
  `Suggests`. **[`library(msPAF)`](https://github.com/open-AIMS/msPAF)
  no longer attaches `ssdtools`** — call
  [`library(ssdtools)`](https://github.com/bcgov/ssdtools) yourself if
  you want
  [`ssd_fit_dists()`](https://bcgov.github.io/ssdtools/reference/ssd_fit_dists.html),
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  etc. on the search path.

- [`additive_predict()`](https://open-aims.github.io/msPAF/dev/reference/additive_predict.md)
  and
  [`additive_hc()`](https://open-aims.github.io/msPAF/dev/reference/additive_hc.md)
  now return visibly. Both previously ended on an assignment, so calling
  them at the console printed nothing.

- [`additive_hp()`](https://open-aims.github.io/msPAF/dev/reference/additive_hp.md)
  loses its unused, undocumented `ci` argument.

- [`hp_fun()`](https://open-aims.github.io/msPAF/dev/reference/hp_fun.md)
  correctly declares `@importFrom ssdtools ssd_hp` (it previously
  declared `ssd_hc`, which it does not use).

- `predict_fun.bnecfit()` no longer has the self-referential default
  `proportion = proportion`.

- `R/pedict_fun.R` renamed to `R/predict_fun.R`.

- Removed `LazyData` (no `data/` directory) and `VignetteBuilder` (no
  `vignettes/` directory); both raised `R CMD check` warnings. Re-add
  `VignetteBuilder: knitr` when vignettes are written.

- Added a `testthat` suite covering all six exported functions. Tests
  whose names begin with `CHARACTERISATION:` deliberately lock in
  current behaviour that is believed to be **wrong**, so that the effect
  of fixing it is visible. See `CLAUDE.md` section 5.
