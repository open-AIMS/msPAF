#' Parameter Descriptions for msPAF Functions
#'
#' @param x A named list of ssd's of class "fitdists" as fitted by
#' [ssdtools::ssd_fit_dists()], concentration-response fits of class
#' "bnecfit" as fitted by [bayesnec::bnec()], "drc" as fitted by `drc::drm()`,
#' "glm" as fitted by [stats::glm()], or "brmsfit" as fitted by `brms::brm()`.
#' The additive functions take SSDs only or concentration-response fits only,
#' and refuse a list that mixes them: both mixture models combine quantities of
#' one kind, the fraction of species affected for an SSD or the effect on one
#' species' endpoint for a concentration-response fit. Concentration-response
#' fits combined in one list should describe the same species and endpoint.
#' Both models combine exposures that occur together, Independent Action by
#' multiplying their unaffected fractions and concentration addition by summing
#' their toxic units, and that assumption applies to every stressor in `x`.
#' Nothing in msPAF checks that they co-occur.
#'
#' The additive functions also accept `bayesnecgroupfit` and `bayesnecjointfit`
#' objects from `bayesnec::bnec_group()` and `bayesnec::bnec_joint()`. Supply
#' each object once, for example `x = list(metals = fit)`. Its levels replace
#' the list entry in fitted order. For levels named copper and zinc, use
#' `fixed_conc = list(copper = 1, zinc = 2)`. The enclosing name `metals`
#' is discarded. All resulting stressor names must be unique.
#'
#' A fitted grouping factor often fails the co-occurrence assumption above:
#' plates, time points and climate scenarios are alternative conditions rather
#' than exposures that occur together, and a product over them has no meaning.
#' Levels are evaluated separately (`pool = "none"`), by default relative to
#' each level's own control. A numeric extrapolation limit must cover all
#' levels of the fit.
#'
#' A `bayesnechurdlefit` from `bayesnec::bnec_hurdle()` is one stressor, not
#' several, and is read as its combined endpoint: the expected response per
#' unit exposed, measured against the control as bayesnec calculates it. The
#' `which` argument of toxval is refused, because the forward and inverse
#' calculations must measure the same endpoint. To use one part of a hurdle
#' fit, supply that part as a stressor of its own, as in
#' `x = list(copper = fit$survival, zinc = other_fit)`; each part is an
#' ordinary `bayesnecfit` or `bayesmanecfit`.
#'
#' Both effect types are defined on a hurdle fit's combined curve. `bayesnec`
#' refuses its own `type = "relative"` there, because the combined curve has no
#' single fitted asymptote, but msPAF's `type = "relative"` is passed to toxval
#' as its `"range"` type, the span from the combined control to the lowest
#' combined response over the concentrations evaluated, which needs no
#' asymptote.
#' @param conc A names list of numeric vectors of concentrations to calculate
#' the hazard proportions for.
#' @param proportion A numeric vector of proportion values to estimate hazard
#' concentrations for. These are proportion of the community in the case of a
#' fitted ssd, or effect proportions relative to the control in the case of a
#' concentration-response fitted model.
#' @param n_prop Under `model = "ia"`, the number of proportions at which each
#' free stressor is evaluated in the search for the target. With `k` free
#' stressors the search has `n_prop^k` points, so larger values give more
#' precise curves and take longer. Under `model = "ca"` the target is met on a
#' plane that is solved exactly, and `n_prop` instead sets how many points are
#' returned along it for each free stressor after the first. It is ignored,
#' with a warning, where one stressor is free.
#' @param diff_error Percentage error in estimated additive_proportion affected
#' considered acceptable as a valid HC estimate. It has no meaning under
#' `model = "ca"`, which solves for each target exactly, and is ignored there
#' with a warning.
#' @param fixed_conc A named list of concentration vectors for fixed stressors.
#' @param fixed_prop A named list of proportion vectors for fixed stressors.
#' @param expand If `TRUE`, cross all values supplied in `fixed_conc` and
#'   `fixed_prop`. If `FALSE`, pair the values elementwise. All vectors must
#'   have the same length for elementwise pairing.
#' @param model The mixture model: `"ia"` for Independent Action (response
#' addition), the default, or `"ca"` for concentration addition. Independent
#' Action multiplies the unaffected fractions, `1 - prod(1 - p)`, and applies
#' where the stressors act by different modes of action. Concentration addition
#' takes the joint concentrations at a proportion affected `p` to be those
#' satisfying `sum(C_i / HC_p,i) = 1`, each `HC_p,i` being that stressor's own
#' hazard concentration at `p`, and applies where the stressors share a mode of
#' action. The result gains no column, because the model is a property of the
#' call. No existing call changes its result.
#'
#' The two models differ in a second respect as well. Solving
#' `sum(C_i / HC_p,i) = 1` reads the `p`-th percentile of every stressor's
#' distribution, which is one species only where species tolerance is completely
#' positively correlated across the stressors, and the product Independent
#' Action takes instead assumes the species rankings are independent (de Zwart
#' and Posthuma 2005). Both conditions are properties of the stressors rather
#' than of the fits, and msPAF checks neither. For a concentration-response fit
#' there is one species, so no such assumption arises and `"ca"` is Loewe
#' additivity as ordinarily defined.
#'
#' A toxic unit presumes that zero concentration means no effect and that
#' potency scales from zero, so `"ca"` requires every element of `x` to be
#' fitted on a concentration scale with that origin. Temperature in degrees has
#' none, and nothing in a fitted object reveals its units, so this is a
#' requirement on the caller rather than a check. `"ca"` also assumes the
#' inversion-consistent hazard concentration, which ssdtools obtains by solving
#' `G(u) = p` on the model-averaged cumulative distribution function and msPAF
#' takes from its `multi_est = TRUE` default. A `multi_est = FALSE` in `...` is
#' passed to [ssdtools::ssd_hc()] for every stressor and estimates each hazard
#' concentration as a weighted mean of the component distributions' own values,
#' which is not in general a quantile of the model-averaged distribution, so the
#' proportion affected at `HC_p` is then not `p`.
#' @param method How the joint proportion affected is divided among stressors
#' under `model = "ia"`: `"proportional"` (in proportion to each stressor's
#' proportion affected) or `"log"` (in proportion to `-log(1 - p)`). It is
#' refused under `model = "ca"`, where each stressor's share is its toxic unit.
#' See [additive_contribution()].
#' @param xform Increasing function that transforms finite hazard-concentration draws.
#'   The additive functions require `identity`.
#' @param ci If `TRUE`, add lower and upper interval limits after each estimated
#'   quantity. Draws stay matched across levels of a joint posterior.
#'   Separate fits, including levels fitted separately by `bnec_group()`,
#'   are assumed independent. If they share a control,
#'   positive dependence can make intervals for the joint effect too narrow.
#'   Use [set.seed()] before the call to reproduce random pairing and bootstraps.
#' @param level Central interval probability, strictly between 0 and 1.
#'   With `ci = TRUE`, use this instead of `prob_vals`.
#' @param nboot Number of bootstrap replicates for intervals and maximum number
#'   of draws to pair, at least 10. Fewer than 100 may give unstable limits.
#'   Pairing uses the smallest available draw count, without replacement.
#'   More replicates take longer. If supplied, `n_boot` must agree with `nboot`
#'   when computing intervals.
#' @param ... Additional arguments passed through to the underlying method,
#' ultimately to [ssdtools::ssd_hc()], [ssdtools::ssd_hp()],
#' [toxval::ecx()] or [toxval::effect_at()] depending on the class of `x`.
#' @name params
#'
#' @importFrom utils globalVariables
NULL

# A function taking this block must tag `@inheritParams params_dispatch` above
# `@inheritParams params`: roxygen2 fills x from the first tag that supplies it,
# and in the other order x becomes the additive functions' named list, silently.
#' Parameter Descriptions for the msPAF Dispatch Layer
#'
#' Descriptions of the arguments of [hp_fun()], [hc_fun()] and
#' [predict_fun()], which take one fitted model rather than the named list
#' the additive functions take.
#'
#' @param x A single fitted model: an SSD of class "fitdists" as fitted by
#' [ssdtools::ssd_fit_dists()], or a concentration-response fit of class
#' "bnecfit" as fitted by [bayesnec::bnec()], "drc" as fitted by `drc::drm()`,
#' "glm" as fitted by [stats::glm()], or "brmsfit" as fitted by `brms::brm()`.
#' @name params_dispatch
NULL

# Columns referenced by non-standard evaluation inside dplyr/tidyr pipelines.
# Declared here so R CMD check does not report them as undefined globals; there
# is no runtime effect.
globalVariables(c(
  "additive_proportions", "conc", "est", "estimate", "fact_x", "lcl",
  "proportion", "ucl", "value"
))
