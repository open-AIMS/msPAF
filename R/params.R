#' Parameter Descriptions for msPAF Functions
#'
#' @param x A named list of ssd's of class "fitdists" as fitted by
#' [ssdtools::ssd_fit_dists()], concentration-response fits of class
#' "bnecfit" as fitted by [bayesnec::bnec()], "drc" as fitted by `drc::drm()`,
#' "glm" as fitted by [stats::glm()], or "brmsfit" as fitted by `brms::brm()`,
#' in any mixture.
#' @param conc A names list of numeric vectors of concentrations to calculate
#' the hazard proportions for.
#' @param proportion A numeric vector of proportion values to estimate hazard
#' concentrations for. These are proportion of the community in the case of a
#' fitted ssd, or effect proportions relative to the control in the case of a
#' concentration-response fitted model.
#' @param n_prop The number of proportions at which each free stressor is
#' evaluated in the search for the target. With `k` free stressors the search
#' has `n_prop^k` points, so larger values give more precise curves and take
#' longer.
#' @param diff_error Percentage error in estimated additive_proportion affected
#' considered acceptable as a valid HC estimate.
#' @param fixed_conc A named list of concentration vectors for fixed stressors.
#' @param fixed_prop A named list of proportion vectors for fixed stressors.
#' @param expand If `TRUE`, cross all values supplied in `fixed_conc` and
#'   `fixed_prop`. If `FALSE`, pair the values elementwise. All vectors must
#'   have the same length for elementwise pairing.
#' @param method How the joint proportion affected is divided among stressors:
#' `"proportional"` (in proportion to each stressor's proportion affected) or
#' `"log"` (in proportion to `-log(1 - p)`). See [additive_contribution()].
#' @param xform Increasing function that transforms finite hazard-concentration draws.
#'   The additive functions require `identity`.
#' @param ... Additional arguments passed through to the underlying method,
#' ultimately to [ssdtools::ssd_hc()], [ssdtools::ssd_hp()],
#' [toxval::ecx()] or [toxval::effect_at()] depending on the class of `x`.
#' Arguments of [toxval::ecx()] and [toxval::effect_at()], such as `resolution`
#' and `x_range`, are not passed to an SSD, so one set of arguments can serve a
#' list that mixes SSDs and concentration-response fits.
#' @name params
#'
#' @importFrom utils globalVariables
NULL

# Columns referenced by non-standard evaluation inside dplyr/tidyr pipelines.
# Declared here so R CMD check does not report them as undefined globals; there
# is no runtime effect.
globalVariables(c(
  "additive_proportions", "conc", "est", "estimate", "fact_x", "lcl",
  "proportion", "ucl", "value"
))
