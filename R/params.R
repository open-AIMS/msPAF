#' Parameter Descriptions for msPAF Functions
#'
#' @param x A named list of ssd's of class "fitdists" as fitted by
#' [ssdtools::ssd_fit_dists()]. Alternatively, a named list of
#' concentration-response fits of class "bnecfit" as fitted by
#' [bayesnec::bnec()].
#' @param conc A names list of numeric vectors of concentrations to calculate
#' the hazard proportions for.
#' @param proportion A numeric vector of proportion values to estimate hazard
#' concentrations for. These are proportion of the community in the case of a
#' fitted ssd, or effect proportions relative to the control in the case of a
#' concentration-response fitted model.
#' @param resolution The number of values over which to find estimates
#' large values will make the estimate more precise but will also be slow to run.
#' @param diff_error Percentage error in estimated additive_proportion affected
#' considered acceptable as a valid HC estimate.
#' @param fixed_conc List of concentrations series to use for additive HC
#' estimation.
#' @param fixed_prop List of fixed proportions, or proportion series to use
#' for additive HC estimation.
#' @param expand Should fixed concentrations be expanded to include all
#' combinations of values supplied, or should these be used as specific
#' combinations only.
#' @param xform Increasing function that transforms finite hazard-concentration draws.
#'   The additive functions require `identity`.
#' @param ... Additional arguments passed through to the underlying method,
#' ultimately to [ssdtools::ssd_hc()], [ssdtools::ssd_hp()] or
#' [toxval::ecx()] depending on the class of `x`.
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
