#' Apportion the joint proportion affected among stressors
#'
#' @details
#' Supply each stressor in exactly one of `fixed_conc` and `fixed_prop`,
#' using the same inputs as [additive_hp()]. For a scenario with stressor
#' proportions `p`, Independent Action gives `msPAF = 1 - prod(1 - p)`.
#' Each stressor receives a weight `w[i]`, its percentage contribution is
#' `w[i] / sum(w) * 100`, and its absolute contribution is
#' `percent_contribution[i] / 100 * msPAF`. Absolute contributions sum to the
#' scenario's msPAF.
#'
#' With `method = "proportional"`, the default, `w = p`. With
#' `method = "log"`, `w = -log(1 - p)`. Because `1 - msPAF = prod(1 - p)`,
#' these weights sum to `-log(1 - msPAF)`, so each is the stressor's additive
#' part of the joint effect on that scale. Under the log method, if any
#' stressor in a scenario has `p = 1`, the stressors at 1 share the msPAF
#' equally. The two methods agree
#' closely when the proportions are small. At larger proportions the log
#' method gives a greater share to the stressor with the larger proportion.
#'
#' If every proportion in a scenario is zero, percentage contributions are
#' `NA` and absolute contributions are zero.
#' Hormesis requires no separate handling because [hp_fun()] bounds predicted
#' proportions to \[0, 1\] and supplied proportions must be in the same range.
#'
#' @return A base data frame with one row per scenario per stressor, ordered by
#'   scenario and then by stressor in the order of `x`.
#'   \describe{
#'     \item{`scenario`}{Integer row number of the corresponding [additive_hp()] result.}
#'     \item{`stressor`}{Character stressor name from `x`.}
#'     \item{`conc`}{Stressor concentration as in [additive_hp()], including
#'       `Inf` for a censored concentration-response concentration.}
#'     \item{`proportion`}{Stressor proportion affected used in Independent Action.}
#'     \item{`additive_proportions`}{Scenario msPAF, repeated for each stressor.}
#'     \item{`percent_contribution`}{Stressor contribution as a percentage from 0 to 100.}
#'     \item{`absolute_contribution`}{Stressor contribution on \[0, 1\].}
#'   }
#'
#' @inheritParams params
#'
#' @examples
#' if (requireNamespace("ssddata", quietly = TRUE)) {
#'   fits <- list(
#'     boron = ssdtools::ssd_fit_dists(ssddata::ccme_boron),
#'     cadmium = ssdtools::ssd_fit_dists(ssddata::ccme_cadmium)
#'   )
#'   additive_contribution(fits, fixed_prop = list(boron = 0.2, cadmium = 0.6))
#'   additive_contribution(fits, fixed_prop = list(boron = 0.2, cadmium = 0.6),
#'                         method = "log")
#' }
#'
#' @export
additive_contribution <- function(x, fixed_conc = NA, expand = TRUE, ..., fixed_prop = NA,
                                  method = c("proportional", "log"), xform = identity){
  method <- match.arg(method)
  values <- additive_hp_values(x, fixed_conc, expand, ..., fixed_prop = fixed_prop,
                               xform = xform, .function_name = "additive_contribution")
  proportions <- as.matrix(values$proportions)
  scenario <- rep(seq_len(nrow(proportions)), each = ncol(proportions))
  proportion <- as.vector(t(proportions))
  weights <- proportions
  if(method == "log"){
    weights <- -log1p(-proportions)
    # Stressors at proportion 1 have infinite log weight, so they share the msPAF.
    saturated <- rowSums(proportions == 1) > 0
    weights[saturated, ] <- proportions[saturated, ] == 1
  }
  weight <- as.vector(t(weights))
  total <- rowSums(weights)[scenario]
  ms_paf <- values$additive_proportions[scenario]
  percent <- ifelse(total == 0, NA_real_, weight / total * 100)

  data.frame(
    scenario = scenario,
    stressor = rep(names(x), times = nrow(proportions)),
    conc = as.vector(t(as.matrix(values$concentrations))),
    proportion = proportion,
    additive_proportions = ms_paf,
    percent_contribution = percent,
    absolute_contribution = ifelse(total == 0, 0, percent / 100 * ms_paf)
  )
}
