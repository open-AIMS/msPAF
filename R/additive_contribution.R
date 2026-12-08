#' Apportion the joint proportion affected among stressors
#'
#' @details
#' Supply each stressor in exactly one of `fixed_conc` and `fixed_prop`,
#' using the same inputs as [additive_hp()]. For a scenario with stressor
#' proportions `p`, Independent Action gives `msPAF = 1 - prod(1 - p)`.
#' For stressor `i`, the percentage contribution is `p[i] / sum(p) * 100`
#' and the absolute contribution is `percent_contribution[i] / 100 * msPAF`.
#' Absolute contributions sum to the scenario's msPAF.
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
#'       `Inf` for a censored `bnecfit` concentration.}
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
#' }
#'
#' @export
additive_contribution <- function(x, fixed_conc = NA, expand = TRUE, ..., fixed_prop = NA, xform = identity){
  values <- additive_hp_values(x, fixed_conc, expand, ..., fixed_prop = fixed_prop,
                               xform = xform, .function_name = "additive_contribution")
  proportions <- as.matrix(values$proportions)
  scenario <- rep(seq_len(nrow(proportions)), each = ncol(proportions))
  proportion <- as.vector(t(proportions))
  total <- rowSums(proportions)[scenario]
  ms_paf <- values$additive_proportions[scenario]
  percent <- ifelse(total == 0, NA_real_, proportion / total * 100)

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
