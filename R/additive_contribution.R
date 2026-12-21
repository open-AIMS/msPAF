#' Contributions of each stressor to the joint proportion affected
#'
#' @details
#' Supply each stressor in exactly one of `fixed_conc` and `fixed_prop`,
#' using the same inputs as [additive_hp()]. For a scenario with stressor
#' proportions `p`, Independent Action gives `msPAF = 1 - prod(1 - p)`.
#' Each stressor has a weight `w[i]`, its relative contribution is
#' `w[i] / sum(w) * 100`, and its absolute contribution is
#' `relative_contribution[i] / 100 * msPAF`. Absolute contributions sum to the
#' scenario's msPAF.
#'
#' With `method = "proportional"`, the default, `w = p`: each stressor's
#' proportion affected is divided by the sum of the stressors' proportions, not
#' by the msPAF, which is smaller than that sum whenever two or more
#' proportions are above zero. This is the per cent relative contribution of
#' Warne et al. (2020). With
#' `method = "log"`, `w = -log(1 - p)`. Because `1 - msPAF = prod(1 - p)`,
#' these weights sum to `-log(1 - msPAF)`, so each is the stressor's additive
#' part of the joint effect on that scale. Under the log method, if any
#' stressor in a scenario has `p = 1`, the stressors at 1 share the msPAF
#' equally. The two methods agree
#' closely when the proportions are small. At larger proportions the log
#' method gives a greater share to the stressor with the larger proportion.
#'
#' Under `model = "ca"` the weight of stressor `i` is its toxic unit
#' `C_i / HC_p,i` at the scenario's joint proportion affected `p`, and `msPAF`
#' is that `p`. The weights sum to 1 by construction, because `p` is the
#' proportion at which they do, so each relative contribution is the stressor's
#' toxic unit as a percentage. `method` divides the joint proportion under
#' Independent Action only and is refused here.
#'
#' If every proportion in a scenario is zero, relative contributions are
#' `NA` and absolute contributions are zero, and so they are under
#' `model = "ca"` where every toxic unit is zero.
#' Hormesis requires no separate handling because [hp_fun()] bounds predicted
#' proportions to \[0, 1\] and supplied proportions must be in the same range.
#'
#' This function does not compute intervals, and it rejects `ci`, `level` and
#' `nboot`. The relative contributions computed from one posterior or bootstrap
#' draw sum to 100%, but limits taken separately for each stressor across draws
#' do not: the lower limits sum to less than 100% and the upper limits to more.
#' Use [additive_hp()] with `ci = TRUE` for limits on the msPAF itself.
#'
#' @references
#' Warne, M.St.J., Neelamraju, C., Strauss, J., Smith, R.A., Turner, R.D.R.
#' and Mann, R.M. (2020). *Development of a method for estimating the toxicity
#' of pesticide mixtures and a Pesticide Risk Baseline for the Reef 2050 Water
#' Quality Improvement Plan*. Department of Environment and Science, Queensland
#' Government, Brisbane.
#'
#' @return A base data frame with one row per scenario per stressor, ordered by
#'   scenario and then by stressor in the order of `x`.
#'   \describe{
#'     \item{`scenario`}{Integer row number of the corresponding [additive_hp()] result.}
#'     \item{`stressor`}{Character stressor name from `x`.}
#'     \item{`conc`}{Stressor concentration as in [additive_hp()], including
#'       `Inf` for a censored concentration-response concentration.}
#'     \item{`proportion`}{Stressor proportion affected. Under `model = "ia"`
#'       this is the weight; under `model = "ca"` it is reported but not used.}
#'     \item{`additive_proportions`}{Scenario msPAF, repeated for each stressor.}
#'     \item{`relative_contribution`}{Stressor share of the summed weights, as a
#'       percentage from 0 to 100.}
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
#'   additive_contribution(fits, fixed_conc = list(boron = 1, cadmium = 0.1),
#'                         model = "ca")
#' }
#'
#' @export
additive_contribution <- function(x, fixed_conc = NA, expand = TRUE, ..., fixed_prop = NA,
                                  model = c("ia", "ca"),
                                  method = c("proportional", "log"), xform = identity){
  model <- match.arg(model)
  if(model == "ca" && !missing(method)){
    stop("method divides the joint proportion affected under Independent Action. ",
         "Under concentration addition each stressor's contribution is its toxic ",
         "unit as a share of the sum, and there is no choice to make.",
         call. = FALSE)
  }
  method <- match.arg(method)
  if(any(c("ci", "level", "nboot") %in% ...names())){
    stop("additive_contribution() does not compute intervals.", call. = FALSE)
  }
  x <- expand_stressor_levels(x, "additive_contribution")
  values <- additive_hp_values(x, fixed_conc, expand, ..., fixed_prop = fixed_prop,
                               model = model, xform = xform, .report_proportions = TRUE,
                               .function_name = "additive_contribution")
  proportions <- as.matrix(values$proportions)
  scenario <- rep(seq_len(nrow(proportions)), each = ncol(proportions))
  proportion <- as.vector(t(proportions))
  weights <- proportions
  if(model == "ca"){
    weights <- ca_weights(values$concentrations, values$additive_proportions, x, ...)
  } else if(method == "log"){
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
    relative_contribution = percent,
    absolute_contribution = ifelse(total == 0, 0, percent / 100 * ms_paf)
  )
}
