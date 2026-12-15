#' Extracts the proportion effected given a defined toxicant concentration.
#' 
#' @details
#' This function calculates the proportion effected given a concentration of
#' a toxicant. In the case of an SSD, this returns the proportion of the 
#' community effected. In the case of concentration-response fit, this returns
#' the proportional effect on the endpoint, relative to control.
#' The result has one row per input concentration, in input order, including
#' duplicates.
#'
#' Methods are provided for SSDs of class `fitdists` (ssdtools) and for
#' concentration-response fits of class `bnecfit` (bayesnec), `drc` (drc),
#' `glm` (stats) and `brmsfit` (brms). For the concentration-response classes
#' the effect comes from [toxval::effect_at()] for a decreasing response, the
#' inverse of the [toxval::ecx()] calculation used by [hc_fun()]. The effect
#' is calculated for each posterior draw or bootstrap replicate (each
#' realisation) from that realisation's own control and span, and `est`,
#' `lcl` and `ucl` are the median and the 2.5% and 97.5% quantiles of those
#' effects; `prob_vals` in `...` sets other quantiles. With
#' `type = "absolute"` (the default) the effect is `1 - response / control`;
#' with `type = "relative"` the span is the fitted response range over the
#' concentrations evaluated, passed to toxval as its `"range"` type. Other
#' arguments in `...`, such as `x_range`, `x_control` and `extrapolate`, are
#' passed to `toxval::effect_at()`.
#'
#' For `drc` and `glm` fits toxval draws parametric bootstrap replicates.
#' msPAF passes `seed = 1` unless another `seed` is given, so repeated calls,
#' and calls to [hc_fun()] with the same `seed` and `n_boot`, use the same
#' replicates. For `glm` and `brmsfit` fits the concentration variable `x_var`
#' is taken from the fit where it has one candidate, and must otherwise be
#' supplied.
#'
#' Proportions are bounded to \[0, 1\], the range the Independent Action
#' equation requires (Negri et al. 2020). A value below 0, from a response
#' above the control as under hormesis, is set to 0. A value above 1 is set to
#' 1; under `type = "absolute"` a median above 1 means the predicted response
#' is below zero, and a warning is given. A concentration below the control
#' concentration has an effect of 0. A concentration above the highest
#' concentration evaluated returns `NA`, with a warning, unless `extrapolate`
#' extends the range.
#'
#' The classes `bayesnecgroupfit`, `bayesnechurdlefit` and `bayesnecjointfit`
#' contain more than one curve and are not supported, nor is a fit with more
#' than one group or response.
#'
#' @references
#' Negri, A.P., Smith, R.A., King, O., Frangos, J., Warne, M.St.J. and
#' Uthicke, S. (2020). Adjusting tropical marine water quality guideline values
#' for elevated ocean temperatures. *Environmental Science & Technology*,
#' 54(2), 1102-1110. \doi{10.1021/acs.est.9b05961}
#'
#' @inheritParams params
#' 
#' @importFrom ssdtools ssd_hp
#' @importFrom tibble tibble
#' @importFrom toxval effect_at toxval_predict
#'
#' @export
hp_fun <- function(x, conc, ...){
  UseMethod("hp_fun")
}

#' @noRd
#'
#' @export
hp_fun.fitdists <- function(x, conc, ...){
  # Without proportion = TRUE, ssd_hp() returns percentages (0-100), and the
  # additive_*() functions need proportions on [0, 1].
  do.call(ssd_hp, c(list(x, conc = conc, proportion = TRUE), ssd_dots(...)))
}

#' @noRd
#'
#' @export
hp_fun.bnecfit <- function(x, conc, type = "absolute", ...){
  chk_bnec_class(x)
  hp_toxval(x, conc, type, ...)
}

#' @noRd
#'
#' @export
hp_fun.drc <- function(x, conc, type = "absolute", ..., seed = 1L){
  hp_toxval(x, conc, type, ..., seed = seed)
}

#' @noRd
#'
#' @export
hp_fun.glm <- function(x, conc, type = "absolute", ..., x_var = fitted_x_var(x), seed = 1L){
  hp_toxval(x, conc, type, ..., x_var = x_var, seed = seed)
}

#' @noRd
#'
#' @export
hp_fun.brmsfit <- function(x, conc, type = "absolute", ..., x_var = fitted_x_var(x)){
  hp_toxval(x, conc, type, ..., x_var = x_var)
}

#' Proportion affected at supplied concentrations from `toxval::effect_at()`
#'
#' @param x A concentration-response fit accepted by `toxval::effect_at()`.
#' @param conc A numeric vector of finite concentrations.
#' @param type `"absolute"` or `"relative"`.
#' @param ... Passed to `toxval::effect_at()`, and its prediction arguments to
#'   `toxval::toxval_predict()` to find the control concentration.
#' @return A tibble with columns `conc`, `lcl`, `est` and `ucl`, one row per
#'   element of `conc`, with proportions bounded to \[0, 1\].
#' @noRd
hp_toxval <- function(x, conc, type = "absolute", ...){
  type <- match.arg(type, c("absolute", "relative"))
  # toxval 2.0.0 calls the span that msPAF names "relative" "range".
  effect_type <- if (type == "relative") "range" else type

  # toxval::effect_at() returns effects as proportions of the span, not
  # percentages, so no conversion is needed.
  vals <- muffle_toxval_range(effect_at(x, x = conc, type = effect_type, ...))
  vals <- vals[vals$direction == "decreasing", , drop = FALSE]
  curve_cols <- intersect(c("group", "response"), names(vals))
  if (length(curve_cols) && nrow(unique(as.data.frame(vals)[curve_cols])) > 1L) {
    stop("hp_fun() requires one concentration-response curve per fit. ",
         "Supply a single curve or pool the groups.", call. = FALSE)
  }
  out <- tibble(conc = conc, lcl = vals$conf.low, est = vals$estimate,
                ucl = vals$conf.high)
  bounds <- c("lcl", "est", "ucl")

  # effect_at() gives NA below the control and above the evaluated range, and
  # names neither, so read the range from a two-point prediction.
  undefined <- is.na(out$est)
  if (any(undefined)) {
    grid <- toxval_range(x, ...)
    below <- undefined & conc < grid[1]
    out[below, bounds] <- 0
    above <- undefined & conc > grid[2]
    warn_undefined_effect(conc[above], conc[undefined & !below & !above])
  }
  partial <- vals$excluded > 0 & vals$excluded < 1
  if (any(partial)) {
    warning("The effect is undefined for up to ",
            signif(100 * max(vals$excluded[partial]), 3),
            "% of realisations at concentration(s) ",
            paste(signif(conc[partial], 4), collapse = ", "),
            "; their quantiles use the remaining realisations.", call. = FALSE)
  }

  n_below_zero <- sum(out$est > 1, na.rm = TRUE)
  if(type == "absolute" && n_below_zero > 0) {
    warning("The median predicted response is below zero at ", n_below_zero,
            " concentration(s), giving a proportion affected above 1; set to 1. ",
            "A model whose response cannot fall below zero may suit these data better.",
            call. = FALSE)
  }

  # additive_*() apply 1 - prod(1 - p), which needs p on [0, 1].
  out[bounds] <- lapply(out[bounds], function(p) pmin(pmax(p, 0), 1))
  out
}

#' Lowest and highest concentrations toxval evaluates for a fit
#'
#' Predicts on a two-point grid with the prediction arguments in `...`.
#' `extrapolate` is dropped, so the upper limit is that of the original range.
#'
#' @param x A concentration-response fit accepted by `toxval::toxval_predict()`.
#' @param ... Arguments given to `toxval::effect_at()`.
#' @return A numeric vector: the control concentration and the upper limit.
#' @noRd
toxval_range <- function(x, ...){
  dots <- list(...)
  keep <- c("x_var", "group_var", "x_range", "x_control", "n_boot", "seed",
            "asymptote", "dpar")
  pred <- do.call(toxval_predict,
                  c(list(x), dots[intersect(names(dots), keep)], resolution = 2))
  c(pred$meta$x_control[1], max(unlist(pred$meta$x_range)))
}

#' Warn that no effect is defined at some concentrations
#'
#' @param above Concentrations above the highest concentration evaluated.
#' @param other Other concentrations at which every realisation is undefined.
#' @return `NULL`, invisibly.
#' @noRd
warn_undefined_effect <- function(above, other){
  fmt <- function(z) paste(signif(sort(unique(z)), 4), collapse = ", ")
  msg <- c(
    if (length(above)) paste0(
      "Concentration(s) ", fmt(above), " are above the highest concentration ",
      "evaluated and return NA; see `extrapolate` in toxval::effect_at()."),
    if (length(other)) paste0(
      "The effect is undefined for every realisation at concentration(s) ",
      fmt(other), ", which return NA.")
  )
  if (length(msg)) {
    warning(paste(msg, collapse = " "), call. = FALSE)
  }
  invisible(NULL)
}

#' Evaluate a call to `toxval::effect_at()`, muffling its range warning
#'
#' toxval's warning has no condition class, so its text is matched.
#' [hp_fun()] gives its own warning naming the concentrations.
#'
#' @param expr A call to `toxval::effect_at()`.
#' @return The value of `expr`.
#' @noRd
muffle_toxval_range <- function(expr){
  withCallingHandlers(expr, warning = function(w) {
    if (grepl("exceed an evaluated range and return NA", conditionMessage(w),
              fixed = TRUE)) {
      invokeRestart("muffleWarning")
    }
  })
}
