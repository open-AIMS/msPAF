#' Extracts the hazard concentration given the proportion effected.
#'
#' @details
#' This function calculates the hazard concentration, given a desired
#' proportion of the community effected or individual species endpoint effect.
#'
#' For a concentration-response fit of class `bnecfit`, the hazard
#' concentration is the ECx from [toxval::ecx()] for a decreasing response,
#' and `est`, `lcl` and `ucl` are the median and the 2.5% and 97.5% quantiles
#' of its posterior draws; the argument `prob_vals` sets other quantiles. With
#' `type = "absolute"` (the default) or `type = "relative"` the proportion is
#' taken of the same quantities as in [hp_fun()]; `"relative"` is passed to
#' `toxval::ecx()` as its `"range"` type. The classes `bayesnecgroupfit`,
#' `bayesnechurdlefit` and `bayesnecjointfit` are not supported.
#'
#' A draw whose curve has no ECx for the target within the
#' concentrations evaluated is censored. Where the median or a limit is a
#' censored draw, it is returned as `Inf` rather than as the highest
#' concentration evaluated, with a warning, and the `censored` column gives the
#' share of draws censored. Other arguments in `...`, such as `x_range` or
#' `extrapolate`, are passed to `toxval::ecx()`.
#'
#' @inheritParams params
#'
#' @importFrom ssdtools ssd_hc
#' @importFrom stats quantile
#' @importFrom tibble tibble
#' @importFrom toxval ecx
#'
#' @export
hc_fun <- function(x, proportion, ...){
  UseMethod("hc_fun")
}

#' @noRd
#'
#' @export
hc_fun.fitdists <- function(x, proportion, ...){
  ssd_hc(x, proportion = proportion, ...)
}

#' @noRd
#'
#' @export
hc_fun.bnecfit <- function(x, proportion, type = "absolute",
                           prob_vals = c(0.5, 0.025, 0.975), ...){
  chk_bnec_class(x)
  type <- match.arg(type, c("absolute", "relative"))
  # toxval 2.0.0 calls the span that hp_fun() names "relative" "range".
  ecx_type <- if (type == "relative") "range" else type

  # toxval::ecx() takes proportion on [0, 1], not a percentage.
  vals <- muffle_toxval_censoring(
    ecx(x, proportion = proportion, type = ecx_type, prob_vals = prob_vals,
        draws = TRUE, ...)
  )
  vals <- vals[vals$direction == "decreasing", , drop = FALSE]

  out <- tibble(proportion = vals$proportion, est = vals$estimate,
                lcl = vals$conf.low, ucl = vals$conf.high)
  # toxval returns a quantile among censored draws as the highest concentration
  # evaluated, so read censoring from the draws, where a censored draw is Inf.
  draw_vals <- lapply(vals$draws, function(d) d$value.draw)
  out$censored <- vapply(draw_vals, function(d) mean(is.infinite(d)), numeric(1))
  limits <- c("est", "lcl", "ucl")
  for (i in seq_along(draw_vals)) {
    d <- draw_vals[[i]][!is.na(draw_vals[[i]])]
    if (!any(is.infinite(d))) next
    q <- quantile(d, prob_vals, names = FALSE, type = 1)
    out[i, limits[is.infinite(q)]] <- Inf
  }

  censored <- is.infinite(out$est) | is.infinite(out$lcl) | is.infinite(out$ucl)
  if (any(censored)) {
    warning(warningCondition(paste0(
      "The hazard concentration or a limit is above the highest ",
      "concentration evaluated at proportion(s) ",
      paste(signif(out$proportion[censored], 4), collapse = ", "),
      " and is returned as Inf; see the `censored` column."),
      class = "mspaf_censored"))
  }
  out
}

#' Refuse a bnecfit that does not contain one concentration-response curve
#'
#' @param x A `bnecfit`.
#' @return `x`, invisibly, or an error naming the class.
#' @noRd
chk_bnec_class <- function(x){
  unsupported <- c("bayesnecgroupfit", "bayesnechurdlefit", "bayesnecjointfit")
  cls <- intersect(class(x), unsupported)
  if (length(cls)) {
    stop("x is a ", cls[1], ", which msPAF does not support; supply a ",
         "bayesnecfit or bayesmanecfit.", call. = FALSE)
  }
  invisible(x)
}

#' Evaluate a call to `toxval::ecx()`, muffling its warning on censored draws
#'
#' toxval's warning has no condition class, so its text is matched. Under
#' toxval `main` one warning covers excluded draws as well, and is kept when it
#' lists any.
#'
#' @param expr A call to `toxval::ecx()`.
#' @return The value of `expr`.
#' @noRd
muffle_toxval_censoring <- function(expr){
  withCallingHandlers(expr, warning = function(w) {
    msg <- conditionMessage(w)
    lines <- strsplit(msg, "\n", fixed = TRUE)[[1]]
    if (grepl("no crossing within the evaluated range", msg, fixed = TRUE)) {
      if (!any(grepl("excluded", lines[-1], fixed = TRUE))) {
        invokeRestart("muffleWarning")
      }
      return()
    }
    censoring <- grepl("did not cross within that range", lines, fixed = TRUE)
    if (any(censoring)) {
      if (!all(censoring)) {
        warning(paste(lines[!censoring], collapse = "\n"), call. = FALSE)
      }
      invokeRestart("muffleWarning")
    }
  })
}

#' Evaluate an expression, muffling msPAF's warnings on censored estimates
#'
#' @param expr A call to [predict_fun()] or [hc_fun()].
#' @return The value of `expr`.
#' @noRd
muffle_mspaf_censoring <- function(expr){
  withCallingHandlers(expr, mspaf_censored = function(w) {
    invokeRestart("muffleWarning")
  })
}

#' Warn once that hazard concentrations were censored
#'
#' @param censored A named list, one element per stressor, of the proportions
#'   at which its hazard concentration was `Inf`.
#' @param at A label for those proportions.
#' @param action A sentence saying what was done with the censored values.
#' @return `NULL`, invisibly.
#' @noRd
warn_censored <- function(censored, at, action){
  censored <- censored[lengths(censored) > 0]
  if (!length(censored)) {
    return(invisible(NULL))
  }
  where <- vapply(names(censored), function(k) {
    paste0(k, " at ", at, " ",
           paste(signif(sort(unique(censored[[k]])), 4), collapse = ", "))
  }, character(1))
  warning(warningCondition(paste0(
    "Hazard concentrations are above the highest concentration evaluated for ",
    paste(where, collapse = "; "), ". ", action),
    class = "mspaf_censored"))
  invisible(NULL)
}
