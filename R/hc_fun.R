#' Hazard concentration at a given proportion affected
#'
#' @details
#' For an SSD this is the concentration at which the given fraction of the
#' community is affected. For a concentration-response fit it is the
#' concentration at which the endpoint is affected by the given proportion,
#' relative to the control.
#'
#' Methods are provided for SSDs of class `fitdists` (ssdtools) and for
#' concentration-response fits of class `bnecfit` (bayesnec), `drc` (drc),
#' `glm` (stats) and `brmsfit` (brms). For the concentration-response classes
#' the hazard concentration is the ECx from [toxval::ecx()] for a decreasing
#' response. toxval computes the ECx of each posterior draw or bootstrap
#' replicate (each realisation) from that realisation's own control and span,
#' and `est`, `lcl` and `ucl` are the median and the 2.5% and 97.5% quantiles
#' of those ECx values; the argument `prob_vals` sets other quantiles. With
#' `type = "absolute"` (the default) or `type = "relative"` the proportion is
#' taken of the control response or the fitted response range, respectively.
#' `"relative"` is passed to `toxval::ecx()` as its `"range"` type. [hp_fun()]
#' uses the same realisations and spans, through [toxval::effect_at()].
#'
#' For `drc` and `glm` fits toxval draws parametric bootstrap replicates.
#' msPAF passes `seed = 1` unless another `seed` is given, so that repeated
#' calls return the same values; `n_boot` sets the number of replicates
#' (toxval's default is 1,000). For `glm` and `brmsfit` fits the concentration
#' variable `x_var` is taken from the fit where it has one candidate, and must
#' otherwise be supplied.
#'
#' A realisation whose curve has no ECx for the target within the
#' concentrations evaluated is censored. Where the median or a limit is a
#' censored realisation, it is returned as `Inf` rather than as the highest
#' concentration evaluated, with a warning, and the `censored` column gives the
#' share of realisations censored. Other arguments in `...`, such as `x_range`
#' and `extrapolate`, are passed to `toxval::ecx()`.
#' The optional `xform` function must map finite draws to finite values in
#' increasing order. Summary quantiles are computed on the transformed scale,
#' with censored draws ranked above finite concentrations. Results with
#' left-censored draws are unsupported.
#'
#' This function requires a single curve. Use [additive_hc()], or
#' [additive_predict()] for a grid, to treat each level of a grouped or joint
#' bayesnec fit as a separate stressor. A `bnec_hurdle()` fit gives its
#' combined endpoint, and `which` is refused.
#'
# Keep params_dispatch above params: roxygen2 fills x from the first tag.
#' @inheritParams params_dispatch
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
                           prob_vals = c(0.5, 0.025, 0.975), ..., xform = identity){
  chk_bnec_class(x)
  hc_toxval(x, proportion, type = type, prob_vals = prob_vals, ..., xform = xform)
}

#' @noRd
#'
#' @export
hc_fun.drc <- function(x, proportion, type = "absolute",
                       prob_vals = c(0.5, 0.025, 0.975), ..., xform = identity,
                       seed = 1L){
  hc_toxval(x, proportion, type = type, prob_vals = prob_vals, ..., xform = xform,
            seed = seed)
}

#' @noRd
#'
#' @export
hc_fun.glm <- function(x, proportion, type = "absolute",
                       prob_vals = c(0.5, 0.025, 0.975), ..., xform = identity,
                       x_var = fitted_x_var(x), seed = 1L){
  hc_toxval(x, proportion, type = type, prob_vals = prob_vals, ..., xform = xform,
            x_var = x_var, seed = seed)
}

#' @noRd
#'
#' @export
hc_fun.brmsfit <- function(x, proportion, type = "absolute",
                           prob_vals = c(0.5, 0.025, 0.975), ..., xform = identity,
                           x_var = fitted_x_var(x)){
  hc_toxval(x, proportion, type = type, prob_vals = prob_vals, ..., xform = xform,
            x_var = x_var)
}

#' Hazard concentrations from `toxval::ecx()`
#'
#' @param x A concentration-response fit accepted by `toxval::ecx()`.
#' @param proportion Proportions on \[0, 1\].
#' @param type `"absolute"` or `"relative"`.
#' @param prob_vals The central, lower and upper quantiles.
#' @param ... Passed to `toxval::ecx()`.
#' @param xform An increasing function applied to finite draws.
#' @return A tibble with columns `proportion`, `est`, `lcl`, `ucl` and
#'   `censored`.
#' @noRd
hc_toxval <- function(x, proportion, type = "absolute",
                      prob_vals = c(0.5, 0.025, 0.975), ..., xform = identity){
  type <- match.arg(type, c("absolute", "relative"))
  if (!is.function(xform)) {
    stop("xform must be a function.", call. = FALSE)
  }
  # toxval 2.0.0 calls the span that hp_fun() names "relative" "range".
  ecx_type <- if (type == "relative") "range" else type

  # toxval::ecx() takes proportion on [0, 1], not a percentage.
  vals <- muffle_toxval_censoring(
    do.call(stressor_metric,
            c(list(ecx, x, proportion = proportion, type = ecx_type,
                   prob_vals = prob_vals, draws = TRUE, xform = identity),
              list(...), hurdle_which(x, ...)))
  )
  vals <- vals[vals$direction == "decreasing", , drop = FALSE]
  curve_cols <- intersect(c("group", "response"), names(vals))
  if (length(curve_cols) && nrow(unique(as.data.frame(vals)[curve_cols])) > 1L) {
    stop("hc_fun() requires one ECx curve per fit. Supply a single curve or pool the groups.",
         call. = FALSE)
  }

  out <- tibble(proportion = vals$proportion, est = vals$estimate,
                lcl = vals$conf.low, ucl = vals$conf.high)
  # toxval returns a quantile among censored draws as the highest concentration
  # evaluated, so read censoring from the draws, where a censored draw is Inf.
  draw_vals <- lapply(vals$draws, function(d) d$value.draw)
  out$censored <- vapply(draw_vals, function(d) mean(d %in% Inf), numeric(1))
  limits <- c("est", "lcl", "ucl")
  transform <- !identical(xform, identity)
  for (i in seq_along(draw_vals)) {
    d <- draw_vals[[i]][!is.na(draw_vals[[i]])]
    if (any(d == -Inf)) {
      stop("hc_fun() requires ECx draws without left censoring.", call. = FALSE)
    }
    censored_draws <- d == Inf
    has_censoring <- any(censored_draws)
    if (!length(d) || (!transform && !has_censoring)) next
    if (transform && any(!censored_draws)) {
      finite <- sort(unique(d[!censored_draws]))
      mapped <- xform(finite)
      if (!is.numeric(mapped) || is.complex(mapped) ||
          length(mapped) != length(finite) || any(!is.finite(mapped)) ||
          is.unsorted(mapped)) {
        stop("xform must map finite concentrations to finite values in increasing order.",
             call. = FALSE)
      }
      d[!censored_draws] <- mapped[match(d[!censored_draws], finite)]
    }
    q <- quantile(d, prob_vals, names = FALSE, type = if (has_censoring) 1 else 7)
    if (transform) {
      out[i, limits] <- as.list(q)
    } else {
      out[i, limits[q == Inf]] <- Inf
    }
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

#' Refuse a bnecfit that contains the curves of several stressors
#'
#' A `bayesnechurdlefit` passes: it describes one stressor in two parts, and
#' toxval derives one combined curve from them.
#'
#' @param x A `bnecfit`.
#' @return `x`, invisibly, or an error naming the class.
#' @noRd
chk_bnec_class <- function(x){
  unsupported <- c("bayesnecgroupfit", "bayesnecjointfit")
  cls <- intersect(class(x), unsupported)
  if (length(cls)) {
    stop("x is a ", cls[1], ". This method requires a single curve. Supply a ",
         "bayesnecfit or bayesmanecfit, or give the fit to an additive function ",
         "in a named list, which takes each fitted level as a stressor.",
         call. = FALSE)
  }
  invisible(x)
}

#' The toxval endpoint argument for a hurdle fit
#'
#' msPAF reads the combined endpoint of a `bnec_hurdle()` fit, so a `which`
#' from the caller would make the forward and inverse calculations measure
#' different endpoints. Pass `which` rather than relying on toxval's default,
#' so that both take the combined curve whatever that default becomes.
#'
#' @param x A fit.
#' @param ... Arguments the caller is passing to toxval.
#' @return A list with `which` for a hurdle fit, otherwise empty.
#' @noRd
hurdle_which <- function(x, ...){
  if (!inherits(x, "bayesnechurdlefit")) {
    return(list())
  }
  if ("which" %in% ...names()) {
    stop("which selects one part of a hurdle fit, and msPAF reads the combined ",
         "endpoint. For one part, supply it as a stressor of its own: ",
         "fit$survival or fit$growth.", call. = FALSE)
  }
  list(which = "combined")
}

#' Whether a fit is a concentration-response class handled through toxval
#'
#' @param x A fit.
#' @return A flag.
#' @noRd
is_toxval_fit <- function(x){
  inherits(x, c("bnecfit", "drc", "glm", "brmsfit"))
}

#' Refuse a list that mixes SSDs with concentration-response fits
#'
#' Independent Action multiplies proportions of one kind, so the additive
#' functions take SSDs only or concentration-response fits only.
#'
#' @param x A named list of fits.
#' @param .function_name The public function name, for the error.
#' @return `x`, invisibly, or an error.
#' @noRd
check_one_level <- function(x, .function_name){
  ssd <- vapply(x, inherits, logical(1), what = "fitdists")
  cr <- vapply(x, is_toxval_fit, logical(1))
  if (any(ssd) && any(cr)) {
    stop(.function_name, "(): x mixes species sensitivity distributions (",
         paste(names(x)[ssd], collapse = ", "), ") with concentration-response fits (",
         paste(names(x)[cr], collapse = ", "), "). Independent Action combines ",
         "proportions of one kind: the fraction of species affected for an SSD, or the ",
         "effect on one species' endpoint for a concentration-response fit.",
         call. = FALSE)
  }
  invisible(x)
}

#' The concentration variable of a `glm` or `brmsfit`
#'
#' For a `glm`, the candidates are the variables on the right of the formula.
#' For a `brmsfit`, they are the data columns not named on the left of its
#' formula, because a non-linear formula also names its parameters.
#'
#' @param x A `glm` or `brmsfit`.
#' @return The name of the only candidate, or an error asking for `x_var`.
#' @importFrom stats delete.response terms
#' @noRd
fitted_x_var <- function(x){
  if (inherits(x, "brmsfit")) {
    f <- x$formula$formula
    lhs <- if (inherits(f, "formula") && length(f) == 3L) all.vars(f[[2]]) else character()
    vars <- setdiff(names(x$data), lhs)
  } else {
    vars <- all.vars(delete.response(terms(x)))
  }
  if (length(vars) != 1L) {
    stop("Supply x_var, the concentration variable: the ", class(x)[1],
         " has ", if (length(vars)) paste0("candidates ", paste(vars, collapse = ", "))
         else "no candidate", ".", call. = FALSE)
  }
  vars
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
