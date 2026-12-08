#' Predict concentrations and proportions for fixed stressors
#'
#' @param x A named list of fits.
#' @param fixed_conc,fixed_prop Named lists of fixed values.
#' @param ... Passed to [hp_fun()] or [predict_fun()].
#' @param use_supplied_proportions Use the input proportions in their original
#'   order and report zero concentration at zero effect.
#' @return A named list of data frames with columns `proportion` and `est`.
#'   For a stressor in both lists, proportion-fixed rows come first.
#' @importFrom dplyr bind_rows
#' @importFrom stats setNames
#' @noRd
fixed_values <- function(x, fixed_conc, fixed_prop, ..., use_supplied_proportions = FALSE){
  bnec_conc <- vapply(x[names(fixed_conc)], inherits, logical(1), "bnecfit")
  bnec_prop <- vapply(x[names(fixed_prop)], inherits, logical(1), "bnecfit")
  # Match the effect scale when combining Bayesian predictions in both directions.
  if (any(bnec_conc) && (!use_supplied_proportions || any(bnec_prop))) {
    options <- list(...)
    if (!is.null(options$x_control) && !identical(options$x_control, "own")) {
      stop("With a bnecfit in fixed_conc, use the default x_control.", call. = FALSE)
    }
    effect_type <- function(type = "absolute", ...){
      match.arg(type, c("absolute", "relative"))
    }
    type <- effect_type(...)
    if (!is.null(options$x_range) && type == "relative") {
      stop("With a bnecfit in fixed_conc and type = 'relative', use the default x_range.",
           call. = FALSE)
    }
  }

  by_conc <- lapply(setNames(nm = names(fixed_conc)), function(k){
    conc <- fixed_conc[[k]]
    data.frame(proportion = hp_fun(x[[k]], conc = conc, ...)$est, est = conc)
  })

  keys <- union(names(fixed_prop), names(fixed_conc))
  lapply(setNames(nm = keys), function(k){
    if(!k %in% names(fixed_prop)){
      return(by_conc[[k]])
    }
    fit <- x[[k]]
    p <- fixed_prop[[k]]
    if(use_supplied_proportions){
      is_bnec <- inherits(fit, "bnecfit")
      if(is_bnec){
        chk_bnec_class(fit)
      }
      est <- numeric(length(p))
      # toxval requires positive proportions, so handle zero effect directly.
      evaluate <- p != 0 | !is_bnec
      if(any(evaluate)){
        pred <- muffle_mspaf_censoring(predict_fun(fit, proportion = p[evaluate], ...))
        est[evaluate] <- pred$est[match(p[evaluate], pred$proportion)]
      }
      est[p == 0] <- 0
      pred <- data.frame(proportion = p, est = est)
    } else {
      pred <- muffle_mspaf_censoring(predict_fun(fit, proportion = p, ...))
    }
    bind_rows(pred[c("proportion", "est")], by_conc[[k]])
  })
}
