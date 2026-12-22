#' Predict concentrations and proportions for fixed stressors
#'
#' @param x A named list of fits.
#' @param fixed_conc,fixed_prop Named lists of fixed values.
#' @param ... Passed to [hp_fun()] or [predict_fun()].
#' @param use_supplied_proportions Use the input proportions in their original
#'   order and report zero concentration at zero effect.
#' @param need_proportions Predict the proportion affected at each fixed
#'   concentration. Concentration addition does not use it, and predicting it
#'   adds one [hp_fun()] call on every fit.
#' @return A named list of data frames with columns `proportion` and `est`.
#'   For a stressor in both lists, proportion-fixed rows come first.
#' @importFrom dplyr bind_rows
#' @importFrom stats setNames
#' @noRd
fixed_values <- function(x, fixed_conc, fixed_prop, ..., use_supplied_proportions = FALSE,
                         need_proportions = TRUE){
  by_conc <- lapply(setNames(nm = names(fixed_conc)), function(k){
    conc <- fixed_conc[[k]]
    proportion <- if (need_proportions) {
      hp_fun(x[[k]], conc = conc, ...)$est
    } else {
      rep(NA_real_, length(conc))
    }
    data.frame(proportion = proportion, est = conc)
  })

  keys <- union(names(fixed_prop), names(fixed_conc))
  lapply(setNames(nm = keys), function(k){
    if(!k %in% names(fixed_prop)){
      return(by_conc[[k]])
    }
    fit <- x[[k]]
    p <- fixed_prop[[k]]
    if(use_supplied_proportions){
      is_toxval <- is_toxval_fit(fit)
      if(is_toxval){
        chk_bnec_class(fit)
      }
      est <- numeric(length(p))
      # toxval requires positive proportions, so handle zero effect directly.
      evaluate <- p != 0 | !is_toxval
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
