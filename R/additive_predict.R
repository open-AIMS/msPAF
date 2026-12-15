#' Calculates the additive hazard concentrations of one or more input toxicants
#' across a range of proportions effected.
#'
#' @details
#' This function calculates the additive hazard concentrations, for a give
#' proportion of the community effected or individual species endpoint effect 
#' values across two or more input ssds or concentration-response curves, 
#' as input via a named list.
#'
#' A hazard concentration of a concentration-response fit that is above the
#' highest concentration evaluated is returned as `Inf` (see [hc_fun()]). Such
#' rows are kept, the `censored` column marks them, and one warning names the
#' stressors and proportions affected. Arguments in `...` are passed to
#' [predict_fun()] for every element of `x`.
#' Use the fitted concentration units throughout the grid. The names
#' `additive_proportions` and `censored` are reserved for result columns.
#' 
#' @inheritParams params
#' 
#' @export
additive_predict <- function(x, proportion = 1:99/100, ..., xform = identity){
  if (!identical(xform, identity)) {
    stop("additive_predict() requires concentrations in fitted units. Transform the result after prediction.",
         call. = FALSE)
  }
  if(is.null(names(x)) || anyNA(names(x)) || any(names(x) == "")){
    stop("x must be a named list")
  }
  if (any(names(x) %in% c("additive_proportions", "censored"))) {
    stop("Stressor names cannot be 'additive_proportions' or 'censored'.", call. = FALSE)
  }
  check_one_level(x, "additive_predict")

  pred_vals <- lapply(x, FUN = function(y){
    muffle_mspaf_censoring(predict_fun(y, proportion = proportion, ...))
  })

  prop_vals <- expand.grid(lapply(pred_vals, FUN = function(y){y$proportion}))
  hc_vals <- expand.grid(lapply(pred_vals, FUN = function(y){y$est}))
  additive_proportions <- 1 - apply(1-prop_vals, MARGIN = 1, prod)
  censored <- Reduce(`|`, lapply(hc_vals, is.infinite))

  warn_censored(lapply(pred_vals, function(y) y$proportion[is.infinite(y$est)]),
                at = "proportion(s)",
                action = "They are returned as Inf; see the `censored` column.")
  cbind(hc_vals, additive_proportions, censored)
}
