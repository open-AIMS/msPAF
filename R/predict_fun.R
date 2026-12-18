#' Extracts the hazard concentration given the proportion effect
#'
#' @details
#' For an SSD of class `fitdists` this calls the `predict()` method of
#' ssdtools. For a concentration-response fit of class `bnecfit`, `drc`, `glm`
#' or `brmsfit` it returns the result of [hc_fun()], which takes the ECx from
#' [toxval::ecx()].
#'
#' This function requires a single curve. Use [additive_predict()] to treat
#' each level of a grouped or joint bayesnec fit as a separate stressor.
#' Hurdle fits are unsupported.
#'
# Keep params_dispatch above params: roxygen2 fills x from the first tag.
#' @inheritParams params_dispatch
#' @inheritParams params
#' 
#' @importFrom ssdtools predict
#' 
#' @export
predict_fun <- function(x, proportion, ...){
  UseMethod("predict_fun")
}

#' @noRd
#'
#' @export
predict_fun.fitdists <- function(x, proportion, ...){
  predict(x, proportion = proportion, ...)
}

#' @noRd
#'
#' @export
predict_fun.bnecfit <- function(x, proportion, ...){
  hc_fun(x, proportion = proportion, ...)
}

#' @noRd
#'
#' @export
predict_fun.drc <- function(x, proportion, ...){
  hc_fun(x, proportion = proportion, ...)
}

#' @noRd
#'
#' @export
predict_fun.glm <- function(x, proportion, ...){
  hc_fun(x, proportion = proportion, ...)
}

#' @noRd
#'
#' @export
predict_fun.brmsfit <- function(x, proportion, ...){
  hc_fun(x, proportion = proportion, ...)
}
