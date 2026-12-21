#' Joint proportion affected under the chosen mixture model
#'
#' The one place the mixture equation is evaluated. `additive_predict()` and
#' `additive_hp()` each assemble both inputs and then call this. Independent
#' Action reads the proportions and ignores the concentrations, and
#' concentration addition reads the concentrations and ignores the proportions.
#'
#' @param prop_vals Each stressor's own proportion affected: a data frame,
#'   matrix or list of equal-length vectors, one column or element per stressor.
#' @param model `"ia"` or `"ca"`.
#' @param hc_vals Each stressor's concentration, in the same shape and order.
#' @param x The named list of fits, which concentration addition reads at the
#'   proportion it solves for.
#' @param ... Passed to [hc_fun()].
#' @param grid Proportions on which concentration addition interpolates the
#'   toxic-unit sum, or `NULL` to solve each row exactly.
#' @return The joint proportion affected, one value per row.
#' @noRd
joint_proportion <- function(prop_vals, model = "ia", hc_vals = NULL, x = NULL,
                             ..., grid = NULL){
  if (model == "ca") {
    return(ca_joint_proportion(hc_vals, x, ..., grid = grid))
  }
  prop_vals <- proportion_matrix(prop_vals)
  # Evaluate 1 - prod(1 - p) without cancellation at small proportions.
  -expm1(rowSums(log1p(-prop_vals)))
}

#' Put one column per stressor into a numeric matrix
#'
#' A plain list cannot go through `as.matrix()`, which would return a matrix of
#' mode list.
#'
#' @param prop_vals A data frame, matrix or list of equal-length vectors.
#' @return A numeric matrix with one column per stressor.
#' @noRd
proportion_matrix <- function(prop_vals){
  if (is.matrix(prop_vals)) {
    return(prop_vals)
  }
  if (is.data.frame(prop_vals)) {
    return(as.matrix(prop_vals))
  }
  do.call(cbind, unname(prop_vals))
}
