#' Joint proportion affected under Independent Action
#'
#' The one place the mixture equation is evaluated. `additive_predict()`,
#' `additive_hp()` and `additive_hc()` each assemble `prop_vals` and then call
#' this.
#'
#' @param prop_vals Each stressor's own proportion affected: a data frame,
#'   matrix or list of equal-length vectors, one column or element per stressor.
#' @return The joint proportion affected, one value per row.
#' @noRd
joint_proportion <- function(prop_vals){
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
