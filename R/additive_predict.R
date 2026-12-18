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
#' With `ci = TRUE`, each stressor's concentration is followed by its
#' `_lcl` and `_ucl` limits. Each fit is evaluated at the requested proportions
#' before expanding the grid, so bootstrap work scales with the number of fits.
#' The joint proportion depends only on the supplied proportions and has no
#' interval. A limit can be `Inf` even when the estimate is finite. Only
#' censored estimates set the `censored` flag. `nboot` sets the number of
#' bootstrap replicates for an SSD, a `drc` fit or a `glm` fit. The limits of a
#' posterior fit (`bnecfit` or `brmsfit`) are quantiles of all its draws, so
#' `nboot` does not change them. Where `nboot` is not toxval's own default, a
#' `drc` or `glm` fit is bootstrapped twice: once at that default for the
#' estimate, and once at `nboot` for the limits. Pass `n_boot = nboot` as well to
#' bootstrap once, so that the estimate comes from the same replicates.
#' 
#' @inheritParams params
#' 
#' @export
additive_predict <- function(x, proportion = 1:99/100, ..., xform = identity,
                             ci = FALSE, level = 0.95, nboot = 1000){
  x <- expand_stressor_levels(x, "additive_predict")
  check_ci(x, ci, level, nboot, ...)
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
    if(ci && inherits(y, "fitdists")){
      return(predict_fun(y, proportion, ci = TRUE, level = level, nboot = nboot, ...))
    }
    if(ci && is_toxval_fit(y)){
      probs <- c(0.5, interval_probs(level))
      return(muffle_mspaf_censoring(predict_fun(y, proportion, prob_vals = probs, ...)))
    }
    muffle_mspaf_censoring(predict_fun(y, proportion = proportion, ...))
  })

  prop_vals <- expand.grid(lapply(pred_vals, FUN = function(y){y$proportion}))
  hc_vals <- expand.grid(lapply(pred_vals, FUN = function(y){y$est}))
  additive_proportions <- 1 - apply(1-prop_vals, MARGIN = 1, prod)
  censored <- Reduce(`|`, lapply(hc_vals, is.infinite))

  warn_censored(lapply(pred_vals, function(y) y$proportion[is.infinite(y$est)]),
                at = "proportion(s)",
                action = "They are returned as Inf; see the `censored` column.")
  out <- cbind(hc_vals, additive_proportions, censored)
  if(!ci) return(out)
  indices <- expand.grid(lapply(pred_vals, function(y) seq_along(y$est)))
  limits <- Map(function(fit, pred, i){
    # The prediction above left n_boot unset, so toxval used its own default.
    # Reuse its limits only where nboot asks for that same count, and keep the
    # point estimate whichever branch runs.
    if(inherits(fit, c("drc", "glm")) && nboot != toxval_default_nboot &&
       !"n_boot" %in% ...names()){
      bounds <- concentration_limits(fit, pred$proportion, level, nboot, ...)
    } else {
      bounds <- as.matrix(pred[c("lcl", "ucl")])
    }
    bounds[i, , drop = FALSE]
  }, x, pred_vals, indices)
  insert_intervals(out, limits)
}
