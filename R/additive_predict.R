#' Additive hazard concentrations across a range of proportions affected
#'
#' @details
#' These are the concentrations at which two or more stressors, supplied as a
#' named list of SSDs or concentration-response fits, together affect each
#' proportion of the community or of the endpoint in `proportion`.
#'
#' Under `model = "ca"` the grid of concentrations is the same, and the joint
#' proportion affected is the `p` at which the concentrations of a row are one
#' toxic unit in total. It is interpolated on a grid of 200 proportions, spaced
#' evenly on the normal quantile scale between the smallest value in
#' `proportion` and 1, because solving each row exactly would take one hazard
#' concentration per stressor per iteration and the default `proportion` crosses
#' to 9,801 rows for two stressors. On the pairs of SSDs in `notes/`, the
#' interpolated value is within 3e-5 of the exact root in relative terms. Use
#' [additive_hp()], which solves each scenario with [stats::uniroot()], where
#' the exact value is wanted.
#'
#' A hazard concentration of a concentration-response fit that is above the
#' highest concentration evaluated is returned as `Inf` (see [hc_fun()]). Such
#' rows are kept, the `censored` column marks them, and one warning names the
#' stressors and proportions affected. Under `model = "ca"` such a row has no
#' toxic-unit sum, so its joint proportion affected is `NA`. Arguments in `...`
#' are passed to [predict_fun()] for every element of `x`.
#' Use the fitted concentration units throughout the grid. The names
#' `additive_proportions` and `censored` are reserved for result columns.
#'
#' With `ci = TRUE`, each stressor's concentration is followed by its
#' `_lcl` and `_ucl` limits. Each fit is evaluated at the requested proportions
#' before expanding the grid, so bootstrap work scales with the number of fits.
#' The joint proportion has no interval under either model. Under
#' `model = "ia"` it depends only on the supplied proportions; under
#' `model = "ca"` it is the root at the median hazard concentrations.
#' A limit can be `Inf` even when the estimate is finite. Only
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
additive_predict <- function(x, proportion = 1:99/100, ..., model = c("ia", "ca"),
                             xform = identity, ci = FALSE, level = 0.95,
                             nboot = 1000){
  model <- match.arg(model)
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
  additive_proportions <- joint_proportion(prop_vals, model = model, hc_vals = hc_vals,
                                           x = x, ..., grid = ca_grid(proportion))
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
