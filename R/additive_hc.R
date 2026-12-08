#' Calculates the additive hazard concentration, given a proportion(s) effected.
#'
#' @details
#' This function calculates the additive hazard concentrations, given a desired
#' proportion of the community effected or individual species endpoint effect 
#' values across two or more input ssds or concentration-response curves, 
#' as input via a named list.
#'
#' A hazard concentration of a concentration-response fit that is above the
#' highest concentration evaluated is `Inf` (see [hc_fun()]). Grid points with
#' such a concentration are not used in the search for the target, so no
#' returned concentration is `Inf`, and one warning names the stressors and
#' target proportions affected.
#'
#' Arguments in `...` go to [predict_fun()] for free stressors and
#' `fixed_prop` values, and to [hp_fun()] for `fixed_conc` values. The `resolution`
#' argument of [toxval::ecx()] cannot be passed, because `additive_hc()` has
#' its own.
#' Concentrations in `fixed_conc` enter the grid at their supplied values,
#' paired with the effects calculated by [hp_fun()].
#' Use the fitted concentration units throughout the grid.
#' With Bayesian fits in `fixed_conc`, keep the default control and, for
#' `type = "relative"`, the default concentration range.
#'
#' @inheritParams params
#'
#' @importFrom dplyr across all_of bind_rows filter group_by group_rows mutate select
#' @importFrom stats setNames
#' @importFrom tibble as_tibble
#'
#' @export
additive_hc <- function(x, proportion = c(0.01, 0.05, 0.1, 0.2),
                        resolution = 100, diff_error=1,
                        fixed_prop = NA, fixed_conc = NA, ..., xform = identity){
  if (!identical(xform, identity)) {
    stop("additive_hc() requires concentrations in fitted units. Transform the result after prediction.",
         call. = FALSE)
  }
  names_all <- names(x)
  if(is.null(names_all) || anyNA(names_all) || any(names_all == "")){
    stop("x must be a named list")
  }
  if(!is.numeric(proportion) || is.complex(proportion) ||
     anyNA(proportion) || any(proportion <= 0 | proportion >= 1)){
    stop("proportion must have values strictly between 0 and 1")
  }

  if(length(x) == 1){
    if(!identical(fixed_prop, NA) || !identical(fixed_conc, NA)){
      stop("At least one stressor must be left free")
    }
    pred <- muffle_mspaf_censoring(predict_fun(x[[1]], proportion = proportion, ...))
    est <- pred$est[match(proportion, pred$proportion)]
    warn_censored(setNames(list(proportion[is.infinite(est)]), names_all),
                  at = "target proportion(s)",
                  action = "No hazard concentration is returned for those targets.")
    finite <- is.finite(est)
    return(bind_rows(setNames(
      list(est[finite], proportion[finite], as.factor(proportion)[finite]),
      c(names_all, "additive_proportions", "proportion")
    )))
  }

  names_fixedP <- names(fixed_prop) 
  names_fixedC <- names(fixed_conc)  

  names_fixed <- union(names_fixedP, names_fixedC)
  names_free <- setdiff(names_all, names_fixed)

  if(!is.null(names_fixed)){
    if(length(setdiff(names_fixed, names_all))>0){
      stop("Your fixed names are not present in x")
    }
  }

  if (any(vapply(x[names_fixedC], inherits, logical(1), "bnecfit"))) {
    options <- list(...)
    if (!is.null(options$x_control) && !identical(options$x_control, "own")) {
      stop("With a bnecfit in fixed_conc, use the default x_control.", call. = FALSE)
    }
    type <- match.arg(options[["type"]], c("absolute", "relative"))
    if (!is.null(options$x_range) && type == "relative") {
      stop("With a bnecfit in fixed_conc and type = 'relative', use the default x_range.",
           call. = FALSE)
    }
  }

  fixed_predictions <- lapply(setNames(nm = names_fixedC), function(k){
    conc <- fixed_conc[[k]]
    data.frame(proportion = hp_fun(x[[k]], conc = conc, ...)$est, est = conc)
  })

  cols <- c(names_all, "additive_proportions")

  by_target <- lapply(proportion, FUN = function(p){
    upper <- p*1.1
    if(upper >= 1){
      # The midpoint can round to 1 for targets closest to 1.
      upper <- min((1 + p)/2, 1 - .Machine$double.eps/2)
    }
    lower <- min(0.0001, p/(2 * length(x)))
    pred_vals <-   lapply(names_all, FUN = function(y){
      y_fit <- x[[y]]
      if(y %in% names_free){
        y_prop <- seq(lower, upper, length = resolution)
      } else if(y %in% names_fixedP){
        y_prop <- fixed_prop[[y]]
      } else {
        return(fixed_predictions[[y]])
      }
      pred <- muffle_mspaf_censoring(predict_fun(y_fit, proportion = y_prop, ...))
      bind_rows(pred[c("proportion", "est")], fixed_predictions[[y]])
    })
    names(pred_vals) <- names_all
    censored <- names_all[vapply(pred_vals, function(y) any(is.infinite(y$est)),
                                 logical(1))]
      
    grid <- expand.grid(lapply(pred_vals, function(y) seq_along(y$proportion)))
    prop_vals <- Map(function(y, i) y$proportion[i], pred_vals, grid)
    hc_vals <- Map(function(y, i) y$est[i], pred_vals, grid)
    # Evaluate 1 - prod(1 - p) without cancellation at small proportions.
    additive_proportions <- -expm1(rowSums(log1p(-do.call(cbind, unname(prop_vals)))))
    hc_dat <- as_tibble(hc_vals, .name_repair = "minimal")
    hc_dat$additive_proportions <- additive_proportions
    hc_dat$diff_vals <- (additive_proportions - p)/p

    # Keep rows with an Inf concentration: crossing_points() does not interpolate
    # across them, whereas dropping them would let it interpolate between their
    # neighbours, although the crossing may be among the censored rows.
    points <- lapply(names_free, FUN = function(l){
        # Equal concentrations can represent different prediction rows.
        slice_cols <- setdiff(names_all, l)
        slices <- grid |> group_by(across(all_of(slice_cols))) |> group_rows()

        lapply(slices, function(rows){
          crossing_points(hc_dat[rows, , drop = FALSE], cols, diff_error, l)
        }) |>
          bind_rows() |>
          dplyr::filter((abs(additive_proportions-p)/p)<(diff_error/100)) |>
          mutate(proportion = as.factor(p))
      }) |> bind_rows()
    list(points = points, censored = censored)
  })

  censored <- lapply(setNames(nm = names_all), function(y){
    proportion[vapply(by_target, function(b) y %in% b$censored, logical(1))]
  })
  warn_censored(censored, at = "target proportion(s)",
                action = "Grid points with those concentrations were not used in the search.")
  lapply(by_target, function(b) b$points) |> bind_rows()
}

#' Locate the crossings of the target within one grid group
#'
#' @param k A data frame in free-stressor prediction order, with a
#'   `diff_vals` column holding the relative difference from the target.
#' @param cols The columns to return.
#' @param diff_error Percent tolerance for the closest-grid-point fallback.
#' @param free_col The free stressor's concentration column, if sorting is needed.
#' @return One row per crossing: each row of `k` where `diff_vals` is exactly
#'   0, and a linear interpolation between each pair of adjacent rows whose
#'   signs differ. With no crossing, the row closest to the target if its
#'   proportion is within `diff_error` of it, otherwise zero rows.
#' @noRd
crossing_points <- function(k, cols, diff_error, free_col = NULL){
  d <- k$diff_vals
  valid <- is.finite(d) & Reduce(`&`, lapply(k[, cols, drop = FALSE], is.finite))
  d[!valid] <- NA_real_
  if(!is.null(free_col)){
    # Sort each valid run by concentration without crossing prediction gaps.
    run <- 2 * cumsum(!valid) - !valid
    index <- order(run, k[[free_col]])
    k <- k[index, , drop = FALSE]
    d <- d[index]
  }

  hits <- which(d == 0)
  left <- seq_len(max(0L, length(d) - 1L))
  z <- which(sign(d[left]) * sign(d[left + 1L]) < 0)

  if(length(hits) == 0 && length(z) == 0){
    i <- which.min(abs(d))
    if(length(i) && abs(d[i]) < (diff_error/100)){
      return(k[i, cols, drop = FALSE])
    }
    return(k[0, cols, drop = FALSE])
  }

  fraction <- -d[z] / (d[z + 1L] - d[z])
  start <- k[z, cols, drop = FALSE]
  interp <- start + (k[z + 1L, cols, drop = FALSE] - start) * fraction
  out <- bind_rows(k[hits, cols, drop = FALSE], interp)
  out[order(c(2 * hits, 2 * z + 1)), , drop = FALSE]
}




