#' Additive hazard concentrations at target proportions affected
#'
#' @details
#' These are the concentrations at which two or more stressors, supplied as a
#' named list of SSDs or concentration-response fits, together affect the
#' target proportion of the community or of the endpoint.
#'
#' A stressor named in neither `fixed_prop` nor `fixed_conc` is free:
#' `additive_hc()` solves for its concentration, while each fixed stressor is
#' held at the values supplied for it.
#'
#' Under `model = "ca"` the target is met wherever the concentrations are one
#' toxic unit in total, `sum(C_i / HC_p,i) = 1`, which is a plane in the free
#' concentrations. There is no grid search: each fixed stressor's toxic units
#' are subtracted from 1 and the remainder is divided among the free stressors,
#' so `n_prop` sets how many divisions are returned rather than the precision,
#' and `diff_error` has no meaning. With one free stressor the answer is
#' `HC_p,free` times the remainder. With two, the curve is the straight line in
#' linear concentration space between the two axis points, which are the
#' single-stressor hazard concentrations where no stressor is fixed. Each free
#' stressor's axis point is one of the divisions, so none is appended
#' separately. No point is returned for a combination of fixed values that
#' already reaches the target. A free stressor whose own hazard concentration at
#' the target is above the highest concentration evaluated can take no share of
#' the toxic units, so it is held at 0 and the plane is solved over the other
#' free stressors; where it is the only free stressor, no point is returned. A
#' fixed stressor whose hazard concentration at the target is above it
#' contributes a toxic unit of zero, which is the correct limit and needs no
#' special case.
#'
#' With two or more free stressors, the result at each target includes axis
#' points: for each free stressor, the point at which every other free stressor
#' is at concentration 0 and the fixed stressors are at their fixed values.
#' The remaining free stressor is at its own hazard concentration for the effect
#' the fixed stressors leave to reach the target, computed directly with
#' [predict_fun()] rather than by the grid search. The axis points assume zero
#' represents absence in the fitted concentration units. No axis point is returned
#' where the fixed stressors alone reach the target. Within each target the rows
#' are grouped by the fixed concentrations. With two free stressors each curve
#' starts where the first free stressor is at 0 and ends at its own axis point.
#' Use `ggplot2::geom_path()` to draw the points in this order.
#' A log-scaled axis cannot show a concentration of 0: ggplot2
#' transforms it to `-Inf`, warns, and draws the axis point on the edge of the
#' panel. Keep only rows with positive concentrations in each column plotted
#' on a log scale.
#'
#' Under Independent Action with exactly two free stressors, additional points
#' extend each curve towards both axes for plotting on logarithmic scales.
#' Increasing `n_prop` leaves the lower limit of the grid unchanged. This limit
#' is the smaller of 0.0001 and the target proportion divided by twice the
#' total number of stressors. No points are added if the limit is at or below
#' 1e-08.
#'
#' For each combination of fixed values, one free stressor takes proportions
#' spaced evenly on a logarithmic scale from 1e-08 up to, but excluding, the
#' lower limit. The other free stressor must supply the remaining effect.
#' Where this effect is positive, [predict_fun()] gives both concentrations
#' directly. Each free stressor takes each of the two roles in turn. Where
#' the fixed stressors account for almost all of the target, the two sets of
#' points can overlap. The smaller of the two free effects determines which
#' end of the curve each point belongs to. At the join with the grid, a
#' concentration can briefly reverse direction. A grid point accepted within
#' `diff_error` or a concentration interpolated between grid rows can exceed
#' the adjacent concentration predicted directly.
#'
#' With three or more free stressors the target is met on a surface rather than
#' a curve. Three free stressors give a two-dimensional surface in the three
#' concentrations, and `k` free stressors a surface of `k - 1` dimensions. The
#' returned rows are the points found by solving for each free stressor in
#' turn, together with one axis point per free stressor, and they are sorted by
#' the first free stressor and then by the rest. That order is not a path across
#' the surface: within each group of fixed values the first free stressor
#' increases down the rows while the others reverse direction repeatedly, so
#' `ggplot2::geom_path()` draws a line that doubles back on itself and
#' misrepresents the result. Draw the points with `ggplot2::geom_point()`, or
#' fix all but two stressors through `fixed_conc` to obtain curves that can be
#' drawn as paths. Each combination of the fixed concentrations gives its own
#' curve, so a vector of concentrations for a fixed stressor returns several
#' curves in one result. Group or facet by the fixed columns before drawing a
#' path, which otherwise runs from the end of one curve to the start of the next.
#'
#' The proportions at which each free stressor is evaluated are drawn afresh for
#' each target, from near zero to a little above the target, so each target
#' searches its own concentrations. The search solves for one free stressor at a
#' time. It divides the grid into slices, one for each combination of the values
#' of the other stressors, and reads the joint effect along the free stressor's
#' concentrations within each slice. A slice returns one row for each interval in
#' which the joint effect crosses the target, placed between the two grid rows
#' that bracket the crossing by linear interpolation, and one row for any grid
#' row whose joint effect equals the target exactly. A slice whose joint effect
#' does not cross the target returns its grid row closest to the target, where
#' the joint effect there is within `diff_error` of it, and no row otherwise.
#' The number of rows therefore differs between targets as well as with `n_prop`.
#'
#' A hazard concentration of a concentration-response fit that is above the
#' highest concentration evaluated is `Inf` (see [hc_fun()]). Grid points with
#' such a concentration are not used in the search for the target, and points
#' on or near an axis with such a concentration are omitted. One warning names
#' the stressors and target proportions whose point estimates were affected.
#' An interval limit can still be `Inf`.
#'
#' With `ci = TRUE`, leave exactly one stressor free. The free stressor and
#' each stressor fixed by proportion receive concentration limits in columns
#' ending in `_lcl` and `_ucl`. When a stressor has both types of fixed values,
#' its limits are `NA` on the rows with a supplied concentration. To find the
#' free stressor's limits, the function pairs draws randomly between fits,
#' keeps draws matched within a joint fit and solves for the remaining effect
#' in each draw. Under `model = "ca"` that solution needs no search: the free
#' stressor's concentration is its own hazard concentration at the target times
#' the toxic units the fixed stressors leave, evaluated draw by draw. A draw
#' gives zero concentration when the fixed stressors
#' alone reach the target. Limits can be `Inf` when draws are censored. Use
#' [set.seed()] before the call to reproduce the pairing and any SSD bootstraps.
#' The limits apply at each returned row and are conditional on the fixed values
#' supplied in the call. To obtain limits along a co-dependence curve, pass a
#' sequence of concentrations for one stressor through `fixed_conc` and leave
#' the other stressor free: each row is then one point of the curve, with limits
#' on the free stressor at the stated concentration of the fixed one.
#' Computing intervals can take several seconds or longer depending on `nboot`,
#' `n_prop`, and the fitted models.
#'
#' Arguments in `...` go to [predict_fun()] for free stressors and
#' `fixed_prop` values, and to [hp_fun()] for `fixed_conc` values, so options
#' such as `type`, `x_range` and `x_control` give both directions the same
#' control and span. Each SSD must give one concentration per proportion.
#' To use `average = FALSE`, select a single distribution for each stressor.
#' `resolution` sets the number of concentrations on which
#' [toxval::ecx()] and [toxval::effect_at()] evaluate each concentration-response
#' curve (500 by default). They locate a small ECx of a curve with a threshold,
#' such as an NEC model, only to within one step of that grid, so a finer grid
#' gives a more precise result and takes longer. Arguments that only
#' concentration-response fits take are not passed to SSDs.
#' Concentrations in `fixed_conc` enter the grid at their supplied values,
#' paired with the effects calculated by [hp_fun()].
#' Use the fitted concentration units throughout the grid.
#'
#' @inheritParams params
#'
#' @importFrom dplyr across all_of bind_rows group_by group_rows select
#' @importFrom stats setNames
#' @importFrom tibble as_tibble
#'
#' @export
additive_hc <- function(x, proportion = c(0.01, 0.05, 0.1, 0.2),
                        n_prop = 100, diff_error=1,
                        fixed_prop = NA, fixed_conc = NA, ..., model = c("ia", "ca"),
                        xform = identity,
                        ci = FALSE, level = 0.95, nboot = 1000){
  model <- match.arg(model)
  n_prop_supplied <- !missing(n_prop)
  if (model == "ca" && !missing(diff_error)) {
    warning("`diff_error` is the tolerance on the target in the Independent Action ",
            "grid search. Concentration addition solves for each target exactly, ",
            "so it is ignored.", call. = FALSE)
  }
  if (!identical(xform, identity)) {
    stop("additive_hc() requires concentrations in fitted units. Transform the result after prediction.",
         call. = FALSE)
  }
  x <- expand_stressor_levels(x, "additive_hc")
  dots <- list(...)
  check_toxval_resolution(x, dots$resolution)
  names_all <- names(x)
  if(is.null(names_all) || anyNA(names_all) || any(names_all == "")){
    stop("x must be a named list")
  }
  check_one_level(x, "additive_hc")
  check_ci(x, ci, level, nboot, ...)
  if(any(names_all %in% c("additive_proportions", "proportion", "diff_vals"))){
    stop("additive_proportions, proportion and diff_vals are reserved column names",
         call. = FALSE)
  }
  if(!is.numeric(proportion) || is.complex(proportion) ||
     anyNA(proportion) || any(proportion <= 0 | proportion >= 1)){
    stop("proportion must have values strictly between 0 and 1")
  }
  if(isFALSE(dots[["average"]])){
    for(fit in x){
      # ssdtools can select a single distribution through `delta`.
      if(inherits(fit, "fitdists") && length(fit) > 1L &&
         nrow(predict_fun(fit, proportion = proportion[1L], ...)) > 1L){
        stop("additive_hc() requires one curve per stressor. Use `average = TRUE` ",
             "or select one distribution per SSD.", call. = FALSE)
      }
    }
  }

  if(length(x) == 1){
    if(!identical(fixed_prop, NA) || !identical(fixed_conc, NA)){
      stop("At least one stressor must be left free")
    }
    warn_ca_n_prop(model, n_prop_supplied, 1L)
    pred <- muffle_mspaf_censoring(predict_fun(x[[1]], proportion = proportion, ...))
    est <- pred$est[match(proportion, pred$proportion)]
    warn_censored(setNames(list(proportion[is.infinite(est)]), names_all),
                  at = "target proportion(s)",
                  action = "No hazard concentration is returned for those targets.")
    finite <- is.finite(est)
    out <- bind_rows(setNames(
      list(est[finite], proportion[finite], as.factor(proportion)[finite]),
      c(names_all, "additive_proportions", "proportion")
    ))
    if(ci){
      limits <- hc_intervals(x, names_all, proportion[finite], n_prop, level, nboot, ...)
      out <- insert_intervals(out, limits)
    }
    return(out)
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

  if(ci && length(names_free) != 1L){
    stop("additive_hc() computes intervals only when every stressor but one is fixed. ",
         "Free stressors: ", if(length(names_free)) paste(names_free, collapse = ", ") else "none",
         ".", call. = FALSE)
  }
  warn_ca_n_prop(model, n_prop_supplied, length(names_free))

  fixed_predictions <- fixed_values(x, fixed_conc, fixed_prop, ...)

  cols <- c(names_all, "additive_proportions")

  by_target <- lapply(proportion, FUN = function(p){
    if(model == "ca"){
      return(ca_target_points(x, p, fixed_predictions, names_free, n_prop, ...))
    }
    upper <- p*1.1
    if(upper >= 1){
      # The midpoint can round to 1 for targets closest to 1.
      upper <- min((1 + p)/2, 1 - .Machine$double.eps/2)
    }
    lower <- min(0.0001, p/(2 * length(x)))
    pred_vals <- lapply(setNames(nm = names_all), function(y){
      if(y %in% names_fixed){
        return(fixed_predictions[[y]])
      }
      y_prop <- seq(lower, upper, length = n_prop)
      pred <- muffle_mspaf_censoring(predict_fun(x[[y]], proportion = y_prop, ...))
      pred[c("proportion", "est")]
    })
    censored <- names_all[vapply(pred_vals, function(y) any(is.infinite(y$est)),
                                 logical(1))]
      
    grid <- expand.grid(lapply(pred_vals, function(y) seq_along(y$proportion)))
    prop_vals <- Map(function(y, i) y$proportion[i], pred_vals, grid)
    hc_vals <- Map(function(y, i) y$est[i], pred_vals, grid)
    additive_proportions <- joint_proportion(prop_vals)
    hc_dat <- as_tibble(hc_vals, .name_repair = "minimal")
    hc_dat$additive_proportions <- additive_proportions
    hc_dat$diff_vals <- (additive_proportions - p)/p

    # Keep rows with an Inf concentration: crossing_points() does not interpolate
    # across them, whereas dropping them would let it interpolate between their
    # neighbours, although the crossing may be among the censored rows.
    crossings <- lapply(names_free, FUN = function(l){
        # Equal concentrations can represent different prediction rows.
        slice_cols <- setdiff(names_all, l)
        slices <- grid |> group_by(across(all_of(slice_cols))) |> group_rows()

        by_slice <- lapply(slices, function(rows){
          crossing_points(hc_dat[rows, , drop = FALSE], cols, diff_error, l)
        })
        candidates <- bind_rows(by_slice)
        keep <- which(abs(candidates$additive_proportions - p)/p < diff_error/100)
        indices <- NULL
        if(ci){
          slice_id <- rep(seq_along(slices), vapply(by_slice, nrow, integer(1)))[keep]
          if(anyDuplicated(slice_id)){
            stop("additive_hc() found more than one crossing for one combination of ",
                 "fixed values at target proportion ", signif(p, 4),
                 ", so an interval cannot be attached to a single row. ",
                 "The free stressor's predicted concentrations are not increasing ",
                 "in the proportion. For a concentration-response fit, raise ",
                 "toxval's resolution; otherwise call the function with ci = FALSE.",
                 call. = FALSE)
          }
          source_rows <- vapply(slices[slice_id], `[`, integer(1), 1L)
          indices <- grid[source_rows, slice_cols, drop = FALSE]
        }
        list(points = candidates[keep, , drop = FALSE], indices = indices)
      })
    points <- lapply(crossings, `[[`, "points") |> bind_rows()
    if(length(names_free) > 1){
      axis <- axis_points(x, p, pred_vals, names_free, diff_error, ...)
      censored <- union(censored, axis$censored)
      position <- c(rep(0L, nrow(points)), axis$position)
      points <- bind_rows(points, axis$points)
      if(length(names_free) == 2L){
        ladder <- ladder_points(x, p, pred_vals, names_free, lower, diff_error, ...)
        censored <- union(censored, ladder$censored)
        position <- c(position, ladder$position)
        points <- bind_rows(points, ladder$points)
      }
      if(nrow(points)){
        points <- points[path_order(points, names_free, setdiff(names_all, names_free), position), ]
      }
    }
    if(length(names_free)){
      points$proportion <- as.factor(p)
    }
    list(points = points, censored = censored,
         indices = if(ci) crossings[[1L]]$indices)
  })

  censored <- lapply(setNames(nm = names_all), function(y){
    proportion[vapply(by_target, function(b) y %in% b$censored, logical(1))]
  })
  warn_censored(censored, at = "target proportion(s)",
                action = if(model == "ca"){
                  paste("A free stressor without a hazard concentration at the",
                        "target cannot take a share of the toxic units, so it is",
                        "held at 0. A fixed concentration above the highest",
                        "evaluated has no toxic unit, so that combination of fixed",
                        "values returns no point.")
                } else {
                  paste("Grid points with those concentrations were not used in",
                        "the search, and no axis or ladder point is returned for",
                        "them.")
                })
  out <- lapply(by_target, function(b) b$points) |> bind_rows()
  if(ci && nrow(out)){
    # NROW() counts a target that returned no points, where points is NULL.
    targets <- rep(proportion, vapply(by_target, function(b) NROW(b$points), integer(1)))
    indices <- lapply(by_target, `[[`, "indices") |> bind_rows()
    limits <- if(model == "ca"){
      ca_intervals(x, names_free, targets, level, nboot, ...,
                   indices = indices, fixed_predictions = fixed_predictions,
                   fixed_conc = fixed_conc, fixed_prop = fixed_prop)
    } else {
      hc_intervals(x, names_free, targets, n_prop, level, nboot, ...,
                   indices = indices, fixed_predictions = fixed_predictions,
                   fixed_conc = fixed_conc, fixed_prop = fixed_prop)
    }
    out <- insert_intervals(out, limits)
  }
  out
}

#' Warn that `n_prop` has no effect under concentration addition
#'
#' @param model The mixture model.
#' @param supplied Whether the caller gave `n_prop`.
#' @param n_free The number of free stressors.
#' @return `NULL`, invisibly.
#' @noRd
warn_ca_n_prop <- function(model, supplied, n_free){
  if (model == "ca" && supplied && n_free < 2L) {
    warning("`n_prop` sets how many points are returned along the plane on which ",
            "two or more free stressors meet the target. With one free stressor ",
            "concentration addition is closed form, so it is ignored.", call. = FALSE)
  }
  invisible(NULL)
}

#' Points where the co-dependence curves meet each free stressor's axis
#'
#' @param x The named list of fits.
#' @param p The target proportion.
#' @param pred_vals A named list, one data frame of `proportion` and `est` per
#'   stressor, holding the fixed stressors' values as the grid does.
#' @param names_free The free stressors.
#' @param diff_error Percent tolerance on the target, as in the grid search.
#' @param ... Passed to [predict_fun()].
#' @return A list: `points`, one row per free stressor and combination of fixed
#'   values, with every other free stressor at concentration 0; `censored`,
#'   the free stressors whose axis concentration is `Inf`; and `position`,
#'   the ordering key for each axis point. No row is returned
#'   where the fixed stressors alone reach `p`.
#' @noRd
axis_points <- function(x, p, pred_vals, names_free, diff_error, ...){
  names_all <- names(x)
  names_fixed <- setdiff(names_all, names_free)
  combos <- expand.grid(lapply(pred_vals[names_fixed], function(y) seq_along(y$proportion)))
  n <- if(length(names_fixed)) nrow(combos) else 1L
  fixed_est <- Map(function(y, i) y$est[i], pred_vals[names_fixed], combos)
  log_fixed <- Reduce(`+`, Map(function(y, i) log1p(-y$proportion[i]),
                               pred_vals[names_fixed], combos), rep(0, n))
  # The proportion one stressor must affect alone for the joint effect to equal p.
  p_free <- -expm1(log1p(-p) - log_fixed)
  # Preserve the exact target when no fixed stressor contributes an effect.
  p_free[which(log_fixed == 0)] <- p
  keep <- is.finite(p_free) & p_free > 0 &
    Reduce(`&`, lapply(fixed_est, is.finite), rep(TRUE, n))
  if(!any(keep)){
    return(list(points = NULL, censored = character(0), position = integer(0)))
  }
  p_free <- p_free[keep]
  log_fixed <- log_fixed[keep]
  fixed_est <- lapply(fixed_est, function(v) v[keep])
  joint <- -expm1(log1p(-p_free) + log_fixed)
  joint[log_fixed == 0] <- p

  est <- lapply(setNames(nm = names_free), function(i){
    pred <- muffle_mspaf_censoring(
      predict_fun(x[[i]], proportion = unique(p_free), ...))
    pred$est[match(p_free, pred$proportion)]
  })
  points <- lapply(names_free, function(i){
    vals <- lapply(setNames(nm = names_all), function(k){
      if(k == i) est[[i]] else if(k %in% names_free) rep(0, length(p_free)) else fixed_est[[k]]
    })
    vals$additive_proportions <- joint
    out <- as_tibble(vals, .name_repair = "minimal")
    out[is.finite(est[[i]]) &
          abs(out$additive_proportions - p)/p < diff_error/100, , drop = FALSE]
  })
  # Leave room between the grid rows at 0 and each axis point for ladder_points().
  axis_position <- c(3L, rep(-3L, length(names_free) - 1L))
  position <- rep(axis_position, vapply(points, nrow, integer(1)))
  points <- bind_rows(points)
  censored <- names_free[vapply(est, function(e) any(is.infinite(e)), logical(1))]
  list(points = points, censored = censored, position = position)
}

# Include the lower grid limit in the spacing calculation only.
ladder_n <- 9L
ladder_from <- 1e-08

#' Points between the lowest grid row and each axis point
#'
#' The grid is linear in proportion, so its lowest row is the hazard
#' concentration of `lower` and no row is returned between that and the axis
#' point at concentration 0. At each ladder point one free stressor is at a
#' proportion below `lower` and the other is solved exactly, as `axis_points()`
#' solves it with the other at 0.
#'
#' @param x The named list of fits.
#' @param p The target proportion.
#' @param pred_vals A named list, one data frame of `proportion` and `est` per
#'   stressor, holding the fixed stressors' values as the grid does.
#' @param names_free The two free stressors. Call this only with two: with three
#'   or more the target is met on a surface and the rows are a sort, not a path.
#' @param lower The lowest proportion the grid searches.
#' @param diff_error Percent tolerance on the target, as in the grid search.
#' @param ... Passed to [predict_fun()].
#' @return A list shaped as `axis_points()` returns: `points`, one row per
#'   ladder proportion, free stressor and combination of fixed values;
#'   `censored`, the free stressors whose ladder concentration is `Inf`; and
#'   `position`, the ordering key placing each row between the grid rows and the
#'   axis point it approaches.
#' @noRd
ladder_points <- function(x, p, pred_vals, names_free, lower, diff_error, ...){
  empty <- list(points = NULL, censored = character(0), position = integer(0))
  if(!is.finite(lower) || lower <= ladder_from){
    return(empty)
  }
  q <- exp(seq(log(ladder_from), log(lower), length.out = ladder_n))
  # Drop the highest proportion: the grid's own lowest row is already at it.
  q <- q[-ladder_n]

  names_all <- names(x)
  names_fixed <- setdiff(names_all, names_free)
  combos <- expand.grid(lapply(pred_vals[names_fixed], function(y) seq_along(y$proportion)))
  n <- if(length(names_fixed)) nrow(combos) else 1L
  fixed_est <- lapply(Map(function(y, i) y$est[i], pred_vals[names_fixed], combos),
                      function(v) rep(v, length(q)))
  log_fixed <- rep(Reduce(`+`, Map(function(y, i) log1p(-y$proportion[i]),
                                   pred_vals[names_fixed], combos), rep(0, n)),
                   length(q))
  # Each fixed combination is repeated within a ladder proportion, so the two
  # keys stay aligned.
  q <- rep(q, each = n)

  # The proportion one free stressor must affect for the joint effect to equal p
  # with the other free stressor at q and the fixed stressors at their values.
  p_free <- -expm1(log1p(-p) - log1p(-q) - log_fixed)
  keep <- is.finite(p_free) & p_free > 0 &
    Reduce(`&`, lapply(fixed_est, is.finite), rep(TRUE, length(q)))
  if(!any(keep)){
    return(empty)
  }
  q <- q[keep]
  p_free <- p_free[keep]
  log_fixed <- log_fixed[keep]
  fixed_est <- lapply(fixed_est, function(v) v[keep])
  joint <- -expm1(log1p(-p_free) + log1p(-q) + log_fixed)

  predicted <- function(stressor, at){
    pred <- muffle_mspaf_censoring(
      predict_fun(x[[stressor]], proportion = unique(at), ...))
    pred$est[match(at, pred$proportion)]
  }
  # The two tails overlap when the fixed stressors leave little effect.
  # Assign the smaller effect to the stressor approaching zero.
  larger <- lapply(setNames(nm = names_free), predicted, at = pmax(p_free, q))
  smaller <- lapply(setNames(nm = names_free), predicted, at = pmin(p_free, q))

  points <- lapply(names_free, function(i){
    other <- setdiff(names_free, i)
    vals <- lapply(setNames(nm = names_all), function(k){
      if(k == i) larger[[i]] else if(k == other) smaller[[other]] else fixed_est[[k]]
    })
    vals$additive_proportions <- joint
    out <- as_tibble(vals, .name_repair = "minimal")
    out[is.finite(larger[[i]]) & is.finite(smaller[[other]]) &
          abs(joint - p)/p < diff_error/100, , drop = FALSE]
  })
  # Order each ladder between the grid rows and the axis point it approaches.
  position <- rep(c(2L, -2L), vapply(points, nrow, integer(1)))
  points <- bind_rows(points)
  censored <- names_free[vapply(names_free, function(i){
    any(is.infinite(larger[[i]])) || any(is.infinite(smaller[[i]]))
  }, logical(1))]
  list(points = points, censored = censored, position = position)
}

#' Order the points of one target so that each curve runs from axis to axis
#'
#' @param points The points for one target.
#' @param names_free The free stressors.
#' @param names_fixed The fixed stressors.
#' @param position The ordering key separating the starting axis points, the
#'   grid rows, the ladder points beside each axis and the ending axis points.
#' @return A row index that groups points by fixed concentrations, then sorts
#'   them by axis position and concentration.
#' @noRd
path_order <- function(points, names_free, names_fixed, position){
  first <- points[[names_free[1]]]
  others <- unname(as.list(points[names_free[-1]]))
  # Pass unnamed keys, so that a stressor name cannot match an argument of order().
  keys <- c(unname(as.list(points[names_fixed])), list(position, first),
            lapply(others, function(v) -v))
  do.call(order, keys)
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

#' Check a `resolution` passed to `additive_hc()`
#'
#' `resolution` was the number of proportions searched before it was renamed
#' `n_prop`. Refuse it where no fit uses toxval, and warn where it is coarser
#' than toxval's own default, which an old call would give.
#'
#' @param x The named list of fits.
#' @param resolution The `resolution` in `...`, or `NULL`.
#' @noRd
check_toxval_resolution <- function(x, resolution){
  if (is.null(resolution)) {
    return(invisible())
  }
  if (!any(vapply(x, is_toxval_fit, logical(1)))) {
    stop("`resolution` sets the number of concentrations on which toxval evaluates a ",
         "concentration-response fit, and x contains none. ",
         "Use `n_prop` for the number of proportions searched.", call. = FALSE)
  }
  default <- formals(toxval::ecx)$resolution
  if (is.numeric(resolution) && resolution < default) {
    warning("`resolution = ", resolution, "` evaluates each concentration-response fit ",
            "at fewer concentrations than toxval's default of ", default, ". ",
            "Use `n_prop` for the number of proportions searched.", call. = FALSE)
  }
  invisible()
}
