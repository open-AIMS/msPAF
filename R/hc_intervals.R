#' Concentration intervals for the returned single-stressor crossings
#'
#' `target` and `indices` follow the returned rows. The indices identify fixed
#' prediction rows, including different effects with the same concentration.
#' @noRd
hc_intervals <- function(x, free, target, n_prop, level, nboot, ...,
                         indices = NULL, fixed_predictions = NULL,
                         fixed_conc = NULL, fixed_prop = NULL){
  limits <- lapply(setNames(nm = c(free, names(fixed_prop))), function(k){
    matrix(NA_real_, nrow = length(target), ncol = 2L)
  })
  if(!length(target)){
    return(limits)
  }

  n_fixed_prop <- vapply(fixed_predictions, nrow, integer(1))
  n_fixed_prop[names(fixed_conc)] <- n_fixed_prop[names(fixed_conc)] - lengths(fixed_conc)
  fixed_log <- numeric(length(target))
  for(k in names(fixed_prop)){
    rows <- which(indices[[k]] <= n_fixed_prop[[k]])
    fixed_log[rows] <- fixed_log[rows] +
      log1p(-fixed_predictions[[k]]$proportion[indices[[k]][rows]])
  }

  conc_indices <- lapply(setNames(nm = names(fixed_conc)), function(k){
    pmax(indices[[k]] - n_fixed_prop[[k]], 0L)
  })
  log_draws <- lapply(setNames(nm = names(fixed_conc)), function(k){
    log1p(-hp_draws(x[[k]], fixed_conc[[k]], nboot, ..., level = level))
  })
  grid <- hc_curve_grid(target, fixed_log, log_draws, conc_indices, n_prop)
  draws <- log_draws
  draws[[free]] <- hc_draws(x[[free]], grid, nboot, ..., level = level)
  paired <- pair_draws(draws, nboot, stressor_groups(x[names(draws)]))
  curve <- paired[[free]]
  censored <- is.infinite(curve)
  first_censored <- max.col(censored, ties.method = "first")
  first_censored[rowSums(censored) == 0L] <- NA_integer_

  missing <- numeric(length(target))
  for(i in seq_along(target)){
    fixed <- hc_scenario_draws(paired[names(log_draws)], conc_indices, i)
    log_unaffected <- Reduce(`+`, fixed, rep(fixed_log[i], nrow(curve)))
    remaining <- hc_remaining_proportion(target[i], log_unaffected)
    conc <- hc_curve_concentrations(remaining, grid, curve, first_censored)
    limits[[free]][i, ] <- interval_limits(conc, level)
    missing[i] <- mean(is.na(conc))
  }
  warn_missing(max(missing))

  for(k in names(fixed_prop)){
    rows <- which(indices[[k]] <= n_fixed_prop[[k]])
    p <- fixed_predictions[[k]]$proportion[indices[[k]][rows]]
    unique_p <- unique(p)
    if(length(unique_p)){
      fixed_limits <- concentration_limits(x[[k]], unique_p, level, nboot, ...)
      limits[[k]][rows, ] <- fixed_limits[match(p, unique_p), , drop = FALSE]
    }
  }
  limits
}

#' Extract the fixed-concentration draw columns for one crossing
#' @noRd
hc_scenario_draws <- function(draws, indices, i){
  columns <- vapply(indices, `[[`, integer(1), i)
  Map(function(m, j) m[, j], draws[columns > 0L], columns[columns > 0L])
}

#' Proportion the free stressor needs to contribute in each draw
#' @noRd
hc_remaining_proportion <- function(target, log_unaffected){
  p <- -expm1(log1p(-target) - log_unaffected)
  unaffected <- which(log_unaffected == 0)
  p[unaffected] <- rep_len(target, length(p))[unaffected]
  pmax(p, 0)
}

#' Choose the proportions for evaluating the free stressor's curves
#' @noRd
hc_curve_grid <- function(target, fixed_log, log_draws, indices, n_prop){
  if(!any(vapply(indices, function(j) any(j > 0L), logical(1)))){
    p <- hc_remaining_proportion(target, fixed_log)
    grid <- sort(unique(p[p > 0]))
    return(if(length(grid)) grid else max(target))
  }

  # The free curve must be available before pairing. These bounds cover any
  # pairing of the fixed draws that completed, including a smaller free sample.
  bounds <- vapply(seq_along(target), function(i){
    log_values <- lapply(hc_scenario_draws(log_draws, indices, i), function(v) v[!is.na(v)])
    if(any(lengths(log_values) == 0L)){
      return(c(Inf, 0))
    }
    if(length(log_values) <= 1L){
      p <- hc_remaining_proportion(target[i], Reduce(`+`, log_values, fixed_log[i]))
      positive <- p[which(p > 0)]
      return(if(length(positive)) range(positive) else c(Inf, 0))
    }

    endpoints <- Reduce(`+`, lapply(log_values, range), rep(fixed_log[i], 2L))
    p <- hc_remaining_proportion(target[i], endpoints)
    if(p[2L] == 0){
      return(c(Inf, 0))
    }
    if(p[1L] == 0){
      # A positive residual can be as small as the spacing of the log target.
      p[1L] <- max(.Machine$double.xmin * .Machine$double.eps,
                   abs(log1p(-target[i])) * .Machine$double.eps / 4)
    }
    p
  }, numeric(2))
  lower <- min(bounds[1L, ])
  upper <- max(bounds[2L, ])
  if(upper == 0 || lower == upper){
    return(if(upper == 0) max(target) else upper)
  }
  n <- max(n_prop, 2L)
  grid <- if(upper / lower > 10) exp(seq(log(lower), log(upper), length.out = n)) else
    seq(lower, upper, length.out = n)
  grid[c(1L, n)] <- c(lower, upper)
  unique(grid)
}

#' Interpolate each paired curve at its remaining proportion
#' @noRd
hc_curve_concentrations <- function(proportion, grid, curve, first_censored){
  conc <- proportion
  positive <- which(proportion > 0)
  p <- proportion[positive]
  # hc_curve_grid() spans every proportion a pairing can give, so a proportion
  # outside the grid is a floating-point edge and takes the nearest column.
  right <- pmin(findInterval(p, grid, left.open = TRUE) + 1L, length(grid))
  left <- pmax(1L, right - 1L)
  low <- curve[cbind(positive, left)]
  high <- curve[cbind(positive, right)]
  interpolated <- p > grid[left] & p < grid[right]
  between <- which(interpolated & is.finite(low) & is.finite(high))
  values <- high
  values[between] <- low[between] + (high[between] - low[between]) *
    (p[between] - grid[left[between]]) / (grid[right[between]] - grid[left[between]])
  values[which(interpolated & is.na(low))] <- NA_real_
  values[which(grid[first_censored[positive]] <= p)] <- Inf
  conc[positive] <- values
  conc
}
