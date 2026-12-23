# Concentration addition as equal-effect toxic units: at a proportion affected
# p the joint concentrations are those satisfying sum(C_i / HC_p,i) = 1, with
# each HC_p,i taken from that stressor's own fit at p.

# The proportions within which the joint proportion affected is searched. The
# search runs on the normal quantile scale, so it resolves both ends to a
# relative precision rather than an absolute one.
ca_proportion_range <- c(1e-10, 1 - 1e-10)

# Grid proportions on which additive_predict() interpolates the toxic-unit sum.
# Solving each row exactly needs one hazard concentration per stressor per
# iteration, and the default proportion grid crosses to 9,801 rows for two
# stressors.
ca_grid_points <- 200L

#' Hazard concentration of every stressor at each proportion affected
#'
#' @param x The named list of fits.
#' @param proportion Proportions on \[0, 1\].
#' @param ... Passed to [hc_fun()].
#' @return A matrix with one row per proportion in input order and one column
#'   per stressor, named as `x` is.
#' @noRd
ca_hazard <- function(x, proportion, ...){
  values <- vapply(x, function(fit){
    pred <- muffle_mspaf_censoring(hc_fun(fit, proportion = proportion, ...))
    pred$est[match(proportion, pred$proportion)]
  }, numeric(length(proportion)))
  matrix(values, nrow = length(proportion), ncol = length(x),
         dimnames = list(NULL, names(x)))
}

#' Toxic-unit sum of each row of concentrations
#'
#' An `Inf` hazard concentration contributes nothing, which is the limit for a
#' stressor with no effect over the concentrations evaluated.
#'
#' @param conc A matrix of finite concentrations, one column per stressor.
#' @param hc One hazard concentration per stressor, in the same order.
#' @return The sum of `conc / hc` for each row.
#' @noRd
ca_toxic_unit_sum <- function(conc, hc){
  as.vector(conc %*% (1 / hc))
}

#' Joint proportion affected under concentration addition
#'
#' Solves `sum(C_i / HC_p,i) = 1` for `p` in each row of `conc`. The sum
#' decreases strictly in `p`, because every hazard concentration increases with
#' `p`, so the root is unique wherever the sum crosses 1.
#'
#' @param conc A matrix, data frame or list of concentrations, one column per
#'   stressor in the order of `x`.
#' @param x The named list of fits.
#' @param ... Passed to [hc_fun()].
#' @param grid Proportions on which to interpolate the toxic-unit sum, or `NULL`
#'   to solve each row with [stats::uniroot()].
#' @return The joint proportion affected, one value per row of `conc`.
#' @importFrom stats pnorm qnorm uniroot
#' @noRd
ca_joint_proportion <- function(conc, x, ..., grid = NULL){
  conc <- proportion_matrix(conc)
  out <- rep(NA_real_, nrow(conc))
  # A concentration above the highest evaluated is unknown rather than large,
  # so no toxic unit can be formed for the row that holds it.
  todo <- which(rowSums(!is.finite(conc)) == 0)
  if (!length(todo)) {
    return(out)
  }
  rows <- conc[todo, , drop = FALSE]
  if (!is.null(grid)) {
    out[todo] <- ca_interpolate(rows, x, grid, ...)
    return(out)
  }

  bounds <- qnorm(ca_proportion_range)
  edges <- ca_hazard(x, pnorm(bounds), ...)
  at_lower <- ca_toxic_unit_sum(rows, edges[1L, ])
  at_upper <- ca_toxic_unit_sum(rows, edges[2L, ])
  none <- at_lower == 0
  below <- !none & at_lower <= 1
  above <- at_upper >= 1
  # No stressor has any effect, so none of the community or endpoint is affected.
  out[todo[none]] <- 0
  out[todo[below]] <- ca_proportion_range[1L]
  out[todo[above]] <- ca_proportion_range[2L]
  ca_warn_outside(sum(below), sum(above))

  for (i in which(!none & !below & !above)) {
    row <- rows[i, , drop = FALSE]
    objective <- function(z){
      log(ca_toxic_unit_sum(row, ca_hazard(x, pnorm(z), ...)[1L, ]))
    }
    root <- uniroot(objective, interval = bounds, f.lower = log(at_lower[i]),
                    f.upper = log(at_upper[i]), tol = 1e-8)
    out[todo[i]] <- pnorm(root$root)
  }
  out
}

#' Interpolate the crossing of the toxic-unit sum on one grid of proportions
#'
#' @param conc A matrix of finite concentrations, one column per stressor.
#' @param x The named list of fits.
#' @param grid Increasing proportions spanning the roots.
#' @param ... Passed to [hc_fun()].
#' @return The joint proportion affected, one value per row.
#' @noRd
ca_interpolate <- function(conc, x, grid, ...){
  hc <- ca_hazard(x, grid, ...)
  # One column per grid proportion, decreasing along the row.
  crossed <- ca_cross(conc %*% t(1 / hc), grid)
  ca_warn_outside(crossed$below, crossed$above)
  crossed$proportion
}

#' Find where each row's toxic-unit sum crosses one
#'
#' The crossing is interpolated between the normal quantiles of the two
#' bracketing proportions against the log of the toxic-unit sum. That relation
#' is exactly linear for lognormal distributions sharing a log-scale standard
#' deviation. The point estimate and the draws share this function, so that both
#' read the grid the same way.
#'
#' @param sums The toxic-unit sums, one row per case and one column per grid
#'   proportion, decreasing along each row.
#' @param grid The increasing grid proportions the sums were formed at.
#' @return A list: `proportion`, the joint proportion affected of each row, and
#'   `below` and `above`, how many rows crossed outside the grid.
#' @noRd
ca_cross <- function(sums, grid){
  z <- qnorm(grid)
  n <- length(grid)
  counts <- rowSums(sums >= 1)
  # A row holding a missing sum says nothing about where it crosses, and
  # rowSums() has already turned it into NA.
  bad <- is.na(counts)
  zero <- !bad & rowSums(sums) == 0
  below <- !bad & !zero & counts == 0L
  above <- !bad & counts == n
  out <- rep(NA_real_, nrow(sums))
  out[zero] <- 0
  out[below] <- grid[1L]
  out[above] <- grid[n]

  inside <- which(!bad & !zero & !below & !above)
  if (length(inside)) {
    left <- counts[inside]
    logs <- log(sums[cbind(inside, left)])
    logs_right <- log(sums[cbind(inside, left + 1L)])
    weight <- logs / (logs - logs_right)
    # A sum of zero at the right of the bracket gives no weight to that end.
    weight[!is.finite(weight)] <- 0
    linear <- z[left] + (z[left + 1L] - z[left]) * weight
    out[inside] <- pnorm(ca_refine(sums, z, inside, left, linear))
  }
  list(proportion = out, below = sum(below), above = sum(above))
}

#' Refine the interpolated crossing with the grid point beyond the bracket
#'
#' The relation between the normal quantile of the proportion and the log of the
#' toxic-unit sum is close to linear but not exactly so, because a
#' model-averaged distribution is not lognormal. Fitting a quadratic through
#' three consecutive grid points reduces the departure from the exact root by
#' about an order of magnitude and needs no further hazard concentration.
#'
#' @param sums The toxic-unit sums, one column per grid proportion.
#' @param z The normal quantiles of the grid proportions.
#' @param rows The rows whose crossing falls within the grid.
#' @param left The grid index at the left of each row's bracket.
#' @param linear The linearly interpolated quantile, used where the quadratic
#'   leaves the bracket or where a sum is zero.
#' @return The refined normal quantile of each row's crossing.
#' @noRd
ca_refine <- function(sums, z, rows, left, linear){
  n <- length(z)
  if (n < 3L) {
    return(linear)
  }
  first <- pmin(pmax(left - 1L, 1L), n - 2L)
  # vapply() drops to a vector for a single row, so give the result its shape back.
  three <- function(f) matrix(vapply(0:2, f, numeric(length(rows))),
                              nrow = length(rows), ncol = 3L)
  y <- three(function(k) log(sums[cbind(rows, first + k)]))
  zz <- three(function(k) z[first + k])
  # Lagrange interpolation of the quantile at a log toxic-unit sum of zero.
  basis <- cbind(y[, 2L] * y[, 3L] / ((y[, 1L] - y[, 2L]) * (y[, 1L] - y[, 3L])),
                 y[, 1L] * y[, 3L] / ((y[, 2L] - y[, 1L]) * (y[, 2L] - y[, 3L])),
                 y[, 1L] * y[, 2L] / ((y[, 3L] - y[, 1L]) * (y[, 3L] - y[, 2L])))
  out <- rowSums(zz * basis)
  outside <- !is.finite(out) | out < z[left] | out > z[left + 1L]
  out[outside] <- linear[outside]
  out
}

#' Warn that a joint proportion fell outside the proportions searched
#'
#' @param below,above How many scenarios had a toxic-unit sum below 1 at the
#'   smallest proportion searched, and at or above 1 at the largest.
#' @return `NULL`, invisibly.
#' @noRd
ca_warn_outside <- function(below, above){
  if (below > 0) {
    warning("The joint proportion affected is below the smallest proportion searched (",
            signif(ca_proportion_range[1L], 3), ") for ", below,
            " scenario(s). That proportion is returned for them.", call. = FALSE)
  }
  if (above > 0) {
    warning("The joint proportion affected is above the largest proportion searched (",
            signif(ca_proportion_range[2L], 3), ") for ", above,
            " scenario(s). That proportion is returned for them.", call. = FALSE)
  }
  invisible(NULL)
}

#' Warn that some draws crossed outside the proportions searched
#'
#' Reported once for the whole call rather than once per scenario, because the
#' same grid serves every scenario.
#'
#' @param below,above How many draws crossed below the smallest proportion
#'   searched and above the largest.
#' @param total How many draws were examined across all scenarios.
#' @return `NULL`, invisibly.
#' @noRd
ca_warn_draws_outside <- function(below, above, total){
  outside <- below + above
  if (outside > 0 && total > 0) {
    warning(signif(100 * outside / total, 3),
            "% of draws crossed one toxic unit outside the proportions searched (",
            signif(ca_proportion_range[1L], 3), " to ",
            signif(ca_proportion_range[2L], 3),
            "). Each is held at the bound it fell outside.", call. = FALSE)
  }
  invisible(NULL)
}

#' Proportions on which the draws are solved
#'
#' Spans the whole range searched, so that a draw is unbracketed only where its
#' own crossing lies outside the proportions the point estimate searches. The
#' measured departure from [stats::uniroot()] over this span is 1.3e-05 in
#' relative terms on two `ssddata` distributions.
#'
#' @return Increasing proportions, evenly spaced on the normal quantile scale.
#' @noRd
ca_draw_grid <- function(){
  pnorm(seq(qnorm(ca_proportion_range[1L]), qnorm(ca_proportion_range[2L]),
            length.out = ca_grid_points))
}

#' Joint proportion affected in each draw
#'
#' @param conc A named list, one entry per stressor, each either a single
#'   concentration or one concentration per draw.
#' @param hazard A named list of draws-by-grid hazard concentration matrices,
#'   already paired across stressors.
#' @param grid The grid proportions the matrices were drawn at.
#' @return The list `ca_cross()` returns, over the draws.
#' @noRd
ca_joint_draws <- function(conc, hazard, grid){
  sums <- 0
  for (k in names(hazard)) {
    # Both a single concentration and a draw-wise one recycle down the columns
    # of the draws-by-grid matrix, which is why neither needs reshaping.
    sums <- sums + conc[[k]] / hazard[[k]]
  }
  ca_cross(sums, grid)
}

#' Joint and concentration limits for `additive_hp()` under concentration addition
#'
#' Draws every stressor's hazard concentrations once on a shared grid and
#' interpolates each draw's crossing, because solving every draw exactly would
#' need one hazard concentration per draw per iteration. A stressor fixed by
#' proportion contributes its own drawn concentration at that proportion, so its
#' uncertainty reaches the joint limits; under Independent Action a fixed
#' proportion is instead an exact input.
#'
#' @param x The named list of fits.
#' @param indices One row per scenario, giving each stressor's fixed value.
#' @param fixed_conc,fixed_prop The fixed values, as supplied.
#' @param level,nboot The interval arguments.
#' @param ... Passed to `hc_draws()`.
#' @return A named list of two-column matrices, one row per scenario.
#' @importFrom stats setNames
#' @noRd
ca_hp_intervals <- function(x, indices, fixed_conc, fixed_prop, level, nboot, ...){
  # additive_hp() passes these as supplied, and an unused one is still the NA
  # default rather than an empty list.
  named <- function(v) if (is.list(v)) v else list()
  fixed_conc <- named(fixed_conc)
  fixed_prop <- named(fixed_prop)
  grid <- ca_draw_grid()
  # A stressor fixed by proportion needs its own proportion drawn alongside the
  # grid, so that its concentration and the grid come from one draw.
  needed <- lapply(setNames(nm = names(x)), function(k){
    sort(unique(c(grid, fixed_prop[[k]])))
  })
  draws <- lapply(setNames(nm = names(x)), function(k){
    hc_draws(x[[k]], needed[[k]], nboot, ..., level = level)
  })
  paired <- pair_draws(draws, nboot, stressor_groups(x))
  hazard <- lapply(setNames(nm = names(x)), function(k){
    paired[[k]][, match(grid, needed[[k]]), drop = FALSE]
  })

  n <- nrow(indices)
  bounds <- matrix(NA_real_, n, 2L)
  missing <- numeric(n)
  outside <- c(below = 0, above = 0)
  for (i in seq_len(n)) {
    conc <- lapply(setNames(nm = names(x)), function(k){
      if (k %in% names(fixed_conc)) {
        return(fixed_conc[[k]][indices[[k]][i]])
      }
      paired[[k]][, match(fixed_prop[[k]][indices[[k]][i]], needed[[k]])]
    })
    crossed <- ca_joint_draws(conc, hazard, grid)
    bounds[i, ] <- interval_limits(crossed$proportion, level)
    missing[i] <- mean(is.na(crossed$proportion))
    outside <- outside + c(crossed$below, crossed$above)
  }
  warn_missing(max(missing))
  ca_warn_draws_outside(outside[["below"]], outside[["above"]],
                        n * nrow(paired[[1L]]))

  limits <- lapply(setNames(nm = names(fixed_prop)), function(k){
    concentration_limits(x[[k]], fixed_prop[[k]], level, nboot,
                         ...)[indices[[k]], , drop = FALSE]
  })
  limits$additive_proportions <- bounds
  limits
}

#' Proportions on which `additive_predict()` interpolates the toxic-unit sum
#'
#' Every root is above the largest of its own row's proportions, so the supplied
#' proportions bound the grid from below.
#'
#' @param proportion The proportions supplied to `additive_predict()`.
#' @return Increasing proportions, evenly spaced on the normal quantile scale.
#' @noRd
ca_grid <- function(proportion){
  lower <- max(min(proportion), ca_proportion_range[1L])
  pnorm(seq(qnorm(lower), qnorm(ca_proportion_range[2L]),
            length.out = ca_grid_points))
}

#' Points on the plane of equal-effect toxic units for one target proportion
#'
#' With `k` free stressors the solution set is a plane of `k - 1` dimensions in
#' the free concentrations. Each point subtracts the fixed stressors' toxic
#' units from 1 and divides the remainder among the free stressors, so every
#' free stressor's axis point is one of the rows.
#'
#' @param x The named list of fits.
#' @param p The target proportion.
#' @param fixed_predictions One data frame of `proportion` and `est` per fixed
#'   stressor, as `fixed_values()` returns.
#' @param names_free The free stressors.
#' @param n_prop The number of shares of the remaining toxic units searched for
#'   each free stressor after the first.
#' @param ... Passed to [hc_fun()].
#' @return A list: `points`, the concentrations and the target; `censored`, the
#'   stressors whose points could not be returned; and `indices`, the fixed
#'   prediction row behind each point.
#' @importFrom stats setNames
#' @importFrom tibble as_tibble
#' @noRd
ca_target_points <- function(x, p, fixed_predictions, names_free, n_prop, ...){
  names_all <- names(x)
  names_fixed <- setdiff(names_all, names_free)
  # Nothing is solved for where every stressor is fixed, as under Independent
  # Action, where the search has no free stressor to run along.
  if (!length(names_free)) {
    return(list(points = NULL, censored = character(0), indices = NULL))
  }
  hc <- ca_hazard(x, p, ...)[1L, ]

  combos <- expand.grid(lapply(fixed_predictions[names_fixed],
                               function(y) seq_len(nrow(y))))
  n_combo <- if (length(names_fixed)) nrow(combos) else 1L
  fixed_conc <- lapply(setNames(nm = names_fixed),
                       function(k) fixed_predictions[[k]]$est[combos[[k]]])
  used <- Reduce(`+`, Map(function(conc, k) conc / hc[[k]], fixed_conc, names_fixed),
                 rep(0, n_combo))
  # A fixed stressor that already reaches the target leaves nothing for a free
  # one, and a fixed concentration above the highest evaluated leaves no sum.
  budget <- 1 - used
  keep_combo <- which(is.finite(budget) & budget >= 0)
  censored <- union(names_free[is.infinite(hc[names_free])],
                    names_fixed[vapply(fixed_conc, function(v) any(is.infinite(v)),
                                       logical(1))])
  # A free stressor with no hazard concentration at the target can take no share
  # of the toxic units. Hold it at zero and solve the plane over the others, as
  # Independent Action returns the remaining stressors' axis points.
  names_solve <- names_free[is.finite(hc[names_free])]
  if (!length(keep_combo) || !length(names_solve)) {
    return(list(points = NULL, censored = censored, indices = NULL))
  }
  names_zero <- setdiff(names_free, names_solve)

  shares <- ca_shares(names_solve, n_prop)
  index <- expand.grid(combo = keep_combo, share = seq_len(nrow(shares)))
  vals <- lapply(setNames(nm = names_all), function(k){
    if (!k %in% names_free) {
      return(fixed_conc[[k]][index$combo])
    }
    if (k %in% names_zero) {
      return(rep(0, nrow(index)))
    }
    # Selecting one row and one column of a 1 by 1 share matrix keeps the
    # stressor name, which would become an attribute of the result column.
    share <- budget[index$combo] * unname(shares[index$share, k])
    hc[[k]] * share
  })
  vals$additive_proportions <- rep(p, nrow(index))
  points <- as_tibble(vals, .name_repair = "minimal")
  points$proportion <- as.factor(p)
  order <- path_order(points, names_solve, c(names_fixed, names_zero),
                      rep(0L, nrow(points)))
  list(points = points[order, , drop = FALSE], censored = censored,
       indices = if (length(names_fixed)) {
         combos[index$combo[order], names_fixed, drop = FALSE]
       })
}

#' Shares of the remaining toxic units to give each free stressor
#'
#' @param names_free The free stressors.
#' @param n_prop The number of shares searched for each free stressor after the
#'   first.
#' @return A matrix of non-negative shares summing to 1 in each row, one column
#'   per free stressor. Each free stressor's axis point, where it takes the
#'   whole remainder, is one of the rows.
#' @noRd
ca_shares <- function(names_free, n_prop){
  k <- length(names_free)
  if (k == 1L) {
    return(matrix(1, 1L, 1L, dimnames = list(NULL, names_free)))
  }
  steps <- seq(0, 1, length.out = max(n_prop, 2L))
  grid <- as.matrix(expand.grid(rep(list(steps), k - 1L)))
  grid <- grid[rowSums(grid) <= 1 + 1e-12, , drop = FALSE]
  out <- cbind(grid, pmax(0, 1 - rowSums(grid)))
  dimnames(out) <- list(NULL, names_free)
  out
}

#' Toxic units of each stressor at the joint proportion affected
#'
#' @param conc Concentrations, one column per stressor in the order of `x`.
#' @param proportion The joint proportion affected of each scenario.
#' @param x The named list of fits.
#' @param ... Passed to [hc_fun()].
#' @return A matrix of toxic units in the shape of `conc`, whose rows sum to 1
#'   wherever the joint proportion was solved for.
#' @noRd
ca_weights <- function(conc, proportion, x, ...){
  conc <- proportion_matrix(conc)
  out <- matrix(NA_real_, nrow(conc), ncol(conc), dimnames = dimnames(conc))
  out[proportion %in% 0, ] <- 0
  solved <- which(proportion > 0)
  if (!length(solved)) {
    return(out)
  }
  unique_p <- unique(proportion[solved])
  hc <- ca_hazard(x, unique_p, ...)
  out[solved, ] <- conc[solved, , drop = FALSE] /
    hc[match(proportion[solved], unique_p), , drop = FALSE]
  out
}

#' Concentration limits of the one free stressor under concentration addition
#'
#' `C_free = HC_p,free * (1 - sum(C_i / HC_p,i))` over the fixed stressors is
#' closed form in the draws, so no search is needed. `target` and `indices`
#' follow the returned rows, as they do for Independent Action.
#'
#' @inheritParams hc_intervals
#' @return A named list of two-column matrices, one row per returned row.
#' @noRd
ca_intervals <- function(x, free, target, level, nboot, ...,
                         indices = NULL, fixed_predictions = NULL,
                         fixed_conc = NULL, fixed_prop = NULL){
  limits <- lapply(setNames(nm = c(free, names(fixed_prop))), function(k){
    matrix(NA_real_, nrow = length(target), ncol = 2L)
  })
  if (!length(target)) {
    return(limits)
  }

  # fixed_values() puts a stressor's proportion-fixed rows before its
  # concentration-fixed rows, so the index says which kind a row came from.
  n_fixed_prop <- vapply(fixed_predictions, nrow, integer(1))
  n_fixed_prop[names(fixed_conc)] <- n_fixed_prop[names(fixed_conc)] - lengths(fixed_conc)
  targets <- unique(target)
  needed <- lapply(setNames(nm = names(x)), function(k){
    own <- if (k %in% names(fixed_predictions)) {
      fixed_predictions[[k]]$proportion[seq_len(n_fixed_prop[[k]])]
    } else {
      numeric(0)
    }
    sort(unique(c(targets, own)))
  })
  draws <- lapply(setNames(nm = names(x)), function(k){
    hc_draws(x[[k]], needed[[k]], nboot, ..., level = level)
  })
  paired <- pair_draws(draws, nboot, stressor_groups(x))

  missing <- numeric(length(target))
  for (i in seq_along(target)) {
    used <- rep(0, nrow(paired[[free]]))
    for (k in setdiff(names(x), free)) {
      row <- indices[[k]][i]
      conc <- if (row <= n_fixed_prop[[k]]) {
        paired[[k]][, match(fixed_predictions[[k]]$proportion[row], needed[[k]])]
      } else {
        fixed_conc[[k]][row - n_fixed_prop[[k]]]
      }
      used <- used + conc / paired[[k]][, match(target[i], needed[[k]])]
    }
    remaining <- pmax(0, 1 - used)
    conc <- paired[[free]][, match(target[i], needed[[free]])] * remaining
    # An absent free stressor is at concentration 0 whatever its own hazard
    # concentration, and 0 times Inf is not a number.
    conc[remaining == 0] <- 0
    # A draw with no toxic-unit sum says nothing about the free concentration.
    conc[!is.finite(used)] <- NA_real_
    limits[[free]][i, ] <- interval_limits(conc, level)
    missing[i] <- mean(is.na(conc))
  }
  warn_missing(max(missing))

  for (k in names(fixed_prop)) {
    rows <- which(indices[[k]] <= n_fixed_prop[[k]])
    p <- fixed_predictions[[k]]$proportion[indices[[k]][rows]]
    unique_p <- unique(p)
    if (length(unique_p)) {
      fixed_limits <- concentration_limits(x[[k]], unique_p, level, nboot, ...)
      limits[[k]][rows, ] <- fixed_limits[match(p, unique_p), , drop = FALSE]
    }
  }
  limits
}
