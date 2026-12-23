#' Draws of the proportion affected at each supplied concentration
#'
#' @param x A fitted SSD or concentration-response model.
#' @param conc Concentrations in the model's units.
#' @param nboot Number of bootstrap replicates to request.
#' @param ... Arguments for the prediction method.
#' @return A numeric matrix with one row per draw and one column per
#'   concentration in input order. Proportions are on \[0, 1\].
#' @noRd
hp_draws <- function(x, conc, nboot, ...){
  UseMethod("hp_draws")
}

#' @noRd
#' @export
hp_draws.fitdists <- function(x, conc, nboot, ..., level = 0.95){
  # ssd_hp() returns percentages by default.
  vals <- ssd_hp(x, conc = conc, proportion = TRUE, ci = TRUE, nboot = nboot,
                 level = level, samples = TRUE, ...)
  ssd_draw_matrix(vals$samples, length(conc))
}

#' @noRd
#' @export
hp_draws.bnecfit <- function(x, conc, nboot, type = "absolute", ..., level = 0.95){
  type <- draw_effect_type(type)
  args <- toxval_draw_args(x, nboot, ...)
  # effect_at() returns proportions of the span on the [0, 1] scale.
  vals <- muffle_toxval_range(
    do.call(stressor_metric, c(list(effect_at, x, x = conc, type = type, draws = TRUE), args))
  )
  out <- toxval_draw_matrix(vals, length(conc))
  if (anyNA(out)) {
    control <- do.call(toxval_range, c(list(x), args))[1]
    below <- rep(conc < control, each = nrow(out))
    out[is.na(out) & below] <- 0
  }
  out <- pmin(pmax(out, 0), 1)
  if (inherits(x, c("bnecfit", "brmsfit"))) {
    attr(out, "posterior") <- TRUE
  }
  out
}

#' @noRd
#' @export
hp_draws.drc <- hp_draws.bnecfit

#' @noRd
#' @export
hp_draws.glm <- hp_draws.bnecfit

#' @noRd
#' @export
hp_draws.brmsfit <- hp_draws.bnecfit

#' Draws of the hazard concentration at each supplied proportion
#'
#' @param x A fitted SSD or concentration-response model.
#' @param proportion Proportions on \[0, 1\].
#' @param nboot Number of bootstrap replicates to request.
#' @param ... Arguments for the prediction method.
#' @return A numeric matrix with one row per draw and one column per
#'   proportion in input order.
#' @noRd
hc_draws <- function(x, proportion, nboot, ...){
  UseMethod("hc_draws")
}

#' @noRd
#' @export
hc_draws.fitdists <- function(x, proportion, nboot, ..., level = 0.95){
  vals <- ssd_hc(x, proportion = proportion, ci = TRUE, nboot = nboot,
                 level = level, samples = TRUE, ...)
  ssd_draw_matrix(vals$samples, length(proportion))
}

#' @noRd
#' @export
hc_draws.bnecfit <- function(x, proportion, nboot, type = "absolute", ..., level = 0.95){
  type <- draw_effect_type(type)
  args <- toxval_draw_args(x, nboot, ...)
  evaluate <- proportion != 0
  if (!any(evaluate)) {
    return(matrix(0, nrow = nboot, ncol = length(proportion)))
  }
  # ecx() takes proportions on [0, 1] and requires a positive value.
  vals <- muffle_toxval_censoring(
    do.call(stressor_metric, c(list(ecx, x, proportion = proportion[evaluate], type = type,
                                   draws = TRUE, xform = identity), args))
  )
  m <- toxval_draw_matrix(vals, sum(evaluate))
  if (any(m == -Inf, na.rm = TRUE)) {
    stop("hc_draws() requires ECx draws without left censoring.", call. = FALSE)
  }
  out <- matrix(0, nrow = nrow(m), ncol = length(proportion))
  out[, evaluate] <- m
  if (inherits(x, c("bnecfit", "brmsfit"))) {
    attr(out, "posterior") <- TRUE
  }
  out
}

#' @noRd
#' @export
hc_draws.drc <- hc_draws.bnecfit

#' @noRd
#' @export
hc_draws.glm <- hc_draws.bnecfit

#' @noRd
#' @export
hc_draws.brmsfit <- hc_draws.bnecfit

#' Convert aligned ssdtools samples into columns of a matrix
#'
#' @param samples The samples list column from ssdtools.
#' @param n_values Number of requested concentrations or proportions.
#' @return A numeric matrix with one row per draw.
#' @noRd
ssd_draw_matrix <- function(samples, n_values){
  draws <- lapply(samples, unlist)
  counts <- unique(lengths(draws))
  if (length(draws) != n_values || length(counts) != 1L || counts == 0L) {
    stop("ssdtools must return one sample vector per input value with the same number of draws.",
         call. = FALSE)
  }
  do.call(cbind, draws)
}

#' Convert aligned toxval draws for a decreasing curve into a matrix
#'
#' @param vals The effect_at() or ecx() result with its draws column.
#' @param n_values Number of requested concentrations or proportions.
#' @return A numeric matrix with one row per draw, in toxval's draw order.
#' @noRd
toxval_draw_matrix <- function(vals, n_values){
  draws <- vals$draws[vals$direction == "decreasing"]
  if (length(draws) != n_values) {
    stop("Draws require one decreasing concentration-response curve per fit. ",
         "Supply a single curve or pool the groups.", call. = FALSE)
  }
  ids <- draws[[1L]]$.draw
  aligned <- vapply(draws, function(d) identical(d$.draw, ids), logical(1))
  if (!length(ids) || !all(aligned)) {
    stop("toxval draw identifiers must agree across input values.", call. = FALSE)
  }
  do.call(cbind, lapply(draws, function(d) d$value.draw))
}

#' Prepare the prediction arguments for a toxval draw method
#'
#' @param x A concentration-response fit.
#' @param nboot The requested bootstrap count.
#' @param ... Additional prediction arguments.
#' @return A list of arguments for toxval.
#' @noRd
toxval_draw_args <- function(x, nboot, ...){
  args <- list(...)
  if (inherits(x, "bnecfit")) {
    chk_bnec_class(x)
    args <- c(args, hurdle_which(x, ...))
  }
  if (inherits(x, c("drc", "glm"))) {
    if ("n_boot" %in% names(args) && !isTRUE(args[["n_boot"]] == nboot)) {
      stop("n_boot must equal nboot when computing intervals.", call. = FALSE)
    }
    args[["n_boot"]] <- nboot
    if (!"seed" %in% names(args)) {
      args[["seed"]] <- 1L
    }
  }
  if (inherits(x, c("glm", "brmsfit")) && !"x_var" %in% names(args)) {
    args[["x_var"]] <- fitted_x_var(x)
  }
  args
}

#' Map the msPAF effect type to the toxval effect type
#'
#' @param type The msPAF effect type.
#' @return The corresponding toxval effect type.
#' @noRd
draw_effect_type <- function(type){
  type <- match.arg(type, c("absolute", "relative"))
  if (type == "relative") "range" else type
}

#' Pair draw matrices using one random row permutation per fitted model
#'
#' @param draws A list of matrices with draws in rows.
#' @param nboot The requested number of paired draws.
#' @param groups One identifier per matrix. Matrices from the same draw
#'   sequence share an identifier and must have equal numbers of rows.
#' @return A list of matrices with the original columns and equal row counts.
#' @noRd
pair_draws <- function(draws, nboot, groups = seq_along(draws)){
  if (!length(draws)) return(draws)
  counts <- vapply(draws, nrow, integer(1))
  if (length(groups) != length(draws) || anyNA(groups)) {
    stop("Supply a group identifier for each draw matrix.", call. = FALSE)
  }
  if (any(counts != counts[match(groups, groups)])) {
    stop("Draw matrices in each group must have the same number of rows.", call. = FALSE)
  }
  n <- min(nboot, counts)
  posterior <- vapply(draws, function(m) isTRUE(attr(m, "posterior", exact = TRUE)), logical(1))
  if (any(posterior & counts < nboot)) {
    warning("At least one posterior has fewer than the requested ", nboot,
            " draws. Used ", n, " paired draws.", call. = FALSE)
  }

  # ssdtools groups samples by distribution, so sample even at equal counts.
  rows <- lapply(counts[!duplicated(groups)], function(count) sample.int(count, n))
  Map(function(m, i) m[i, , drop = FALSE], draws, rows[match(groups, unique(groups))])
}
