# Shared validation and summaries for the three additive interval calculations.

# The number of bootstrap replicates toxval draws when n_boot is unset.
# additive_predict() reuses a prediction made at this count, so test-intervals.R
# checks it against toxval's own methods.
toxval_default_nboot <- 1000

#' Refuse interval arguments the additive functions cannot honour
#'
#' @param x The named list of fits.
#' @param ci,level,nboot The interval arguments.
#' @param ... The prediction arguments, checked for `prob_vals` and `n_boot`.
#' @return `NULL`, invisibly, or an error. Warns below 100 replicates.
#' @noRd
check_ci <- function(x, ci, level, nboot, ...){
  if(!is.logical(ci) || length(ci) != 1L || is.na(ci)){
    stop("ci must be TRUE or FALSE.", call. = FALSE)
  }
  number <- function(v) is.numeric(v) && length(v) == 1L && is.finite(v)
  if(!number(level) || level <= 0 || level >= 1){
    stop("level must be a single number strictly between 0 and 1.", call. = FALSE)
  }
  if(!number(nboot) || nboot < 10 || nboot != floor(nboot)){
    stop("nboot must be a whole number of at least 10.", call. = FALSE)
  }
  if(!ci) return(invisible(NULL))
  if(anyDuplicated(names(x))){
    stop("x must have unique stressor names for intervals.", call. = FALSE)
  }
  dots <- list(...)
  if("prob_vals" %in% names(dots)){
    stop("Use level instead of prob_vals with ci = TRUE.", call. = FALSE)
  }
  if("n_boot" %in% names(dots) && (!number(dots$n_boot) || dots$n_boot != nboot)){
    stop("n_boot must equal nboot when ci = TRUE.", call. = FALSE)
  }
  cols <- c(names(x), "additive_proportions")
  clashes <- intersect(names(x), c(paste0(cols, "_lcl"), paste0(cols, "_ucl")))
  if(length(clashes)){
    stop("Stressor names reserved for interval columns: ", paste(clashes, collapse = ", "),
         call. = FALSE)
  }
  if(nboot < 100){
    warning("With nboot below 100, interval limits may be unstable.", call. = FALSE)
  }
  invisible(NULL)
}

#' Lower and upper quantile probabilities of a central interval
#'
#' @param level The interval probability.
#' @return The two probabilities, lower first.
#' @noRd
interval_probs <- function(level) c((1 - level) / 2, (1 + level) / 2)

#' Interval limits of a set of draws
#'
#' Drops missing draws, so the limits can come from fewer draws than were
#' requested; the share is reported through `warn_missing()`. Switches to
#' quantile `type = 1` where a draw is `Inf`, as `hc_toxval()` does, so that a
#' limit among censored draws is `Inf` rather than an interpolation towards it.
#'
#' @param values The draws.
#' @param level The interval probability.
#' @return The lower and upper limits, or two `NA`s where no draw is defined.
#' @noRd
interval_limits <- function(values, level){
  values <- values[!is.na(values)]
  if(!length(values)) return(c(NA_real_, NA_real_))
  quantile(values, interval_probs(level), names = FALSE,
           type = if(any(is.infinite(values))) 1 else 7)
}

#' Warn that some draws gave no value
#'
#' @param share The largest share of undefined draws across the scenarios.
#' @return `NULL`, invisibly.
#' @noRd
warn_missing <- function(share){
  if(share > 0){
    warning("Up to ", signif(100 * share, 3), "% of draws were undefined. ",
            "Intervals use the remaining draws and are NA where none remain.",
            call. = FALSE)
  }
}

#' Marginal concentration limits of one fit at supplied proportions
#'
#' Evaluated separately from the point estimate, so that `nboot` cannot change a
#' bootstrap median. A proportion of zero gives a concentration of zero.
#'
#' @param x A fitted SSD or concentration-response model.
#' @param proportion Proportions on \[0, 1\].
#' @param level The interval probability.
#' @param nboot Number of bootstrap replicates to request.
#' @param ... Arguments for the prediction method.
#' @return A matrix of `lcl` and `ucl`, one row per proportion in input order.
#' @noRd
concentration_limits <- function(x, proportion, level, nboot, ...){
  out <- matrix(0, length(proportion), 2L, dimnames = list(NULL, c("lcl", "ucl")))
  use <- proportion != 0
  if(!any(use)) return(out)
  p <- unique(proportion[use])
  if(inherits(x, "fitdists")){
    pred <- predict_fun(x, p, ci = TRUE, level = level, nboot = nboot, ...)
  } else {
    args <- toxval_draw_args(x, nboot, ...)
    # toxval_draw_args() names the combined endpoint of a hurdle fit, because
    # the draw methods pass their dots straight to toxval. predict_fun() names
    # it itself and refuses a which in its dots, so take that one out again.
    args[["which"]] <- NULL
    args$prob_vals <- c(0.5, interval_probs(level))
    pred <- muffle_mspaf_censoring(do.call(predict_fun, c(list(x, p), args)))
  }
  out[use, ] <- as.matrix(pred[match(proportion[use], pred$proportion), c("lcl", "ucl")])
  out
}

#' Put each quantity's limits in the columns after it
#'
#' Every name of `limits` must already be a column of `out`, or its limits would
#' be added and then dropped by the final subset.
#'
#' @param out The result data frame.
#' @param limits A named list of two-column matrices, one row per row of `out`.
#' @return `out` with `_lcl` and `_ucl` columns after each named column.
#' @noRd
insert_intervals <- function(out, limits){
  columns <- names(out)
  stopifnot(all(names(limits) %in% columns))
  order <- lapply(columns, function(k){
    if(!k %in% names(limits)) return(k)
    c(k, paste0(k, c("_lcl", "_ucl")))
  })
  for(k in names(limits)){
    out[[paste0(k, "_lcl")]] <- limits[[k]][, 1L]
    out[[paste0(k, "_ucl")]] <- limits[[k]][, 2L]
  }
  out[unlist(order, use.names = FALSE)]
}
