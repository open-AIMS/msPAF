# Shared validation and summaries for the three additive interval calculations.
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

interval_probs <- function(level) c((1 - level) / 2, (1 + level) / 2)

interval_limits <- function(values, level){
  values <- values[!is.na(values)]
  if(!length(values)) return(c(NA_real_, NA_real_))
  quantile(values, interval_probs(level), names = FALSE,
           type = if(any(is.infinite(values))) 1 else 7)
}

warn_missing <- function(share){
  if(share > 0){
    warning("Up to ", signif(100 * share, 3), "% of draws were undefined. ",
            "Intervals use the remaining draws and are NA where none remain.",
            call. = FALSE)
  }
}

# Evaluate each marginal interval at the requested proportions. The point
# calculation stays separate so nboot cannot change a bootstrap median.
concentration_limits <- function(x, proportion, level, nboot, ...){
  out <- matrix(0, length(proportion), 2L, dimnames = list(NULL, c("lcl", "ucl")))
  use <- proportion != 0
  if(!any(use)) return(out)
  p <- unique(proportion[use])
  if(inherits(x, "fitdists")){
    pred <- predict_fun(x, p, ci = TRUE, level = level, nboot = nboot, ...)
  } else {
    args <- toxval_draw_args(x, nboot, ...)
    args$prob_vals <- c(0.5, interval_probs(level))
    pred <- muffle_mspaf_censoring(do.call(predict_fun, c(list(x, p), args)))
  }
  out[use, ] <- as.matrix(pred[match(proportion[use], pred$proportion), c("lcl", "ucl")])
  out
}

insert_intervals <- function(out, limits){
  columns <- names(out)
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
