#' Expand each grouped or joint fit into its toxicity levels
#'
#' @param x A named list of fits.
#' @param .function_name Name of the additive function.
#' @return A named list of individual fits or references to one level of a fit.
#' @noRd
expand_stressor_levels <- function(x, .function_name){
  # A bayesnec fit of any of these classes is itself a list, so the checks below
  # would read its components as stressors and report a confusing error.
  if (inherits(x, c("bayesnecgroupfit", "bayesnecjointfit", "bayesnechurdlefit"))) {
    stop(.function_name, "(): supply a ", class(x)[1L],
         " inside a named list, for example x = list(name = fit).", call. = FALSE)
  }
  if (!is.list(x)) return(x)
  grouped <- vapply(x, inherits, logical(1),
                    what = c("bayesnecgroupfit", "bayesnecjointfit"))
  if (!any(grouped)) {
    return(x)
  }
  if (is.null(names(x)) || anyNA(names(x)) || any(!nzchar(names(x))) ||
      anyDuplicated(names(x))) {
    stop(.function_name, "(): x must be a named list with unique stressor names.",
         call. = FALSE)
  }
  pieces <- lapply(seq_along(x), function(i){
    fit <- x[[i]]
    if (!grouped[i]) {
      return(x[i])
    }
    levels <- fit$levels
    if (!is.character(levels) || !length(levels) ||
        anyNA(levels) || any(levels == "")) {
      stop(.function_name, "(): ", class(fit)[1L], " '", names(x)[i],
           "' must have non-empty fitted level names.", call. = FALSE)
    }
    joint <- inherits(fit, "bayesnecjointfit")
    # toxval returns all levels in one call. Share the last result only
    # within this fit and this additive call, e.g. across a prediction grid.
    # muffle_toxval_censoring() and muffle_toxval_range() then re-raise a kept
    # toxval warning once for the whole fit, under the level that called it.
    cache <- new.env(parent = emptyenv())
    stats::setNames(lapply(levels, function(level){
      structure(list(fit = fit, level = level, joint_source = if (joint) i else 0L,
                     cache = cache),
                class = c("bnec_stressor", "bnecfit"))
    }), levels)
  })
  expanded <- do.call(c, pieces)
  duplicates <- unique(names(expanded)[duplicated(names(expanded))])
  if (length(duplicates)) {
    stop(.function_name, "(): stressor names must be unique after expanding fitted levels. ",
         "Duplicate names: ", paste(duplicates, collapse = ", "), ".", call. = FALSE)
  }
  expanded
}

#' Identify stressors whose draws come from the same joint posterior
#'
#' @param x The expanded list of stressor fits.
#' @return Integer identifiers shared only by levels of one joint fit in x.
#' @noRd
stressor_groups <- function(x){
  joint <- vapply(x, function(fit){
    if (inherits(fit, "bnec_stressor")) fit$joint_source else 0L
  }, integer(1))
  groups <- seq_along(x)
  together <- joint > 0L
  groups[together] <- length(x) + joint[together]
  groups
}

#' Evaluate a toxval metric for one stressor
#'
#' @param metric toxval's effect_at() or ecx().
#' @param object A fit or a reference to one fitted toxicity level.
#' @param ... Options for the metric.
#' @param pool How toxval pools levels. For a fitted toxicity level use "none".
#' @return The metric tibble with rows for the selected level.
#' @noRd
stressor_metric <- function(metric, object, ..., pool){
  if (!inherits(object, "bnec_stressor")) {
    if (missing(pool)) {
      return(metric(object, ...))
    }
    return(metric(object, ..., pool = pool))
  }
  if (!missing(pool) && !identical(pool, "none")) {
    stop("Use pool = \"none\" when each fitted level is a stressor.",
         call. = FALSE)
  }

  args <- list(...)
  # Probe the ranges on every call, whatever the options: toxval_range() also
  # refuses a fit whose curves are not one per level, and nothing else does.
  # The metric below reports the same model warnings as this probe.
  ranges <- suppressWarnings(toxval_range(object, ..., .all_levels = TRUE))
  concentrations <- args[["x"]]
  # Match extrapolate exactly, so that a misspelled argument reaches toxval and
  # is refused there rather than entering the translation below.
  if (identical(args[["extrapolate"]], TRUE) && is.numeric(concentrations) &&
      length(concentrations) && all(is.finite(concentrations))) {
    # toxval's TRUE extends beyond the largest group maximum. Use the selected
    # stressor's maximum to decide whether to extend the shared search limit.
    upper <- max(concentrations)
    args[["extrapolate"]] <- if (upper > ranges[[object$level]][2L]) {
      shared <- max(unlist(ranges))
      # toxval requires any extension to end above every original range.
      max(upper, shared + max(abs(shared), .Machine$double.xmin) * .Machine$double.eps)
    } else {
      FALSE
    }
  }
  # Effects and ECx targets are proportions on [0, 1]. toxval evaluates each
  # level against its own fitted control by default.
  cache <- object$cache
  if (!identical(cache$metric, metric) || !identical(cache$args, args)) {
    cache$rows <- do.call(metric, c(list(object$fit), args, list(pool = "none")))
    cache$metric <- metric
    cache$args <- args
  }
  rows <- cache$rows
  selected <- which(as.character(rows$group) == object$level)
  if (!length(selected)) {
    stop("toxval returned no rows for fitted level '", object$level, "'.",
         call. = FALSE)
  }
  rows[selected, , drop = FALSE]
}

#' Read the original evaluated range of one stressor
#'
#' @param object A fit or a reference to one fitted toxicity level.
#' @param ... Options supplied to the toxval metric.
#' @param .all_levels Whether to return a named list for every level of the fit.
#' @return The control and upper concentration of the selected curve by default.
#' @noRd
toxval_range <- function(object, ..., .all_levels = FALSE){
  dots <- list(...)
  # which must be kept, or the probe reads a different curve of a hurdle fit
  # from the one the metric reads.
  keep <- c("x_var", "group_var", "x_range", "x_control", "n_boot", "seed",
            "asymptote", "dpar", "which")
  grouped <- inherits(object, "bnec_stressor")
  fit <- if (grouped) object$fit else object
  args <- dots[intersect(names(dots), keep)]
  if (!grouped) {
    pred <- do.call(toxval_predict, c(list(fit), args, resolution = 2))
    return(c(pred$meta$x_control[1L], max(unlist(pred$meta$x_range))))
  }

  cache <- object$cache
  if (is.null(cache$ranges) || !identical(cache$range_args, args)) {
    pred <- do.call(toxval_predict, c(list(fit), args, resolution = 2))
    keys <- as.character(pred$keys$group)
    if (isTRUE(pred$meta$observed_levels) || !setequal(keys, fit$levels) ||
        anyDuplicated(keys)) {
      stop(class(fit)[1L], " level '", object$level, "': grouped and joint fits must ",
           "have one concentration-response curve per stressor level.", call. = FALSE)
    }
    # The lower end of each level's range is its control: toxval rejects an
    # x_range that starts anywhere else. The single-fit branch above reads the
    # control directly, and the two agree.
    cache$ranges <- stats::setNames(lapply(pred$meta$x_range,
                                           function(range) c(range[1L], max(range))),
                                    keys)
    cache$range_args <- args
  }
  if (.all_levels) cache$ranges else cache$ranges[[object$level]]
}
