#' Additive proportion affected by fixed stressors
#'
#' @details
#' Supply each stressor in exactly one of `fixed_conc` and `fixed_prop`.
#' Supply `fixed_prop` by name. Each fixed vector must contain at least one
#' value. Fixed proportions must be numeric and non-missing, on \[0, 1\]. The
#' result has one concentration column per stressor in the order of `x`,
#' followed by `additive_proportions`. For `fixed_prop`, [predict_fun()]
#' supplies the concentration and the input proportion is used directly in
#' Independent Action. A proportion of 0 is reported at concentration 0.
#' An SSD concentration at proportion 1 can be `Inf`.
#'
#' Under `model = "ca"` the joint proportion affected is the `p` at which the
#' scenario's concentrations are one toxic unit in total, found by solving
#' `sum(C_i / HC_p,i) = 1` with [stats::uniroot()]. The sum decreases strictly
#' in `p`, so the root is unique. Each stressor's own proportion affected is not
#' used, and none is predicted for a stressor fixed by concentration. The root
#' is searched between 1e-10 and 1 - 1e-10; a scenario whose toxic-unit sum does
#' not cross 1 within those bounds is returned at the bound it fell outside,
#' with a warning. A scenario with no toxic units at all is returned at 0.
#'
#' For a concentration-response fit, a hazard concentration above the highest
#' concentration evaluated is returned as `Inf` (see [hc_fun()]). The row and
#' its supplied proportion are retained, and one warning lists the stressors
#' and proportions with censored concentrations. Under `model = "ca"` such a
#' row has no toxic-unit sum, so its joint proportion affected is `NA`. A
#' hazard concentration of `Inf` at the proportion being solved for is a
#' stressor with no effect, which contributes a toxic unit of zero.
#'
#' Arguments in `...` go to [hp_fun()] for `fixed_conc` and [predict_fun()]
#' for `fixed_prop`, so options such as `type`, `x_range` and `x_control` give
#' both directions the same control and span.
#'
#' With `ci = TRUE`, the joint limits (`additive_proportions_lcl` and
#' `additive_proportions_ucl`) are quantiles of the mixture model applied within
#' each draw, to draws paired randomly between fits and matched within a joint
#' fit. Each pairing is reused across scenarios. Supplied proportions stay fixed
#' and their estimated concentrations receive `_lcl` and `_ucl` limits. A limit
#' can be `Inf` even when the estimate is finite, and an SSD limit at a
#' proportion of 1 can be `Inf`. Supplied concentrations have no concentration
#' interval. Generating draws adds a second prediction for each fit.
#'
#' Under `model = "ia"`, both joint limits equal the estimate where every
#' stressor is fixed by proportion, because each fixed proportion is then an
#' exact input.
#'
#' Under `model = "ca"` the joint proportion affected is solved in every draw.
#' Each stressor's hazard concentrations are drawn once on a shared grid of 200
#' proportions, evenly spaced on the normal quantile scale across the
#' proportions searched, and each draw's crossing of one toxic unit is
#' interpolated on that grid, because solving every draw exactly would need a
#' hazard concentration per draw per iteration. On two `ssddata` distributions
#' the grid departed from the [stats::uniroot()] estimate by 1.3e-05 in relative
#' terms. A draw whose crossing falls outside the proportions searched is held
#' at the bound it fell outside, as the point estimate is, and one warning gives
#' the share of draws this affected. A stressor fixed by proportion contributes
#' its own drawn concentration at that proportion, which varies between draws,
#' so the joint limits are wider than a fixed concentration would make them even
#' where every stressor is fixed by proportion.
#'
#' @inheritParams params
#'
#' @export
additive_hp <- function(x, fixed_conc = NA, expand = TRUE, ..., fixed_prop = NA,
                        model = c("ia", "ca"), xform = identity, ci = FALSE,
                        level = 0.95, nboot = 1000){
  model <- match.arg(model)
  x <- expand_stressor_levels(x, "additive_hp")
  check_ci(x, ci, level, nboot, ...)
  values <- additive_hp_values(x, fixed_conc, expand, ..., fixed_prop = fixed_prop,
                               model = model, xform = xform,
                               .function_name = "additive_hp")
  out <- cbind(values$concentrations, additive_proportions = values$additive_proportions)
  if(!ci) return(out)

  by_conc <- names(fixed_conc)
  by_prop <- names(fixed_prop)
  combine <- if(expand) expand.grid else list2DF
  indices <- combine(lapply(values$counts, seq_len))
  if(model == "ca"){
    return(insert_intervals(out, ca_hp_intervals(x, indices, fixed_conc, fixed_prop,
                                                 level, nboot, ...)))
  }
  draws <- lapply(setNames(nm = by_conc), function(k){
    hp_draws(x[[k]], fixed_conc[[k]], nboot, ..., level = level)
  })
  limits <- lapply(setNames(nm = by_prop), function(k){
    bounds <- concentration_limits(x[[k]], fixed_prop[[k]], level, nboot, ...)
    bounds[indices[[k]], , drop = FALSE]
  })
  joint <- out$additive_proportions
  if(!length(draws)){
    limits$additive_proportions <- cbind(joint, joint)
  } else {
    draws <- pair_draws(draws, nboot, stressor_groups(x[names(draws)]))
    # Work one scenario at a time to avoid a draws-by-grid allocation.
    missing <- numeric(length(joint))
    bounds <- matrix(NA_real_, length(joint), 2L)
    for(i in seq_along(joint)){
      log_unaffected <- 0
      for(k in by_prop){
        log_unaffected <- log_unaffected + log1p(-values$proportions[[k]][i])
      }
      for(k in by_conc){
        log_unaffected <- log_unaffected + log1p(-draws[[k]][, indices[[k]][i]])
      }
      affected <- -expm1(log_unaffected)
      missing[i] <- mean(is.na(affected))
      bounds[i, ] <- interval_limits(affected, level)
    }
    warn_missing(max(missing))
    limits$additive_proportions <- bounds
  }
  insert_intervals(out, limits)
}

#' Resolve fixed stressors and calculate their joint proportion affected
#'
#' Takes the additive function inputs and the public function name for errors.
#' Returns scenario-aligned proportions, concentrations and joint proportions.
#' Set `.report_proportions` where the caller returns each stressor's own
#' proportion affected: concentration addition does not use it, so without this
#' no proportion is predicted for a stressor fixed by concentration.
#' @noRd
additive_hp_values <- function(x, fixed_conc, expand, ..., fixed_prop, model = "ia",
                               xform, .report_proportions = FALSE, .function_name){
  if(!identical(xform, identity)){
    stop(.function_name, "() requires concentrations in fitted units. Transform the result after prediction.",
         call. = FALSE)
  }
  fail <- function(...) stop(.function_name, "(): ", ..., call. = FALSE)
  comp_x <- names(x)
  if(!is.list(x) || is.null(comp_x) || anyNA(comp_x) ||
     any(comp_x == "") || anyDuplicated(comp_x)){
    fail("x must be a named list with unique stressor names")
  }
  check_one_level(x, .function_name)

  if("additive_proportions" %in% comp_x){
    fail("additive_proportions is reserved for the output column")
  }

  fixed <- list(fixed_conc = fixed_conc, fixed_prop = fixed_prop)
  for(arg in names(fixed)){
    values <- fixed[[arg]]
    if(is.null(values) || (is.atomic(values) && length(values) == 1L && is.na(values))){
      fixed[arg] <- list(NULL)
    } else if(!is.list(values) || (length(values) &&
              (is.null(names(values)) || anyNA(names(values)) || any(names(values) == "")))){
      fail(arg, " must be a named list")
    }
  }
  fixed_conc <- fixed$fixed_conc
  fixed_prop <- fixed$fixed_prop
  all_fixed <- c(fixed_conc, fixed_prop)
  fixed_names <- names(all_fixed)

  unknown <- setdiff(fixed_names, comp_x)
  if(length(unknown)){
    # Levels of a grouped or joint fit replace the name of the list entry that
    # held it, so name the stressors a user can fix.
    fail("Fixed stressors not in x: ", paste(unknown, collapse = ", "),
         ". Stressors in x: ", paste(comp_x, collapse = ", "))
  }
  overlap <- intersect(names(fixed_conc), names(fixed_prop))
  if(length(overlap)){
    fail("Stressors occur in both fixed_conc and fixed_prop: ", paste(overlap, collapse = ", "))
  }
  duplicates <- unique(fixed_names[duplicated(fixed_names)])
  if(length(duplicates)){
    fail("Stressors have duplicate fixed entries: ", paste(duplicates, collapse = ", "))
  }
  missing <- setdiff(comp_x, fixed_names)
  if(length(missing)){
    fail("The fixed_conc and fixed_prop named lists must contain values for all elements of x. Missing: ",
         paste(missing, collapse = ", "))
  }

  empty <- lengths(all_fixed) == 0L
  if(any(empty)){
    fail("Supply at least one fixed value for: ", paste(fixed_names[empty], collapse = ", "))
  }

  valid <- vapply(fixed_prop, function(p){
    is.numeric(p) && is.null(dim(p)) && !is.complex(p) && !anyNA(p) && all(p >= 0 & p <= 1)
  }, logical(1))
  if(any(!valid)){
    fail("fixed_prop must contain numeric, non-missing values within [0, 1] for: ",
         paste(names(fixed_prop)[!valid], collapse = ", "))
  }
  if(!expand){
    lens <- lengths(all_fixed[comp_x])
    if(length(unique(lens)) > 1){
      fail("With expand = FALSE, all vectors in fixed_conc and fixed_prop must be the same length. Got: ",
           paste(names(lens), lens, sep = " = ", collapse = ", "))
    }
  }

  need_proportions <- model == "ia" || .report_proportions
  pred <- fixed_values(x, fixed_conc, fixed_prop, ..., use_supplied_proportions = TRUE,
                       need_proportions = need_proportions)[comp_x]
  combine <- if(expand) expand.grid else list2DF
  prop_vals <- combine(lapply(pred, function(y) y$proportion))
  hc_vals <- combine(lapply(pred, function(y) y$est))
  additive_proportions <- joint_proportion(prop_vals, model = model, hc_vals = hc_vals,
                                           x = x[comp_x], ...)

  cr_prop <- names(fixed_prop)[vapply(x[names(fixed_prop)], is_toxval_fit, logical(1))]
  warn_censored(lapply(pred[cr_prop], function(y) y$proportion[is.infinite(y$est)]),
                at = "proportion(s)", action = "They are returned as Inf.")
  list(proportions = prop_vals, concentrations = hc_vals, counts = lengths(all_fixed[comp_x]),
       additive_proportions = additive_proportions)
}
