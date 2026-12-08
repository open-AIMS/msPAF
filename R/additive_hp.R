#' Calculates the additive proportion affected by fixed stressors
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
#' For a concentration-response fit, a hazard concentration above the highest
#' concentration evaluated is returned as `Inf` (see [hc_fun()]). The row and
#' its supplied proportion are retained, and one warning lists the stressors
#' and proportions with censored concentrations.
#'
#' Arguments in `...` go to [hp_fun()] for `fixed_conc` and [predict_fun()]
#' for `fixed_prop`. When Bayesian fits are supplied in both lists, keep the
#' default control and, for `type = "relative"`, the default concentration
#' range.
#'
#' @inheritParams params
#'
#' @export
additive_hp <- function(x, fixed_conc = NA, expand = TRUE, ..., fixed_prop = NA, xform = identity){
  values <- additive_hp_values(x, fixed_conc, expand, ..., fixed_prop = fixed_prop,
                               xform = xform, .function_name = "additive_hp")
  cbind(values$concentrations, additive_proportions = values$additive_proportions)
}

#' Resolve fixed stressors and calculate their joint proportion affected
#'
#' Takes the additive function inputs and the public function name for errors.
#' Returns scenario-aligned proportions, concentrations and joint proportions.
#' @noRd
additive_hp_values <- function(x, fixed_conc, expand, ..., fixed_prop, xform, .function_name){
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
    fail("Fixed stressors not in x: ", paste(unknown, collapse = ", "))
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

  pred <- fixed_values(x, fixed_conc, fixed_prop, ..., use_supplied_proportions = TRUE)[comp_x]
  combine <- if(expand) expand.grid else list2DF
  prop_vals <- combine(lapply(pred, function(y) y$proportion))
  hc_vals <- combine(lapply(pred, function(y) y$est))
  additive_proportions <- 1 - apply(1 - prop_vals, MARGIN = 1, prod)

  bnec_prop <- names(fixed_prop)[vapply(x[names(fixed_prop)], inherits, logical(1), "bnecfit")]
  warn_censored(lapply(pred[bnec_prop], function(y) y$proportion[is.infinite(y$est)]),
                at = "proportion(s)", action = "They are returned as Inf.")
  list(proportions = prop_vals, concentrations = hc_vals,
       additive_proportions = additive_proportions)
}
