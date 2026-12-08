#' Extracts the proportion effected given a defined toxicant concentration.
#' 
#' @details
#' This function calculates the proportion effected given a concentration of
#' a toxicant. In the case of an SSD, this returns the proportion of the 
#' community effected. In the case of concentration-response fit, this returns
#' the proportional effect on the endpoint, relative to control.
#' The result has one row per input concentration, in input order, including
#' duplicates.
#'
#' For a concentration-response fit of class `bnecfit`, the proportion affected
#' is `1 - response / control` with `type = "absolute"` (the default), or
#' `1 - (response - minimum) / (control - minimum)` with `type = "relative"`.
#' The control is the median predicted response at the lowest observed
#' concentration, and the minimum is that at the highest. These correspond to
#' the `"absolute"` and `"range"` types of `toxval::ecx()`, so `hp_fun()` and
#' [hc_fun()] share one definition of effect.
#'
#' Proportions are bounded to \[0, 1\], the range the Independent Action
#' equation requires (Negri et al. 2020). A value below 0, from a response
#' above the control as under hormesis, is set to 0. A value above 1 is set to
#' 1; under `type = "absolute"` a median above 1 means the predicted response
#' is below zero, and a warning is given.
#'
#' The classes `bayesnecgroupfit`, `bayesnechurdlefit` and `bayesnecjointfit`
#' contain more than one curve and are not supported.
#'
#' @references
#' Negri, A.P., Smith, R.A., King, O., Frangos, J., Warne, M.St.J. and
#' Uthicke, S. (2020). Adjusting tropical marine water quality guideline values
#' for elevated ocean temperatures. *Environmental Science & Technology*,
#' 54(2), 1102-1110. \doi{10.1021/acs.est.9b05961}
#'
#' @inheritParams params
#' 
#' @importFrom ssdtools ssd_hp
#' @importFrom bayesnec bnec_newdata
#' @importFrom brms posterior_epred
#' @importFrom dplyr bind_rows filter select mutate
#' @importFrom stats quantile
#' @importFrom tibble rownames_to_column
#' @importFrom tidyr pivot_longer pivot_wider starts_with
#'
#' @export
hp_fun <- function(x, conc, ...){
  UseMethod("hp_fun")
}

#' @noRd
#'
#' @export
hp_fun.fitdists <- function(x, conc, ...){
  # Without proportion = TRUE, ssd_hp() returns percentages (0-100), and the
  # additive_*() functions need proportions on [0, 1].
  ssd_hp(x, conc = conc, proportion = TRUE, ...)
}

#' @noRd
#'
#' @export
hp_fun.bnecfit <- function(x, conc, type = "absolute", ...){

  chk_bnec_class(x)
  type <- match.arg(type, c("absolute", "relative"))

  bnec_dat <- bnec_newdata(x, resolution = 2)
  var_names <- colnames(bnec_dat)
  if(length(var_names)==2){
    conc_dat <- data.frame(conc, tot = 1)
  } else {
    conc_dat <- data.frame(conc)
  }
  colnames(conc_dat) <- var_names   

  new_dat_limits <- bnec_dat
  new_dat <- conc_dat
  
  pred_vars_limits <- apply(posterior_epred(object = x, newdata = new_dat_limits,
                                     re_formula = NA), 
                     MARGIN = 2, FUN = quantile, probs = c(0.025, 0.5, 0.975))
  # posterior_epred() on a bayesmanecfit returns a malformed matrix for a
  # one-row newdata, so predict two copies and keep the first column.
  prediction_dat <- new_dat
  if(nrow(new_dat) == 1 && inherits(x, "bayesmanecfit")) {
    prediction_dat <- new_dat[c(1L, 1L), , drop = FALSE]
  }
  pred_draws <- posterior_epred(object = x, newdata = prediction_dat, re_formula = NA)
  pred_vars <- apply(pred_draws[, seq_len(nrow(new_dat)), drop = FALSE],
                     MARGIN = 2, FUN = quantile, probs = c(0.025, 0.5, 0.975))
  rownames(pred_vars_limits) <- c("lcl", "est", "ucl")
  # The proportion affected falls as the response rises, so the 2.5% quantile
  # of the response gives the upper limit of the proportion.
  rownames(pred_vars) <- c("ucl", "est", "lcl")
  colnames(pred_vars) <- paste0("X", seq_len(nrow(new_dat)))
  
  pred_dat <- pred_vars |>  
    data.frame() |>
    rownames_to_column(var="estimate") |> 
    pivot_longer(cols = starts_with("X"), names_to = "names", values_to = "value") |> 
    mutate(names=as.numeric(gsub("X", "", names))) 
  pred_dat$conc <- new_dat[pred_dat$names, 1]
  
  control_dat <- pred_vars_limits |>  
    data.frame() |>
    rownames_to_column(var="estimate") |> 
    pivot_longer(cols = starts_with("X"), names_to = "names", values_to = "value") |> 
    mutate(names=as.numeric(gsub("X", "", names))) 
  control_dat$conc <- new_dat_limits[control_dat$names, 1]
  
  control_val <- control_dat |> 
    filter(estimate=="est" & conc == min(conc)) |> 
    select(value) |> 
    unlist()
  min_val <- control_dat |> 
    filter(estimate=="est" & conc == max(conc)) |> 
    select(value) |> 
    unlist()
  
  if(type == "absolute") { min_val <- 0 } 
  
  dif_val <- control_val-min_val
  # Widen by input position so repeated concentrations retain separate rows.
  out <- pred_dat |>
    mutate(proportion=(1-(value - min_val)/dif_val)) |>
    select(names, estimate, proportion, conc) |>
    pivot_wider(names_from = estimate, values_from = proportion) |>
    select(conc, lcl, est, ucl)

  n_below_zero <- sum(out$est > 1)
  if(type == "absolute" && n_below_zero > 0) {
    warning("The median predicted response is below zero at ", n_below_zero,
            " concentration(s), giving a proportion affected above 1; set to 1. ",
            "A model whose response cannot fall below zero may suit these data better.",
            call. = FALSE)
  }

  # additive_*() apply 1 - prod(1 - p), which needs p on [0, 1].
  bounds <- c("lcl", "est", "ucl")
  out[bounds] <- lapply(out[bounds], function(p) pmin(pmax(p, 0), 1))
  out
}

