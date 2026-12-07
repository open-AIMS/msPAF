#' Calculates the additive hazard concentration, given a proportion(s) effected.
#'
#' @details
#' This function calculates the additive hazard concentrations, given a desired
#' proportion of the community effected or individual species endpoint effect 
#' values across two or more input ssds or concentration-response curves, 
#' as input via a named list.
#'
#' @inheritParams params
#' 
#' @importFrom dplyr across arrange bind_rows everything filter group_split mutate select
#' @importFrom modelbased zero_crossings
#' @importFrom stats setNames weighted.mean
#'
#' @export
additive_hc <- function(x, proportion = c(0.01, 0.05, 0.1, 0.2), 
                        resolution = 100, diff_error=1, 
                        fixed_prop = NA, fixed_conc = NA){
  names_all <- names(x)
  if(is.null(names_all) || anyNA(names_all) || any(names_all == "")){
    stop("x must be a named list")
  }
  if(!is.numeric(proportion) || is.complex(proportion) ||
     anyNA(proportion) || any(proportion <= 0 | proportion >= 1)){
    stop("proportion must have values strictly between 0 and 1")
  }

  if(length(x) == 1){
    if(!identical(fixed_prop, NA) || !identical(fixed_conc, NA)){
      stop("At least one stressor must be left free")
    }
    est <- predict_fun(x[[1]], proportion = proportion)$est
    return(bind_rows(setNames(list(est, proportion, as.factor(proportion)),
      c(names_all, "additive_proportions", "proportion")
    )))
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
  
  if(!is.null(names_fixedC)){
    # hp_fun() returns proportions on [0, 1], the scale predict_fun() takes.
    fixed_prop_add <- lapply(names_fixedC, FUN = function(k){
      hp_fun(x[[k]], conc = fixed_conc[[k]])$est
    })
    names(fixed_prop_add) <- names_fixedC 
    
    if(is.null(names_fixedP)){
      fixed_prop <- fixed_prop_add
    } else {
      keys <- unique(c(names(fixed_prop), names(fixed_prop_add)))
      # mapply() collapses equal-length vectors into a matrix unless
      # SIMPLIFY = FALSE, and fixed_prop[[y]] then returns one value.
      fixed_prop <- setNames(mapply(c, fixed_prop[keys], fixed_prop_add[keys],
                                    SIMPLIFY = FALSE), keys)
    }
  }

  cols <- c(names_all, "additive_proportions")

  lapply(proportion, FUN = function(p){
    upper <- p*1.1
    if(upper >= 1){
      # The midpoint can round to 1 for targets closest to 1.
      upper <- min((1 + p)/2, 1 - .Machine$double.eps/2)
    }
    pred_vals <-   lapply(names_all, FUN = function(y){
      y_fit <- x[[y]]

      if(is.null(names_fixed)){
        predict_fun(y_fit, proportion = seq(0.0001, upper, length = resolution))
      } else {
        if(is.null(fixed_prop[[y]])){
          predict_fun(y_fit, proportion = seq(0.0001, upper, length = resolution))
        } else {
          predict_fun(y_fit, proportion = fixed_prop[[y]])          
        }
      }
    }) 
    names(pred_vals) <- names_all
      
    prop_vals <- expand.grid(lapply(pred_vals, FUN = function(y){y$proportion}))
    hc_vals <- expand.grid(lapply(pred_vals, FUN = function(y){y$est}))
    additive_proportions <- 1 - apply(1-prop_vals, MARGIN = 1, prod) 
    hc_dat <- cbind(hc_vals, additive_proportions)  
    
    # arrange_all() is superseded, and its `.vars` argument was silently ignored
    # here (arrange_all() always sorts on every column). across(everything())
    # reproduces that exactly - verified identical on the ccme_boron/cadmium
    # baseline - without relying on a deprecated verb.
    tt <- hc_dat |>
          mutate(diff_vals=(additive_proportions-p)/p) |>
          mutate(proportion=as.factor(p))|> arrange(across(everything()))

    lapply(names_free, FUN = function(l){
        tt_l <- tt
        if(is.null(dim(tt[, setdiff(names_all, l)]))) {
          tt_l$fact_x <- as.factor(tt[, setdiff(names_all, l)])          
        } else {
          tt_l$fact_x <- as.factor(do.call("paste", tt[, setdiff(names_all, l)]))          
        }

        tt_list <- tt_l |> 
          group_split(fact_x)

        lapply(tt_list, FUN = function(k){
          z <-which(c(diff(sign(k$diff_vals)), 0) != 0)
         
          if(length(z)==1){ #change from >0
              dat.z <- k[c(z, z+1),]
              zc.z <- zero_crossings(dat.z$diff_vals)/2
              weights.z <- c(zc.z, zc.z+1)
                apply(dat.z[, cols], 
                      MARGIN=2, FUN = weighted.mean, w=weights.z)                
              
             } else {
               # Take the grid point closest to the target on either side;
               # the signed minimum picks the point furthest below it.
               if(min(abs(k$diff_vals))<(diff_error/100)){
                 k[which.min(abs(k$diff_vals)), cols]
               } else {
                 k[0, cols]
               }
             }
        }) |>
          # na.omit() was applied to the list here, which is a no-op on a list of
          # data frames; bind_rows() already drops NULL and zero-row elements.
          bind_rows()|>
          dplyr::filter((abs(additive_proportions-p)/p)<(diff_error/100)) |> 
          mutate(proportion = as.factor(p))          
      }) |> bind_rows()       
  }) |> bind_rows()
}




