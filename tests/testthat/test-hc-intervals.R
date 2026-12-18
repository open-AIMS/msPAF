test_that("additive_hc combines SSD draws at a fixed concentration", {
  skip_if_no_ssddata()
  fits <- test_fits()
  target <- 0.1
  nboot <- 200L
  n_prop <- 100L
  model_hp_draws <- hp_draws
  model_hc_draws <- hc_draws
  bootstrap <- new.env()
  testthat::local_mocked_bindings(
    hp_draws = function(...){
      bootstrap$fixed <- model_hp_draws(...)
      bootstrap$fixed
    },
    hc_draws = function(x, proportion, ...){
      bootstrap$grid <- proportion
      bootstrap$curve <- model_hc_draws(x, proportion, ...)
      bootstrap$seed <- .Random.seed
      bootstrap$curve
    }
  )
  set.seed(16)
  out <- additive_hc(fits, target, n_prop = n_prop,
    fixed_conc = list(cadmium = 0.12), ci = TRUE, nboot = nboot
  )
  point <- additive_hc(fits, target, n_prop = n_prop, fixed_conc = list(cadmium = 0.12))
  expect_identical(out[names(point)], point)
  expect_named(out, c("boron", "boron_lcl", "boron_ucl", "cadmium",
    "additive_proportions", "proportion"))

  fixed <- bootstrap$fixed[, 1L]
  residual <- (target - fixed) / (1 - fixed)
  bounds <- range(residual[residual > 0])
  grid <- if(bounds[2L] / bounds[1L] > 10){
    exp(seq(log(bounds[1L]), log(bounds[2L]), length.out = n_prop))
  } else {
    seq(bounds[1L], bounds[2L], length.out = n_prop)
  }
  grid[c(1L, n_prop)] <- bounds
  expect_equal(bootstrap$grid, grid)
  curve <- bootstrap$curve
  n <- min(length(residual), nrow(curve), nboot)
  # Replay the permutations of the same draw matrices without refitting.
  assign(".Random.seed", bootstrap$seed, envir = .GlobalEnv)
  residual <- residual[sample.int(length(residual), n)]
  curve <- curve[sample.int(nrow(curve), n), , drop = FALSE]
  conc <- numeric(n)
  for(i in which(residual > 0)){
    conc[i] <- stats::approx(grid, curve[i, ], xout = residual[i])$y
  }
  expected <- stats::quantile(conc, c(0.025, 0.975), names = FALSE)
  expect_equal(c(out$boron_lcl, out$boron_ucl), expected)
})

test_that("additive_hc gives zero in draws where fixed stressors reach the target", {
  skip_if_no_ssddata()
  set.seed(16)
  out <- additive_hc(test_fits(), 0.1, n_prop = 30,
    fixed_conc = list(cadmium = 0.2), ci = TRUE, nboot = 100
  )
  expect_equal(out$boron_lcl, 0)
  expect_gt(out$boron_ucl, 0)
})

test_that("additive_hc evaluates the exact remaining effect for fixed proportions", {
  skip_if_no_ssddata()
  fits <- test_fits()
  set.seed(16)
  out <- additive_hc(fits, 0.1, fixed_prop = list(cadmium = 0.04),
    ci = TRUE, nboot = 100
  )
  set.seed(16)
  expected <- hc_fun(fits$boron, (0.1 - 0.04) / (1 - 0.04), ci = TRUE, nboot = 100)
  expect_equal(c(out$boron_lcl, out$boron_ucl), c(expected$lcl, expected$ucl))
  expect_named(out, c("boron", "boron_lcl", "boron_ucl", "cadmium",
    "cadmium_lcl", "cadmium_ucl", "additive_proportions", "proportion"))
  expect_lt(out$cadmium_lcl, out$cadmium_ucl)
})

test_that("additive_hc intervals require exactly one free stressor", {
  set.seed(16)
  fits <- list(a = NULL, b = NULL)
  expect_error(additive_hc(fits, 0.1, ci = TRUE), "Free stressors: a, b", fixed = TRUE)
  expect_error(additive_hc(fits, 0.1, ci = TRUE, fixed_conc = list(a = 1, b = 2)),
    "Free stressors: none", fixed = TRUE
  )
  names(fits)[2L] <- "a_lcl"
  expect_error(additive_hc(fits, 0.1, ci = TRUE), "reserved for interval columns")
})

test_that("additive_hc combines the species A posterior draws", {
  skip_if_no_bayesnec()
  species <- species_a_fits()
  fits <- species[c("contaminant_a", "contaminant_b")]
  set.seed(16)
  out <- additive_hc(fits, 0.2, n_prop = 5,
    fixed_conc = list(contaminant_b = 25),
    ci = TRUE, nboot = 100
  )
  expect_equal(nrow(out), 1L)
  expect_true(all(is.finite(c(out$contaminant_a_lcl, out$contaminant_a_ucl))))
  expect_lte(out$contaminant_a_lcl, out$contaminant_a_ucl)
})

test_that("additive_hc attaches limits to fixed prediction rows with equal concentrations", {
  testthat::local_mocked_bindings(
    predict_fun = function(x, proportion, ...){
      data.frame(est = if(x == "fixed") rep(2, length(proportion)) else proportion,
                 proportion = proportion)
    },
    hp_fun = function(x, conc, ...){
      data.frame(est = rep(0.06, length(conc)))
    },
    hp_draws = function(x, conc, nboot, ...){
      matrix(0.06, nrow = nboot, ncol = length(conc))
    },
    hc_draws = function(x, proportion, nboot, ...){
      matrix(rep(proportion, each = nboot), nrow = nboot)
    },
    concentration_limits = function(x, proportion, ...){
      cbind(proportion, 2 * proportion)
    }
  )
  fixed_prop <- c(0.02, 0.04)
  target <- c(0.05, 0.1)
  set.seed(16)
  out <- additive_hc(list(a = "fixed", b = "free"), target,
    fixed_prop = list(a = fixed_prop), fixed_conc = list(a = 2), ci = TRUE
  )
  expect_equal(out$a, rep(2, 5))
  expect_equal(out$a_lcl, c(rep(fixed_prop, 2), NA))
  p <- c(rep(fixed_prop, 2), 0.06)
  expect_equal(out$b_lcl, (rep(target, c(2, 3)) - p) / (1 - p))
  expect_equal(out$b_ucl, out$b_lcl)
})

test_that("free-stressor interpolation retains zero, missing and censored draws", {
  grid <- c(0.05, 0.1, 0.2)
  p <- c(0, NA, 0.075, 0.1, 0.15, 0.2)
  curve <- rbind(c(1, 2, Inf), c(1, 2, 3), c(1, 2, 3), c(1, 2, Inf),
                 c(Inf, 2, 3), c(1, 2, 3))
  first_censored <- c(3, NA, NA, 3, 1, NA)
  expect_equal(hc_curve_concentrations(p, grid, curve, first_censored),
    c(0, NA, 1.5, 2, Inf, 3)
  )
})

test_that("a proportion outside the free-stressor grid takes the nearest column", {
  grid <- c(0.05, 0.1, 0.2)
  curve <- matrix(c(1, 2, 3), nrow = 3L, ncol = 3L, byrow = TRUE)
  censored <- rep(NA_integer_, 3L)
  # The grid spans every achievable proportion, so these cover arithmetic edges
  # only: neither a 0/0 interpolation nor a column beyond the last.
  expect_equal(hc_curve_concentrations(c(0.05, 0.01, 0.3), grid, curve, censored),
    c(1, 1, 3)
  )
  single <- matrix(c(4, 5, 6), ncol = 1L)
  expect_equal(hc_curve_concentrations(c(0.1, 0.1, 0.2), 0.1, single, censored),
    c(4, 5, 6)
  )
})

test_that("additive_hc intervals follow each combination of two fixed stressors", {
  skip_if_no_ssddata()
  fits <- test_fits3()
  # Two values on one fixed stressor: hc_intervals() must read each returned
  # row's own fixed draw column, not the first.
  fixed <- list(cadmium = c(0.005, 0.02), chloride = 20)
  point <- additive_hc(fits, 0.1, n_prop = 50, fixed_conc = fixed)
  set.seed(16)
  out <- additive_hc(fits, 0.1, n_prop = 50, fixed_conc = fixed, ci = TRUE, nboot = 100)

  expect_identical(out[names(point)], point)
  expect_named(out, c("boron", "boron_lcl", "boron_ucl", "cadmium", "chloride",
    "additive_proportions", "proportion"))
  expect_equal(out$cadmium, fixed$cadmium)
  expect_true(all(out$boron_lcl <= out$boron & out$boron <= out$boron_ucl))
  # More cadmium leaves less of the target for boron, at every limit.
  expect_gt(out$boron_lcl[1], out$boron_lcl[2])
  expect_gt(out$boron_ucl[1], out$boron_ucl[2])
})

test_that("additive_hc refuses two crossings in one combination of fixed values", {
  testthat::local_mocked_bindings(
    # A free stressor whose concentration falls as the proportion rises, which a
    # coarse toxval resolution can give, puts two sign changes in one slice.
    predict_fun = function(x, proportion, ...){
      est <- if(identical(x, "fixed")) rep(1, length(proportion)) else
        proportion * c(1, 40)[1 + seq_along(proportion) %% 2]
      data.frame(proportion = proportion, est = est)
    },
    hp_fun = function(x, conc, ...) data.frame(est = rep(0.04, length(conc))),
    hp_draws = function(x, conc, nboot, ...) matrix(0.04, nboot, length(conc)),
    hc_draws = function(x, proportion, nboot, ...){
      matrix(rep(proportion, each = nboot), nboot)
    }
  )
  set.seed(16)
  expect_error(
    additive_hc(list(a = "fixed", b = "free"), 0.1, n_prop = 9,
      fixed_conc = list(a = 1), ci = TRUE, nboot = 100
    ),
    "more than one crossing"
  )
})
