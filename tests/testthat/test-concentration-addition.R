# Concentration addition as equal-effect toxic units. Every expected value is
# recomputed from ssdtools or toxval directly, so no test depends on the msPAF
# code path it checks.

# Hazard concentration of each stressor at one proportion, from ssdtools itself.
ssd_hazard <- function(fits, proportion) {
  vapply(fits, function(fit) {
    ssdtools::ssd_hc(fit, proportion = proportion)$est
  }, numeric(1))
}

test_that("additive_hc returns points that are one toxic unit in total", {
  skip_if_no_ssddata()
  fits <- test_fits()
  targets <- c(0.05, 0.1)
  out <- additive_hc(fits, proportion = targets, n_prop = 6, model = "ca")
  expect_named(out, c("boron", "cadmium", "additive_proportions", "proportion"))
  for (p in targets) {
    rows <- out[out$proportion == p, , drop = FALSE]
    hc <- ssd_hazard(fits, p)
    sums <- rows$boron / hc[["boron"]] + rows$cadmium / hc[["cadmium"]]
    expect_equal(sums, rep(1, nrow(rows)))
    expect_equal(rows$additive_proportions, rep(p, nrow(rows)))
  }
})

test_that("additive_hc axis points are the single-stressor hazard concentrations", {
  skip_if_no_ssddata()
  fits <- test_fits()
  p <- 0.1
  out <- additive_hc(fits, proportion = p, n_prop = 5, model = "ca")
  hc <- ssd_hazard(fits, p)
  last <- nrow(out)
  expect_equal(out$boron[c(1L, last)], c(0, hc[["boron"]]), ignore_attr = TRUE)
  expect_equal(out$cadmium[c(1L, last)], c(hc[["cadmium"]], 0), ignore_attr = TRUE)
  # The curve between the axis points is a straight line in concentration.
  expect_equal(out$cadmium, hc[["cadmium"]] * (1 - out$boron / hc[["boron"]]),
               ignore_attr = TRUE)
})

test_that("additive_hp inverts additive_hc under concentration addition", {
  skip_if_no_ssddata()
  fits <- test_fits()
  points <- additive_hc(fits, proportion = c(0.05, 0.2), n_prop = 4, model = "ca")
  back <- additive_hp(fits, expand = FALSE, model = "ca",
                      fixed_conc = list(boron = points$boron,
                                        cadmium = points$cadmium))
  expect_equal(back$additive_proportions,
               as.numeric(as.character(points$proportion)), tolerance = 1e-7)
})

test_that("additive_hc solves three free stressors on one plane", {
  skip_if_no_ssddata()
  fits <- test_fits3()
  p <- 0.1
  out <- additive_hc(fits, proportion = p, n_prop = 4, model = "ca")
  hc <- ssd_hazard(fits, p)
  conc <- as.matrix(out[names(fits)])
  expect_equal(as.vector(conc %*% (1 / hc)), rep(1, nrow(out)))
  # Each stressor's axis point, where it alone meets the target, is returned.
  for (k in names(fits)) {
    others <- setdiff(names(fits), k)
    alone <- conc[, k] == hc[[k]] & rowSums(conc[, others, drop = FALSE]) == 0
    expect_true(any(alone))
  }
})

test_that("additive_hc holds a fixed stressor at its own toxic units", {
  skip_if_no_ssddata()
  fits <- test_fits()
  p <- 0.1
  out <- additive_hc(fits, proportion = p, fixed_conc = list(boron = c(0.5, 1)),
                     model = "ca")
  hc <- ssd_hazard(fits, p)
  expect_equal(out$cadmium, hc[["cadmium"]] * (1 - out$boron / hc[["boron"]]),
               ignore_attr = TRUE)
})

test_that("additive_hc returns no rows where every stressor is fixed", {
  skip_if_no_ssddata()
  fits <- test_fits()
  out <- additive_hc(fits, proportion = 0.1, model = "ca",
                     fixed_conc = list(boron = 1), fixed_prop = list(cadmium = 0.05))
  expect_equal(nrow(out), 0L)
})

test_that("additive_hc drops a combination of fixed values that reaches the target", {
  skip_if_no_ssddata()
  fits <- test_fits()
  p <- 0.05
  out <- additive_hc(fits, proportion = p, fixed_conc = list(boron = c(1, 50)),
                     model = "ca")
  expect_equal(out$boron, 1)
  expect_gt(50, ssd_hazard(fits, p)[["boron"]])
})

test_that("contributions under concentration addition are the toxic units", {
  skip_if_no_ssddata()
  fits <- test_fits()
  out <- additive_contribution(fits, model = "ca",
                               fixed_conc = list(boron = c(1, 5), cadmium = 0.1))
  totals <- as.vector(tapply(out$relative_contribution, out$scenario, sum))
  expect_equal(totals, rep(100, length(totals)))
  expect_equal(as.vector(tapply(out$absolute_contribution, out$scenario, sum)),
               unique(out$additive_proportions))
  hc <- vapply(seq_len(nrow(out)), function(i) {
    ssdtools::ssd_hc(fits[[out$stressor[i]]],
                     proportion = out$additive_proportions[i])$est
  }, numeric(1))
  expect_equal(out$relative_contribution, out$conc / hc * 100, tolerance = 1e-6)
})

test_that("additive_predict interpolates the root the exact solver finds", {
  skip_if_no_ssddata()
  fits <- test_fits()
  targets <- c(0.05, 0.1, 0.5)
  out <- additive_predict(fits, proportion = targets, model = "ca")
  exact <- ca_joint_proportion(out[names(fits)], fits)
  expect_equal(out$additive_proportions, exact, tolerance = 1e-4)
  ia <- additive_predict(fits, proportion = targets)
  expect_equal(out[names(fits)], ia[names(fits)])
  expect_false(isTRUE(all.equal(out$additive_proportions, ia$additive_proportions)))
})

test_that("additive_predict interpolates one grid row on its own", {
  skip_if_no_ssddata()
  fits <- test_fits()
  one <- additive_predict(fits, proportion = 0.1, model = "ca")
  expect_equal(nrow(one), 1L)
  expect_equal(one$additive_proportions,
               ca_joint_proportion(one[names(fits)], fits), tolerance = 1e-4)
  single <- additive_predict(fits["boron"], proportion = 0.1, model = "ca")
  expect_equal(single$additive_proportions, 0.1, tolerance = 1e-4)
})

test_that("additive_predict gives concentration limits under concentration addition", {
  skip_if_no_ssddata()
  fits <- test_fits()
  set.seed(3)
  out <- additive_predict(fits, proportion = c(0.05, 0.1), model = "ca",
                          ci = TRUE, nboot = 100)
  expect_named(out, c("boron", "boron_lcl", "boron_ucl", "cadmium", "cadmium_lcl",
                      "cadmium_ucl", "additive_proportions", "censored"))
  expect_true(all(out$boron_lcl <= out$boron & out$boron <= out$boron_ucl))
  point <- additive_predict(fits, proportion = c(0.05, 0.1), model = "ca")
  expect_equal(out$additive_proportions, point$additive_proportions)
})

test_that("the default model reproduces Independent Action", {
  skip_if_no_ssddata()
  fits <- test_fits()
  conc <- list(boron = 1, cadmium = 0.1)
  prop <- list(boron = 0.1, cadmium = 0.2)
  expect_identical(additive_hc(fits, proportion = 0.1, n_prop = 20),
                   additive_hc(fits, proportion = 0.1, n_prop = 20, model = "ia"))
  expect_identical(additive_hp(fits, fixed_conc = conc),
                   additive_hp(fits, fixed_conc = conc, model = "ia"))
  expect_identical(additive_predict(fits, proportion = c(0.05, 0.1)),
                   additive_predict(fits, proportion = c(0.05, 0.1), model = "ia"))
  expect_identical(additive_contribution(fits, fixed_prop = prop),
                   additive_contribution(fits, fixed_prop = prop, model = "ia"))
})

test_that("an infinite hazard concentration contributes no toxic unit", {
  expect_equal(ca_toxic_unit_sum(matrix(c(1, 1), nrow = 1L), c(2, Inf)), 0.5)
  expect_equal(ca_toxic_unit_sum(matrix(c(1, 1), nrow = 1L), c(Inf, Inf)), 0)
})

test_that("additive_hc keeps a fixed stressor whose hazard concentration is censored", {
  skip_if_no_ssddata()
  fits <- test_fits()
  local_mocked_bindings(ca_hazard = function(x, proportion, ...) {
    matrix(rep(c(Inf, 4), each = length(proportion)), nrow = length(proportion),
           dimnames = list(NULL, names(x)))
  })
  out <- additive_hc(fits, proportion = 0.1, fixed_conc = list(boron = 3),
                     model = "ca")
  # boron takes no toxic unit, so cadmium alone meets the target.
  expect_equal(out$cadmium, 4)
  expect_equal(out$boron, 3)
})

test_that("additive_hc returns no point for a censored free stressor", {
  skip_if_no_ssddata()
  fits <- test_fits()
  local_mocked_bindings(ca_hazard = function(x, proportion, ...) {
    matrix(rep(c(2, Inf), each = length(proportion)), nrow = length(proportion),
           dimnames = list(NULL, names(x)))
  })
  expect_warning(
    out <- additive_hc(fits, proportion = 0.1, fixed_conc = list(boron = 1),
                       model = "ca"),
    "cannot take a share of the toxic units"
  )
  expect_equal(nrow(out), 0L)
})

test_that("additive_hc holds a censored free stressor at zero beside a finite one", {
  skip_if_no_ssddata()
  fits <- test_fits()
  local_mocked_bindings(ca_hazard = function(x, proportion, ...) {
    matrix(rep(c(2, Inf), each = length(proportion)), nrow = length(proportion),
           dimnames = list(NULL, names(x)))
  })
  expect_warning(
    out <- additive_hc(fits, proportion = 0.1, n_prop = 4, model = "ca"),
    "cannot take a share of the toxic units"
  )
  # Cadmium takes no toxic unit, so boron's axis point is still determined.
  expect_equal(out$boron, 2)
  expect_equal(out$cadmium, 0)
})

test_that("additive_hc returns no rows where every free stressor is censored", {
  skip_if_no_ssddata()
  fits <- test_fits()
  local_mocked_bindings(ca_hazard = function(x, proportion, ...) {
    matrix(Inf, nrow = length(proportion), ncol = length(x),
           dimnames = list(NULL, names(x)))
  })
  expect_warning(
    out <- additive_hc(fits, proportion = 0.1, n_prop = 4, model = "ca"),
    "cannot take a share of the toxic units"
  )
  expect_equal(nrow(out), 0L)
})

test_that("additive_hc gives no limits where a target returns no point", {
  skip_if_no_ssddata()
  fits <- test_fits()
  p <- 0.05
  above <- 2 * ssd_hazard(fits, p)[["boron"]]
  set.seed(5)
  empty <- additive_hc(fits, proportion = p, fixed_conc = list(boron = above),
                       model = "ca", ci = TRUE, nboot = 100)
  expect_equal(nrow(empty), 0L)
  # One empty target beside one with a point must still align the limits.
  out <- additive_hc(fits, proportion = c(p, 0.5), fixed_conc = list(boron = above),
                     model = "ca", ci = TRUE, nboot = 100)
  expect_equal(nrow(out), 1L)
  expect_equal(as.character(out$proportion), "0.5")
  expect_true(out$cadmium_lcl <= out$cadmium && out$cadmium <= out$cadmium_ucl)
})

test_that("a censored concentration leaves no toxic-unit sum", {
  skip_if_no_ssddata()
  fits <- test_fits()
  expect_identical(ca_joint_proportion(cbind(1, Inf), fits), NA_real_)
  expect_equal(additive_hp(fits, model = "ca",
                           fixed_conc = list(boron = 0, cadmium = 0))$additive_proportions,
               0)
})

test_that("concentration addition predicts no proportion at a fixed concentration", {
  skip_if_no_ssddata()
  fits <- test_fits()
  values <- fixed_values(fits, list(boron = c(1, 2)), NULL, need_proportions = FALSE)
  expect_true(all(is.na(values$boron$proportion)))
  expect_equal(values$boron$est, c(1, 2))
  local_mocked_bindings(hp_fun = function(...) stop("hp_fun was called"))
  expect_no_error(additive_hp(fits, model = "ca",
                              fixed_conc = list(boron = 1, cadmium = 0.1)))
})

test_that("concentration addition refuses the Independent Action controls", {
  skip_if_no_ssddata()
  fits <- test_fits()
  expect_error(additive_contribution(fits, model = "ca", method = "log",
                                     fixed_prop = list(boron = 0.1, cadmium = 0.2)),
               "each stressor's contribution is its toxic unit")
  expect_warning(additive_hc(fits, proportion = 0.1, diff_error = 2, model = "ca"),
                 "solves for each target exactly")
  expect_warning(additive_hc(fits, proportion = 0.1, n_prop = 5,
                             fixed_conc = list(boron = 1), model = "ca"),
                 "With one free stressor")
  expect_error(additive_hc(fits, proportion = 0.1, model = "both"),
               "should be one of")
})

test_that("concentration addition still refuses a list of two kinds of fit", {
  skip_if_no_ssddata()
  skip_if_no_drc()
  fits <- list(boron = test_fits()$boron, ryegrass = drc_fit())
  expect_error(additive_hc(fits, proportion = 0.1, model = "ca"),
               "mixes species sensitivity distributions")
})

test_that("concentration addition runs on concentration-response fits", {
  skip_if_no_drc()
  fits <- list(ryegrass = drc_fit(), survival = glm_fit())
  p <- 0.1
  out <- additive_hc(fits, proportion = p, n_prop = 4, model = "ca")
  hc <- vapply(fits, function(fit) {
    suppressWarnings(hc_fun(fit, proportion = p)$est)
  }, numeric(1))
  conc <- as.matrix(out[names(fits)])
  expect_equal(as.vector(conc %*% (1 / hc)), rep(1, nrow(out)))
  back <- additive_hp(fits, expand = FALSE, model = "ca",
                      fixed_conc = list(ryegrass = out$ryegrass,
                                        survival = out$survival))
  expect_equal(back$additive_proportions, rep(p, nrow(out)), tolerance = 1e-5)
  contributions <- additive_contribution(fits, model = "ca",
                                         fixed_conc = list(ryegrass = 1, survival = 1))
  expect_equal(sum(contributions$relative_contribution), 100)
})

test_that("the free stressor's limits are closed form in the paired draws", {
  skip_if_no_ssddata()
  fits <- test_fits()
  target <- 0.1
  nboot <- 100L
  fixed <- 0.5
  model_hc_draws <- hc_draws
  calls <- list()
  local_mocked_bindings(hc_draws = function(x, proportion, ...) {
    out <- model_hc_draws(x, proportion, ...)
    calls[[length(calls) + 1L]] <<- list(proportion = proportion, draws = out,
                                         seed = .Random.seed)
    out
  })
  set.seed(11)
  out <- additive_hc(fits, target, fixed_conc = list(boron = fixed), model = "ca",
                     ci = TRUE, nboot = nboot)
  expect_named(out, c("boron", "cadmium", "cadmium_lcl", "cadmium_ucl",
                      "additive_proportions", "proportion"))
  expect_length(calls, 2L)
  expect_equal(calls[[1L]]$proportion, target)
  expect_equal(calls[[2L]]$proportion, target)

  # Replay the pairing on the captured draws rather than bootstrapping again.
  assign(".Random.seed", calls[[2L]]$seed, envir = .GlobalEnv)
  counts <- vapply(calls, function(call) nrow(call$draws), integer(1))
  n <- min(nboot, counts)
  rows <- lapply(counts, function(count) sample.int(count, n))
  boron <- calls[[1L]]$draws[rows[[1L]], 1L]
  cadmium <- calls[[2L]]$draws[rows[[2L]], 1L]
  expected <- interval_limits(cadmium * pmax(0, 1 - fixed / boron), 0.95)
  expect_equal(c(out$cadmium_lcl, out$cadmium_ucl), expected)
  expect_lte(out$cadmium_lcl, out$cadmium)
  expect_gte(out$cadmium_ucl, out$cadmium)
})

test_that("a stressor fixed by proportion receives its own concentration limits", {
  skip_if_no_ssddata()
  fits <- test_fits()
  set.seed(12)
  out <- additive_hc(fits, 0.1, fixed_prop = list(boron = 0.05), model = "ca",
                     ci = TRUE, nboot = 100)
  expect_named(out, c("boron", "boron_lcl", "boron_ucl", "cadmium", "cadmium_lcl",
                      "cadmium_ucl", "additive_proportions", "proportion"))
  expect_equal(out$boron, ssd_hazard(fits, 0.05)[["boron"]], ignore_attr = TRUE)
  expect_lte(out$boron_lcl, out$boron)
  expect_gte(out$boron_ucl, out$boron)
})

test_that("additive_hp limits are the quantiles of the draw-wise crossings", {
  skip_if_no_ssddata()
  fits <- test_fits()
  conc <- list(boron = c(2, 10), cadmium = c(0.1, 0.5))
  nboot <- 100
  set.seed(31)
  out <- additive_hp(fits, fixed_conc = conc, expand = FALSE, model = "ca",
                     ci = TRUE, nboot = nboot)
  expect_named(out, c("boron", "cadmium", "additive_proportions",
                      "additive_proportions_lcl", "additive_proportions_ucl"))
  expect_true(all(out$additive_proportions_lcl <= out$additive_proportions &
                  out$additive_proportions <= out$additive_proportions_ucl))

  # Replay the same draws and solve the crossings again, so the test checks the
  # wiring rather than a stored number.
  set.seed(31)
  grid <- ca_draw_grid()
  draws <- lapply(fits, function(fit) hc_draws(fit, grid, nboot))
  paired <- pair_draws(draws, nboot, stressor_groups(fits))
  expected <- vapply(seq_along(conc$boron), function(i){
    sums <- conc$boron[i] / paired$boron + conc$cadmium[i] / paired$cadmium
    interval_limits(ca_cross(sums, grid)$proportion, 0.95)
  }, numeric(2))
  expect_equal(out$additive_proportions_lcl, expected[1L, ])
  expect_equal(out$additive_proportions_ucl, expected[2L, ])
})

test_that("concentration addition gives limits where every stressor is fixed by proportion", {
  skip_if_no_ssddata()
  fits <- test_fits()
  fixed <- list(boron = 0.05, cadmium = 0.05)
  set.seed(14)
  out <- additive_hp(fits, fixed_prop = fixed, model = "ca", ci = TRUE, nboot = 100)
  # Each stressor sits at its own HC05, so together they are two toxic units and
  # the joint proportion is above the proportion either was fixed at.
  expect_gt(out$additive_proportions, 0.05)
  expect_lt(out$additive_proportions_lcl, out$additive_proportions)
  expect_gt(out$additive_proportions_ucl, out$additive_proportions)
  # Independent Action treats a fixed proportion as exact, so its limits do not
  # separate from the estimate here.
  set.seed(14)
  ia <- additive_hp(fits, fixed_prop = fixed, ci = TRUE, nboot = 100)
  expect_equal(ia$additive_proportions_lcl, ia$additive_proportions)
  expect_equal(ia$additive_proportions_ucl, ia$additive_proportions)
})

test_that("ca_cross holds a crossing outside the grid at the bound it fell outside", {
  grid <- c(0.1, 0.5, 0.9)
  # Rows: never reaches one toxic unit, always above it, no toxic units at all,
  # and one missing sum.
  sums <- rbind(c(0.5, 0.3, 0.1), c(5, 3, 2), c(0, 0, 0), c(2, NA, 0.5))
  got <- ca_cross(sums, grid)
  expect_equal(got$proportion, c(0.1, 0.9, 0, NA_real_))
  expect_equal(got$below, 1)
  expect_equal(got$above, 1)
})

test_that("additive_hp warns where a draw crosses outside the proportions searched", {
  skip_if_no_ssddata()
  fits <- test_fits()
  grid <- ca_draw_grid()
  # Hold every draw's hazard concentrations below the fixed concentrations, so
  # no draw reaches one toxic unit within the grid.
  local_mocked_bindings(
    hc_draws = function(x, proportion, nboot, ...){
      matrix(1e-6, nrow = nboot, ncol = length(proportion))
    })
  expect_warning(
    out <- additive_hp(fits, fixed_conc = list(boron = 1, cadmium = 1),
                       model = "ca", ci = TRUE, nboot = 100),
    "crossed one toxic unit outside the proportions searched")
  expect_equal(out$additive_proportions_lcl, grid[length(grid)])
  expect_equal(out$additive_proportions_ucl, grid[length(grid)])
})
