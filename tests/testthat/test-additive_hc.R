# additive_hc(): additive hazard concentrations at target proportions
#
# For two or more stressors these are co-dependence CURVES, not points, so the
# tests assert shape and tolerance rather than a single expected value.

test_that("additive_hc returns the expected columns and proportion levels", {
  skip_if_no_ssddata()
  out <- additive_hc(test_fits(), proportion = c(0.05, 0.1), n_prop = 50)

  expect_s3_class(out, "tbl_df")
  expect_equal(names(out), c("boron", "cadmium", "additive_proportions", "proportion"))
  expect_s3_class(out$proportion, "factor")
  expect_equal(levels(out$proportion), c("0.05", "0.1"))
})

test_that("additive_hc reproduces the ccme_boron/cadmium co-dependence curves", {
  # Row counts change with any fix to the crossing step, so none are stored.
  skip_if_no_ssddata()
  fits <- test_fits()
  p <- c(0.05, 0.1)
  out <- additive_hc(fits, proportion = p, n_prop = 50)

  target <- as.numeric(as.character(out$proportion))
  joint <- 1 - (1 - ssd_prop(fits$boron, out$boron)) *
    (1 - ssd_prop(fits$cadmium, out$cadmium))
  expect_true(all(abs(joint - target) / target < 0.005))

  # Each curve runs from the cadmium axis (boron 0) to the boron axis.
  for (i in seq_along(p)) {
    sub <- out[out$proportion == p[i], ]
    n <- nrow(sub)
    expect_equal(sub$boron[1], 0)
    expect_equal(sub$cadmium[1],
      ssdtools::ssd_hc(fits$cadmium, proportion = p[i])$est, tolerance = 1e-10
    )
    expect_equal(sub$cadmium[n], 0)
    expect_equal(sub$boron[n],
      ssdtools::ssd_hc(fits$boron, proportion = p[i])$est, tolerance = 1e-10
    )
    expect_equal(max(sub$boron), sub$boron[n], tolerance = 0.01)
    expect_equal(max(sub$cadmium), sub$cadmium[1], tolerance = 0.01)
  }
})

test_that("additive_hc keeps every point within diff_error of the target proportion", {
  # This is the function's actual contract: diff_error is the percent tolerance
  # used to accept a grid point as a valid hazard concentration.
  skip_if_no_ssddata()
  diff_error <- 1
  out <- additive_hc(test_fits(),
    proportion = c(0.05, 0.1), n_prop = 50, diff_error = diff_error
  )

  target <- as.numeric(as.character(out$proportion))
  rel_err <- abs(out$additive_proportions - target) / target

  expect_true(all(rel_err < diff_error / 100))
})

test_that("additive_hc tightening diff_error keeps fewer points", {
  skip_if_no_ssddata()
  loose <- additive_hc(test_fits(), proportion = 0.05, n_prop = 50, diff_error = 1)
  tight <- additive_hc(test_fits(), proportion = 0.05, n_prop = 50, diff_error = 0.1)

  expect_lte(nrow(tight), nrow(loose))
})

test_that("additive_hc trades off along the co-dependence curve", {
  # Higher concentrations of one stressor must be offset by lower
  # concentrations of the other for the joint effect to stay at the target.
  skip_if_no_ssddata()
  out <- additive_hc(test_fits(), proportion = 0.05, n_prop = 50)

  expect_lt(stats::cor(out$boron, out$cadmium), 0)
})

test_that("additive_hc points satisfy Independent Action at the returned concentrations", {
  # Recomputes the joint proportion from the returned concentrations, so this
  # stays valid when fixes change how many points the curve has.
  skip_if_no_ssddata()
  fits <- test_fits()
  out <- additive_hc(fits, proportion = c(0.05, 0.1), n_prop = 50)

  target <- as.numeric(as.character(out$proportion))
  joint <- 1 - (1 - ssd_prop(fits$boron, out$boron)) *
    (1 - ssd_prop(fits$cadmium, out$cadmium))

  expect_true(all(abs(joint - target) / target < 0.01))
})

test_that("additive_hc curve ends at the single-stressor hazard concentrations", {
  # Where one stressor is absent, the other takes its own hazard concentration.
  skip_if_no_ssddata()
  fits <- test_fits()
  p <- c(0.01, 0.05, 0.1, 0.2)
  out <- additive_hc(fits)

  expect_equal(levels(out$proportion), as.character(p))
  for (i in seq_along(p)) {
    sub <- out[out$proportion == p[i], ]
    on_boron <- sub[sub$cadmium == 0, ]
    on_cadmium <- sub[sub$boron == 0, ]
    expect_equal(nrow(on_boron), 1L)
    expect_equal(nrow(on_cadmium), 1L)
    expect_equal(on_boron$boron, hc_fun(fits$boron, proportion = p[i])$est,
      tolerance = 1e-10
    )
    expect_equal(on_cadmium$cadmium, hc_fun(fits$cadmium, proportion = p[i])$est,
      tolerance = 1e-10
    )
    expect_equal(c(on_boron$additive_proportions, on_cadmium$additive_proportions),
      rep(p[i], 2), tolerance = 1e-12
    )
  }
})

test_that("additive_hc puts exact axis predictions at both ends with signed concentrations", {
  testthat::local_mocked_bindings(predict_fun = function(x, proportion) {
    data.frame(est = proportion - x, proportion = proportion)
  })
  p <- 0.01
  out <- additive_hc(list(a = 0.02, b = 0.03), proportion = p, n_prop = 20)

  expect_gt(nrow(out), 2L)
  expect_identical(c(out$a[1], out$b[1]), c(0, p - 0.03))
  expect_identical(c(tail(out$a, 1), tail(out$b, 1)), c(p - 0.02, 0))
  expect_identical(out$additive_proportions[c(1, nrow(out))], rep(p, 2))
})

test_that("additive_hc gives each of three free stressors its own axis point", {
  skip_if_no_ssddata()
  fits <- test_fits3()
  p <- 0.05
  out <- additive_hc(fits, proportion = p, n_prop = 20)

  stressors <- names(fits)
  zeros <- rowSums(out[stressors] == 0)
  axis <- out[zeros == 2, ]
  expect_equal(nrow(axis), 3L)
  for (k in stressors) {
    expect_equal(axis[[k]][axis[[k]] > 0], hc_fun(fits[[k]], proportion = p)$est,
      tolerance = 1e-10
    )
  }
  expect_false(any(zeros == 3))
})

test_that("additive_hc axis points leave fixed stressors at their fixed values", {
  # With boron fixed at q, a free stressor alone must affect
  # 1 - (1 - p) / (1 - q) for the joint effect to equal p.
  skip_if_no_ssddata()
  fits <- test_fits3()
  p <- 0.1
  q <- c(0.01, 0.02)
  out <- additive_hc(fits, proportion = p, n_prop = 20,
    fixed_prop = list(boron = q)
  )

  axis <- out[out$cadmium == 0 | out$chloride == 0, ]
  expect_equal(nrow(axis), 4L)
  q_axis <- ssd_prop(fits$boron, axis$boron)
  expect_equal(sort(q_axis), rep(q, each = 2), tolerance = 1e-6)
  p_free <- 1 - (1 - p) / (1 - q_axis)
  on_cadmium <- axis$chloride == 0
  expect_equal(axis$cadmium[on_cadmium],
    ssdtools::ssd_hc(fits$cadmium, proportion = p_free[on_cadmium])$est, tolerance = 1e-6
  )
  expect_equal(axis$chloride[!on_cadmium],
    ssdtools::ssd_hc(fits$chloride, proportion = p_free[!on_cadmium])$est, tolerance = 1e-6
  )
  joint <- 1 - (1 - q_axis) * (1 - ssd_prop(fits$cadmium, axis$cadmium)) *
    (1 - ssd_prop(fits$chloride, axis$chloride))
  expect_equal(joint, rep(p, 4), tolerance = 1e-6)

  by_conc <- additive_hc(fits, proportion = p, n_prop = 20,
    fixed_conc = list(boron = 0.5)
  )
  axis_conc <- by_conc[by_conc$cadmium == 0 | by_conc$chloride == 0, ]
  expect_equal(axis_conc$boron, c(0.5, 0.5))
})

test_that("additive_hc returns no axis point where fixed stressors reach the target", {
  skip_if_no_ssddata()
  fits <- test_fits3()
  q <- c(0.01, 0.2)
  expect_no_error(
    out <- additive_hc(fits, proportion = 0.1, n_prop = 20,
      fixed_prop = list(boron = q)
    )
  )

  q_out <- ssd_prop(fits$boron, out$boron)
  expect_equal(unique(q_out), q[1], tolerance = 1e-6)
  expect_equal(sum(out$cadmium == 0 | out$chloride == 0), 2L)
})

test_that("additive_hc requires one distribution per SSD without averaging", {
  skip_if_no_ssddata()
  fits <- test_fits()
  expect_error(additive_hc(fits, 0.05, n_prop = 8, average = FALSE),
    "one curve per stressor"
  )
  selected <- lapply(fits, subset, delta = 0)
  expect_equal(
    additive_hc(fits, 0.05, n_prop = 8, average = FALSE, delta = 0),
    additive_hc(selected, 0.05, n_prop = 8, average = FALSE)
  )
})

test_that("additive_hc extends each curve below the grid's lowest proportion", {
  # Without the ladder the lowest positive concentration of a free stressor is
  # its hazard concentration at 0.0001, the lowest proportion the grid searches,
  # so a curve drawn on logarithmic axes ends part way across the panel.
  skip_if_no_ssddata()
  fits <- test_fits()
  p <- c(0.05, 0.1)
  out <- additive_hc(fits, proportion = p, n_prop = 50)

  for (i in seq_along(p)) {
    sub <- out[out$proportion == p[i], ]
    for (k in names(fits)) {
      lowest_grid <- ssdtools::ssd_hc(fits[[k]], proportion = 0.0001)$est
      expect_lt(min(sub[[k]][sub[[k]] > 0]), lowest_grid)
    }
  }
})

test_that("additive_hc ladder points invert Independent Action exactly", {
  # Each ladder point is predicted at the proportion one free stressor must
  # affect for the joint effect to equal the target with the other at q, so it
  # is exact rather than interpolated between grid rows.
  skip_if_no_ssddata()
  fits <- test_fits()
  p <- 0.05
  out <- additive_hc(fits, proportion = p, n_prop = 50)

  q_boron <- ssd_prop(fits$boron, out$boron)
  q_cadmium <- ssd_prop(fits$cadmium, out$cadmium)
  # Separate the last added proportion (3.16e-05) from the grid at 1e-04
  # without depending on the rounding of the inverse prediction.
  ladder <- pmin(q_boron, q_cadmium) < 5e-05 & out$boron > 0 & out$cadmium > 0
  expect_gt(sum(ladder), 0L)
  q <- pmin(q_boron, q_cadmium)[ladder]
  p_free <- pmax(q_boron, q_cadmium)[ladder]
  expect_equal(p_free, -expm1(log1p(-p) - log1p(-q)), tolerance = 1e-10)
  expect_equal(out$additive_proportions[ladder], rep(p, sum(ladder)),
    tolerance = 1e-10
  )
})

test_that("additive_hc keeps each curve ordered from one axis to the other", {
  skip_if_no_ssddata()
  fits <- test_fits()
  p <- c(0.05, 0.1)
  out <- additive_hc(fits, proportion = p, n_prop = 50)

  for (i in seq_along(p)) {
    sub <- out[out$proportion == p[i], ]
    n <- nrow(sub)
    expect_equal(sub$boron[1], 0)
    expect_equal(sub$cadmium[n], 0)
    expect_true(all(sub$boron[-1] > 0))
    expect_true(all(sub$cadmium[-n] > 0))
    expect_true(all(diff(sub$boron) >= 0))
    expect_true(all(diff(sub$cadmium) <= 0))
  }
})

test_that("additive_hc ladder points leave fixed stressors at their fixed values", {
  # Boron is fixed, so cadmium and chloride are the two free stressors and each
  # of boron's values gives its own ladder.
  skip_if_no_ssddata()
  fits <- test_fits3()
  p <- 0.1
  conc <- c(0.5, 1)
  out <- additive_hc(fits, proportion = p, n_prop = 20,
    fixed_conc = list(boron = conc)
  )

  q_cadmium <- ssd_prop(fits$cadmium, out$cadmium)
  q_chloride <- ssd_prop(fits$chloride, out$chloride)
  ladder <- pmin(q_cadmium, q_chloride) < 5e-05 &
    out$cadmium > 0 & out$chloride > 0
  expect_equal(sort(unique(out$boron[ladder])), conc)
  expect_equal(as.vector(table(out$boron[ladder])), rep(sum(ladder) / 2, 2))

  q_boron <- ssd_prop(fits$boron, out$boron[ladder])
  joint <- 1 - (1 - q_boron) * (1 - q_cadmium[ladder]) * (1 - q_chloride[ladder])
  expect_equal(joint, rep(p, sum(ladder)), tolerance = 1e-6)
})

test_that("additive_hc orders overlapping tails when little effect remains", {
  skip_if_no_ssddata()
  fits <- test_fits3()
  p <- 0.1
  fixed <- 0.09997
  out <- additive_hc(fits, proportion = p, n_prop = 10,
    fixed_prop = list(boron = fixed)
  )

  # The lowest grid row exceeds the target but falls within the default
  # tolerance. Check the order of the directly predicted points together.
  out <- out[abs(out$additive_proportions - p) < 1e-12, ]
  a <- ssd_prop(fits$cadmium, out$cadmium)
  b <- ssd_prop(fits$chloride, out$chloride)
  expect_true(any(a > 0 & b > 0))
  expect_true(all(diff(a) >= 0))
  expect_true(all(diff(b) <= 0))
  expect_equal(1 - (1 - fixed) * (1 - a) * (1 - b), rep(p, length(a)),
    tolerance = 1e-10
  )
})

test_that("additive_hc adds no ladder to three free stressors or to concentration addition", {
  # With three free stressors the rows are a sort rather than a path, and under
  # concentration addition the divisions of the toxic units end at the axes.
  skip_if_no_ssddata()
  fits <- test_fits3()
  p <- 0.1
  free <- additive_hc(fits, proportion = p, n_prop = 20)
  ca <- additive_hc(fits[c("boron", "cadmium")], proportion = p, model = "ca")

  for (k in names(fits)) {
    positive <- free[[k]][free[[k]] > 0]
    expect_gte(min(positive), ssdtools::ssd_hc(fits[[k]], proportion = 0.0001)$est)
  }
  expect_equal(min(ca$boron), 0)
  expect_equal(max(ca$boron), ssdtools::ssd_hc(fits$boron, proportion = p)$est,
    tolerance = 1e-6
  )
  toxic_units <- ca$boron / ssdtools::ssd_hc(fits$boron, proportion = p)$est +
    ca$cadmium / ssdtools::ssd_hc(fits$cadmium, proportion = p)$est
  expect_equal(toxic_units, rep(1, nrow(ca)), tolerance = 1e-10)
})

test_that("additive_hc with fixed_prop inverts Independent Action for the free stressor", {
  # With boron fixed at q, cadmium must affect 1 - (1 - p) / (1 - q) for the
  # joint effect to equal p.
  skip_if_no_ssddata()
  fits <- test_fits()
  p <- 0.05
  q <- c(0.01, 0.02)
  out <- additive_hc(fits, proportion = p, n_prop = 100, fixed_prop = list(boron = q))

  expect_equal(nrow(out), 2L)
  expect_equal(out$boron, ssdtools::ssd_hc(fits$boron, proportion = q)$est,
    tolerance = 1e-8
  )
  expect_equal(out$cadmium,
    ssdtools::ssd_hc(fits$cadmium, proportion = 1 - (1 - p) / (1 - q))$est,
    tolerance = 0.01
  )
  expect_equal(out$additive_proportions, rep(p, 2), tolerance = 0.01)
})

test_that("additive_hc with fixed_conc matches fixed_prop at the same proportions", {
  # Fixing boron at a concentration must give the same curve as fixing it at
  # the proportion ssd_hp() returns for that concentration.
  skip_if_no_ssddata()
  fits <- test_fits()
  conc <- c(0.5, 1)
  by_conc <- additive_hc(fits, proportion = 0.05, n_prop = 100,
    fixed_conc = list(boron = conc)
  )
  by_prop <- additive_hc(fits, proportion = 0.05, n_prop = 100,
    fixed_prop = list(boron = ssd_prop(fits$boron, conc))
  )

  expect_s3_class(by_conc, "tbl_df")
  expect_equal(names(by_conc), c("boron", "cadmium", "additive_proportions", "proportion"))
  expect_equal(nrow(by_conc), 2L)
  expect_equal(by_conc$boron, conc, tolerance = 1e-6)
  expect_equal(by_conc, by_prop, tolerance = 1e-10)
})

test_that("additive_hc combines fixed_prop and fixed_conc vectors of equal length", {
  # Boron is fixed by proportion and cadmium by concentration, two values
  # each, so chloride is solved for at all four combinations.
  skip_if_no_ssddata()
  fits <- test_fits3()
  p <- 0.1
  q_boron <- c(0.01, 0.02)
  conc_cadmium <- c(0.05, 0.1)
  out <- additive_hc(fits, proportion = p, n_prop = 100,
    fixed_prop = list(boron = q_boron),
    fixed_conc = list(cadmium = conc_cadmium)
  )

  expect_equal(nrow(out), 4L)
  expect_equal(sort(ssd_prop(fits$boron, out$boron)), rep(q_boron, each = 2),
    tolerance = 1e-6
  )
  expect_equal(sort(out$cadmium), rep(conc_cadmium, each = 2), tolerance = 1e-6)
  q_chloride <- 1 - (1 - p) / ((1 - ssd_prop(fits$boron, out$boron)) *
    (1 - ssd_prop(fits$cadmium, out$cadmium)))
  expect_equal(out$chloride,
    ssdtools::ssd_hc(fits$chloride, proportion = q_chloride)$est,
    tolerance = 0.01
  )
})

test_that("additive_hc keeps fixed concentrations even when an ECx is censored", {
  testthat::local_mocked_bindings(
    hp_fun = function(x, conc, ...) data.frame(est = rep(0.05, length(conc))),
    predict_fun = function(x, proportion, ...) {
      est <- if (x == "fixed") ifelse(proportion > 0.03, Inf, proportion) else proportion
      data.frame(proportion = proportion, est = est)
    }
  )
  out <- additive_hc(list(a = "fixed", b = "free"), proportion = 0.1,
    n_prop = 20, fixed_conc = list(a = c(2, 3)), fixed_prop = list(a = 0.02)
  )

  expect_equal(sort(out$a), c(0.02, 2, 3))
  expect_equal(out$b[match(c(2, 3), out$a)], rep((0.1 - 0.05) / (1 - 0.05), 2))
})

test_that("additive_hc refuses unsupported concentration scales", {
  fits <- list(a = fake_bnecfit(), b = fake_bnecfit())
  expect_error(additive_hc(fits, xform = log), "fitted units")
})

test_that("additive_hc handles three stressors", {
  skip_if_no_ssddata()
  fits <- test_fits3()
  out <- additive_hc(fits, proportion = 0.05, n_prop = 30)

  expect_equal(names(out),
    c("boron", "cadmium", "chloride", "additive_proportions", "proportion")
  )
  expect_gt(nrow(out), 0L)

  joint <- 1 - (1 - ssd_prop(fits$boron, out$boron)) *
    (1 - ssd_prop(fits$cadmium, out$cadmium)) *
    (1 - ssd_prop(fits$chloride, out$chloride))
  # diff_error (1%) is applied to the interpolated proportion, not to this
  # recomputed one; allow for interpolation error on the coarse grid.
  expect_true(all(abs(joint - 0.05) / 0.05 < 0.02))
})

test_that("additive_hc errors when a fixed name is not present in x", {
  skip_if_no_ssddata()
  expect_error(
    additive_hc(test_fits(), proportion = 0.05, fixed_prop = list(nickel = 0.01)),
    "fixed names are not present"
  )
})

test_that("additive_hc returns visibly", {
  skip_if_no_ssddata()
  expect_true(
    withVisible(additive_hc(test_fits(), proportion = 0.05, n_prop = 20))$visible
  )
})

test_that("additive_hc returns points that satisfy Independent Action on a coarse grid", {
  skip_if_no_ssddata()
  fits <- test_fits()
  out <- additive_hc(fits, proportion = 0.05, n_prop = 20)

  expect_gt(nrow(out), 0L)
  joint <- 1 - (1 - ssd_prop(fits$boron, out$boron)) *
    (1 - ssd_prop(fits$cadmium, out$cadmium))
  expect_true(all(abs(joint - 0.05) / 0.05 < 0.01))
})

test_that("additive_hc returns points for three stressors on a coarse grid", {
  skip_if_no_ssddata()
  fits <- test_fits3()
  out <- additive_hc(fits, proportion = 0.05, n_prop = 20)

  expect_gt(nrow(out), 0L)
  joint <- 1 - (1 - ssd_prop(fits$boron, out$boron)) *
    (1 - ssd_prop(fits$cadmium, out$cadmium)) *
    (1 - ssd_prop(fits$chloride, out$chloride))
  expect_true(all(abs(joint - 0.05) / 0.05 < 0.01))
})

test_that("additive_hc interpolates each crossing linearly", {
  # Weights that misplace the point between the bracketing rows gave a
  # recomputed error of 0.008 here.
  skip_if_no_ssddata()
  fits <- test_fits()
  p <- 0.05
  resolution <- 100
  out <- additive_hc(fits, proportion = p, n_prop = resolution)

  grid <- lapply(fits, function(f) {
    predict_fun(f, proportion = seq(0.0001, p * 1.1, length = resolution))$est
  })
  on_axis <- out$boron == 0 | out$cadmium == 0
  # Interpolation changes only the concentration being solved for.
  interpolated <- xor(out$boron %in% grid$boron, out$cadmium %in% grid$cadmium) & !on_axis
  joint <- 1 - (1 - ssd_prop(fits$boron, out$boron)) *
    (1 - ssd_prop(fits$cadmium, out$cadmium))

  expect_gt(sum(interpolated), 0L)
  expect_true(all(abs(joint[interpolated] - p) / p < 0.001))
  expect_equal(out$additive_proportions[interpolated],
    rep(p, sum(interpolated)), tolerance = 1e-5
  )
})

test_that("additive_hc falls back to the grid point closest to the target", {
  # At this resolution some grid groups never cross the target, but one of
  # their points is within diff_error of it.
  skip_if_no_ssddata()
  fits <- test_fits()
  p <- 0.05
  resolution <- 100
  out <- additive_hc(fits, proportion = p, n_prop = resolution)

  grid <- lapply(fits, function(f) {
    predict_fun(f, proportion = seq(0.0001, p * 1.1, length = resolution))$est
  })
  on_grid <- out[out$boron %in% grid$boron & out$cadmium %in% grid$cadmium, ]

  expect_gt(nrow(on_grid), 0L)
  expect_true(all(on_grid$additive_proportions != p))
  expect_true(all(abs(on_grid$additive_proportions - p) / p < 0.01))
})

test_that("crossing_points interpolates linearly between bracketing rows", {
  k <- data.frame(conc = c(1, 2), additive_proportions = c(0, 0.4),
    diff_vals = c(-1, 3)
  )
  out <- crossing_points(k, c("conc", "additive_proportions"), diff_error = 1)

  expect_equal(out$conc, 1.25)
  expect_equal(out$additive_proportions, 0.1)
})

test_that("crossing_points returns one row per crossing", {
  k <- data.frame(conc = 1:5, diff_vals = c(-1, 1, 3, -1, 1))
  out <- crossing_points(k, "conc", diff_error = 1)

  expect_equal(out$conc, c(1.5, 3.75, 4.5))
})

test_that("crossing_points returns a grid row at exactly the target once", {
  k <- data.frame(conc = 1:6, diff_vals = c(-2, 0, 2, 1, -1, 0))
  out <- crossing_points(k, "conc", diff_error = 1)

  expect_equal(out$conc, c(2, 4.5, 6))
})

test_that("crossing_points falls back to the closest grid row on either side", {
  cols <- "conc"
  below <- data.frame(conc = 1:3, diff_vals = c(-0.5, -0.2, -0.005))
  above <- data.frame(conc = 1:3, diff_vals = c(0.005, 0.2, 0.5))
  far <- data.frame(conc = 1:3, diff_vals = c(0.5, 0.2, 0.05))

  expect_equal(crossing_points(below, cols, diff_error = 1)$conc, 3L)
  expect_equal(crossing_points(above, cols, diff_error = 1)$conc, 1L)
  expect_equal(nrow(crossing_points(far, cols, diff_error = 1)), 0L)
})

test_that("additive_hc returns a curve for a target proportion above 1/1.1", {
  skip_if_no_ssddata()
  fits <- test_fits()
  p <- 0.95
  out <- additive_hc(fits, proportion = p)

  expect_gt(nrow(out), 0L)
  joint <- 1 - (1 - ssd_prop(fits$boron, out$boron)) *
    (1 - ssd_prop(fits$cadmium, out$cadmium))
  expect_true(all(abs(joint - p) / p < 0.02))
  expect_error(additive_hc(fits, proportion = 1), "proportion")
  expect_error(additive_hc(fits, proportion = 0), "proportion")
})

test_that("additive_hc returns hazard concentrations for a single stressor", {
  skip_if_no_ssddata()
  fits <- test_fits()["boron"]
  p <- c(0.05, 0.1)
  out <- additive_hc(fits, proportion = p)

  expect_s3_class(out, "tbl_df")
  expect_equal(names(out), c("boron", "additive_proportions", "proportion"))
  expect_equal(out$boron, predict_fun(fits$boron, proportion = p)$est)
  expect_equal(out$additive_proportions, p)
  expect_equal(out$proportion, as.factor(p))
  expect_error(
    additive_hc(fits, proportion = p, fixed_prop = list(boron = 0.01)),
    "at least one stressor must be left free", ignore.case = TRUE
  )
  expect_error(
    additive_hc(fits, proportion = p, fixed_conc = list(boron = 1)),
    "at least one stressor must be left free", ignore.case = TRUE
  )
})

test_that("additive_hc requires names for all stressors", {
  skip_if_no_ssddata()
  fits <- test_fits()

  expect_error(additive_hc(unname(fits), proportion = 0.05), "x must be a named list")
  names(fits)[1] <- ""
  expect_error(additive_hc(fits, proportion = 0.05), "x must be a named list")
})

test_that("additive_hc rejects a stressor named after one of its result columns", {
  fits <- list(a = NULL, b = NULL)
  for(name in c("additive_proportions", "proportion", "diff_vals")){
    names(fits)[2L] <- name
    # Such a stressor used to return the target or the search difference in
    # place of its concentrations, or abort inside dplyr.
    expect_error(additive_hc(fits, 0.05), "reserved column names")
    expect_error(additive_hc(fits, 0.05, ci = TRUE), "reserved column names")
  }
})

test_that("additive_hc keeps nearby fixed concentrations in separate slices", {
  testthat::local_mocked_bindings(predict_fun = function(x, proportion) {
    data.frame(est = proportion, proportion = proportion)
  })
  fixed <- c(0.02, 0.02 + .Machine$double.eps / 32)
  out <- additive_hc(list(a = NULL, b = NULL), proportion = 0.05,
    n_prop = 20, fixed_prop = list(a = fixed)
  )

  expect_identical(sort(out$a), fixed)
})

test_that("crossing_points skips invalid predictions without bridging gaps", {
  k <- data.frame(conc = c(1, 2, NA, 4), diff_vals = c(-0.1, NA, 0, 0.005))

  expect_equal(crossing_points(k, "conc", diff_error = 1)$conc, 4)
  expect_equal(nrow(crossing_points(k[2:3, ], "conc", diff_error = 1)), 0L)
})

test_that("additive_hc keeps distinct predictions at the same fixed concentration", {
  testthat::local_mocked_bindings(predict_fun = function(x, proportion) {
    data.frame(est = if (x) rep(2, length(proportion)) else proportion,
      proportion = proportion
    )
  })
  fixed <- c(0.02, 0.04)
  out <- additive_hc(list(a = TRUE, b = FALSE), proportion = 0.05,
    n_prop = 20, fixed_prop = list(a = fixed)
  )

  expect_equal(out$a, c(2, 2))
  expect_equal(out$b, (0.05 - fixed) / (1 - fixed))
})

test_that("additive_hc does not interpolate across a missing prediction", {
  testthat::local_mocked_bindings(predict_fun = function(x, proportion) {
    if (x) {
      return(data.frame(est = 2, proportion = 0.01))
    }
    data.frame(est = c(1, NA, 3), proportion = c(0.01, 0.05, 0.09))
  })
  out <- additive_hc(list(a = TRUE, b = FALSE), proportion = 0.05,
    n_prop = 3, fixed_prop = list(a = 0.01)
  )

  expect_equal(nrow(out), 0L)
})

test_that("additive_hc brackets small targets without losing precision", {
  testthat::local_mocked_bindings(predict_fun = function(x, proportion) {
    data.frame(est = proportion, proportion = proportion)
  })
  for (p in c(0.0001, 1e-20)) {
    out <- additive_hc(list(a = NULL, b = NULL), proportion = p, n_prop = 10)
    expect_gt(nrow(out), 0L)
    joint <- out$a + out$b - out$a * out$b
    expect_true(all(abs(joint - p) / p < 0.01))
  }
})

test_that("additive_hc treats stressor names as labels", {
  testthat::local_mocked_bindings(predict_fun = function(x, proportion) {
    data.frame(est = proportion, proportion = proportion)
  })
  fits <- list(a = NULL, b = NULL)
  expected <- additive_hc(fits, proportion = 0.05, n_prop = 12)
  for (name in c("deparse.level", "p", "diff_error")) {
    names(fits)[1] <- name
    out <- additive_hc(fits, proportion = 0.05, n_prop = 12)
    names(out)[1] <- "a"
    expect_identical(out, expected)
  }
})

test_that("additive_hc leaves censored grid points out of the search with one warning", {
  # Stressor a is censored above a proportion of 0.08, inside the grid for
  # target 0.1, so its crossing must not be interpolated towards Inf.
  testthat::local_mocked_bindings(predict_fun = function(x, proportion, ...) {
    est <- proportion
    if (identical(x, "censored")) est[proportion > 0.08] <- Inf
    data.frame(est = est, proportion = proportion)
  })
  fits <- list(a = "censored", b = "plain")
  warnings <- capture_warnings(
    out <- additive_hc(fits, proportion = c(0.05, 0.1), n_prop = 30)
  )

  expect_length(warnings, 1L)
  expect_match(warnings, "for a at target proportion(s) 0.1.", fixed = TRUE)
  expect_true(all(is.finite(out$a) & is.finite(out$b)))
  expect_true(all(out$a <= 0.08))
  joint <- out$a + out$b - out$a * out$b
  target <- as.numeric(as.character(out$proportion))
  expect_true(all(abs(joint - target) / target < 0.01))
  expect_setequal(levels(droplevels(out$proportion)), c("0.05", "0.1"))
})

test_that("additive_hc warns once when only the tail predictions are censored", {
  testthat::local_mocked_bindings(predict_fun = function(x, proportion) {
    est <- proportion
    if (x) est[proportion < 0.0001] <- Inf
    data.frame(proportion = proportion, est = est)
  })
  warnings <- capture_warnings(
    out <- additive_hc(list(a = TRUE, b = FALSE), proportion = 0.1, n_prop = 10)
  )
  expect_length(warnings, 1L)
  expect_match(warnings, "for a at target proportion(s) 0.1.", fixed = TRUE)
  expect_true(all(is.finite(out$a) & (out$a == 0 | out$a >= 0.0001)))
  expect_true(any(out$b > 0 & out$b < 0.0001))
})

test_that("additive_hc drops a censored target for a single stressor", {
  testthat::local_mocked_bindings(predict_fun = function(x, proportion, ...) {
    data.frame(est = ifelse(proportion > 0.08, Inf, proportion),
      proportion = proportion
    )
  })
  expect_warning(
    out <- additive_hc(list(a = NULL), proportion = c(0.05, 0.1)),
    "for a at target proportion(s) 0.1.", fixed = TRUE
  )

  expect_equal(out$a, 0.05)
  expect_equal(as.character(out$proportion), "0.05")
})

test_that("additive_hc matches single-stressor predictions by target", {
  testthat::local_mocked_bindings(predict_fun = function(x, proportion, ...) {
    data.frame(proportion = c(0.1, 0.03, 0.05), est = c(Inf, NA, 2))
  })
  expect_warning(
    out <- additive_hc(list(a = NULL), proportion = c(0.05, 0.1, 0.03, 0.05)),
    "for a at target proportion(s) 0.1.", fixed = TRUE
  )
  expect_equal(out$a, c(2, 2))
  expect_equal(out$additive_proportions, c(0.05, 0.05))
})

test_that("additive_hc on bnecfit inputs returns no censored concentration", {
  # The nec4param EC20 lies above 1.52, the upper limit passed to toxval::ecx(),
  # so the curve has an axis point for ecx only.
  skip_if_no_bayesnec()
  fits <- bnec_fits()
  warnings <- capture_warnings(
    out <- additive_hc(list(nec = fits$nec, ecx = fits$ecx), proportion = 0.2,
      n_prop = 10, x_range = c(fits$x_range[1], 1.52)
    )
  )

  expect_length(warnings, 1L)
  expect_match(warnings, "for nec at target proportion(s) 0.2.", fixed = TRUE)
  expect_gt(nrow(out), 0L)
  expect_true(all(is.finite(out$nec) & out$nec < 1.52))
  expect_true(all(is.finite(out$ecx)))
  expect_equal(sum(out$ecx == 0), 0L)
  expect_equal(sum(out$nec == 0), 1L)
  expect_equal(out$ecx[out$nec == 0],
    hc_fun(fits$ecx, proportion = 0.2, x_range = c(fits$x_range[1], 1.52))$est,
    tolerance = 1e-10
  )
  joint <- 1 - (1 - hp_fun(fits$nec, conc = out$nec)$est) *
    (1 - hp_fun(fits$ecx, conc = out$ecx)$est)
  expect_equal(joint, rep(0.2, nrow(out)), tolerance = 0.05)
})

test_that("additive_hc combines a drc and a glm stressor", {
  skip_if_no_drc()
  fits <- list(ryegrass = drc_fit(), survival = glm_fit())
  out <- additive_hc(fits, proportion = 0.2, n_prop = 20)

  expect_gt(nrow(out), 2L)
  expect_true(all(is.finite(out$survival) & is.finite(out$ryegrass)))
  expect_equal(out$ryegrass[out$survival == 0], hc_fun(drc_fit(), proportion = 0.2)$est)
  joint <- 1 - (1 - hp_fun(glm_fit(), conc = out$survival)$est) *
    (1 - hp_fun(drc_fit(), conc = out$ryegrass)$est)
  expect_equal(joint, rep(0.2, nrow(out)), tolerance = 0.02)
})

test_that("additive_hc holds a drc stressor at fixed concentrations", {
  skip_if_no_drc()
  # The ryegrass EC20 is about 1.97, so both fixed concentrations leave the glm
  # stressor an effect to contribute.
  fits <- list(ryegrass = drc_fit(), survival = glm_fit())
  conc <- c(0.5, 1)
  out <- additive_hc(fits, proportion = 0.2, n_prop = 20,
                     fixed_conc = list(ryegrass = conc))

  expect_equal(sort(unique(out$ryegrass)), conc)
  p_fixed <- hp_fun(drc_fit(), conc = out$ryegrass)$est
  expect_equal(1 - (1 - hp_fun(glm_fit(), conc = out$survival)$est) * (1 - p_fixed),
               rep(0.2, nrow(out)), tolerance = 0.02)
})

test_that("additive_hc meets the target for species B's two contaminants", {
  skip_if_no_bayesnec()
  species <- species_b_fits()
  fits <- list(contaminant_a = species$contaminant_a, contaminant_b = species$ecx)
  p <- 0.1
  diff_error <- 1
  out <- additive_hc(fits, proportion = p, n_prop = 20, diff_error = diff_error)
  fixed <- additive_hc(fits, proportion = p, n_prop = 20, diff_error = diff_error,
                       fixed_conc = list(contaminant_a = 80))

  expect_gt(nrow(out), 2L)
  expect_equal(unique(fixed$contaminant_a), 80)
  for (result in list(out, fixed)) {
    p_a <- hp_fun(fits$contaminant_a, result$contaminant_a)$est
    p_b <- hp_fun(fits$contaminant_b, result$contaminant_b)$est
    joint <- 1 - (1 - p_a) * (1 - p_b)
    expect_true(all(abs(joint - p) / p < diff_error / 100))
  }
})

test_that("additive_hc refuses a list that mixes an SSD and a concentration-response fit", {
  skip_if_no_ssddata()
  skip_if_no_drc()
  fits <- list(boron = test_fits()$boron, ryegrass = drc_fit())
  expect_error(additive_hc(fits, proportion = 0.1),
               "mixes species sensitivity distributions \\(boron\\) with concentration-response fits \\(ryegrass\\)")
})

expect_aims_targets <- function(fits, out, diff_error = 1) {
  expect_gt(nrow(out), 0L)
  p <- Map(function(fit, conc) {
    values <- unique(conc)
    ssd_prop(fit, values)[match(conc, values)]
  }, fits, out[names(fits)])
  joint <- 1 - (1 - p$aims_aluminium_marine) * (1 - p$aims_gallium_marine) *
    (1 - p$aims_molybdenum_marine)
  target <- as.numeric(as.character(out$proportion))
  expect_true(all(abs(joint - target) / target < diff_error / 100))
  p
}

test_that("additive_hc solves for molybdenum at fixed aluminium and gallium effects", {
  skip_if_no_ssddata()
  fits <- aims_fits()
  out <- additive_hc(fits, n_prop = 100, fixed_prop = list(
    aims_aluminium_marine = 0.01, aims_gallium_marine = c(0.01, 0.05)
  ))

  p <- expect_aims_targets(fits, out)
  expect_equal(unique(p$aims_aluminium_marine), 0.01, tolerance = 1e-6)
  expect_equal(sort(unique(p$aims_gallium_marine)), c(0.01, 0.05), tolerance = 1e-6)
})

test_that("additive_hc crosses both sets of fixed values for gallium and molybdenum", {
  skip_if_no_ssddata()
  fits <- aims_fits()
  out <- additive_hc(fits, n_prop = 100,
    fixed_prop = list(aims_molybdenum_marine = 0.01, aims_gallium_marine = c(0.01, 0.05)),
    fixed_conc = list(aims_molybdenum_marine = 10, aims_gallium_marine = 10)
  )

  p <- expect_aims_targets(fits, out)
  # Each stressor can take its fixed concentration or any of its fixed effects.
  # At 10% all six pairs leave some effect for aluminium.
  mo <- out$aims_molybdenum_marine == 10
  ga <- out$aims_gallium_marine == 10
  expect_equal(unique(p$aims_molybdenum_marine[!mo]), 0.01, tolerance = 1e-6)
  expect_equal(sort(unique(p$aims_gallium_marine[!ga])), c(0.01, 0.05), tolerance = 1e-6)
  at_target <- out$proportion == "0.1"
  expect_true(any(ga[at_target]))
  pairs <- table(mo[at_target], out$aims_gallium_marine[at_target])
  expect_equal(dim(pairs), c(2L, 3L))
  expect_true(all(pairs == 1L))
})

test_that("additive_hc solves for aluminium at fixed molybdenum and gallium concentrations", {
  skip_if_no_ssddata()
  fits <- aims_fits()
  out <- additive_hc(fits, n_prop = 100, fixed_conc = list(
    aims_molybdenum_marine = 1, aims_gallium_marine = 1
  ))

  expect_aims_targets(fits, out)
  expect_true(all(out$aims_molybdenum_marine == 1))
  expect_true(all(out$aims_gallium_marine == 1))
})

test_that("additive_hc returns a curve for each fixed gallium effect at 5% tolerance", {
  skip_if_no_ssddata()
  fits <- aims_fits()
  out <- additive_hc(fits, n_prop = 30, diff_error = 5,
                     fixed_prop = list(aims_gallium_marine = c(0.01, 0.05)))

  p <- expect_aims_targets(fits, out, diff_error = 5)
  expect_equal(sort(unique(p$aims_gallium_marine)), c(0.01, 0.05), tolerance = 1e-6)
  curves <- table(out$proportion, out$aims_gallium_marine)
  expect_true(all(curves[c("0.1", "0.2"), ] > 2L))
})

test_that("additive_hc meets the joint target for the two species A fits", {
  skip_if_no_bayesnec()
  fits <- species_a_fits()[c("contaminant_a", "contaminant_b")]
  p <- 0.1
  diff_error <- 1
  out <- additive_hc(fits, proportion = p, n_prop = 20, diff_error = diff_error)

  expect_gt(nrow(out), 2L)
  a <- hp_fun(fits$contaminant_a, out$contaminant_a)$est
  b <- hp_fun(fits$contaminant_b, out$contaminant_b)$est
  joint <- 1 - (1 - a) * (1 - b)
  # toxval::ecx() places a small ECx of a nec4param fit too low (see the
  # CHARACTERISATION test in test-hp_fun.R), so rows where contaminant A's
  # effect is between 0 and 0.02 are not checked.
  checked <- out$contaminant_a == 0 | a >= 0.02
  expect_gt(sum(checked), 20L)
  expect_true(all(abs(joint[checked] - p) / p < diff_error / 100))
})

test_that("additive_hc refuses resolution when no fit uses toxval", {
  skip_if_no_ssddata()
  expect_error(additive_hc(test_fits(), proportion = 0.1, resolution = 50), "Use `n_prop`")
})

test_that("additive_hc warns when resolution is coarser than toxval's default", {
  skip_if_no_bayesnec()
  fit <- bnec_fits()$ecx
  expect_warning(additive_hc(list(ecx = fit), proportion = 0.1, resolution = 50),
                 "fewer concentrations than toxval's default of 500")
})

test_that("additive_hc passes resolution to toxval for a concentration-response fit", {
  # A finer toxval grid places the EC0.5 of the nec4param fit above the
  # threshold of most realisations, where the default grid places it below.
  skip_if_no_bayesnec()
  fit <- species_a_fits()$contaminant_a
  fine <- additive_hc(list(a = fit), proportion = 0.005, resolution = 2000)
  default <- additive_hc(list(a = fit), proportion = 0.005)

  expect_equal(fine$a, hc_fun(fit, 0.005, resolution = 2000)$est)
  expect_gt(fine$a, default$a)
  expect_gt(hp_fun(fit, fine$a)$est, 0.003)
})
