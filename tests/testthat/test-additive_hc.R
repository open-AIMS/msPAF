# additive_hc(): additive hazard concentrations at target proportions
#
# For two or more stressors these are co-dependence CURVES, not points, so the
# tests assert shape and tolerance rather than a single expected value.
#
# NOTE: the CHARACTERISATION tests at the bottom lock in behaviour believed to
# be wrong. Each says what it should assert once the fault is fixed.

test_that("additive_hc returns the expected columns and proportion levels", {
  skip_if_no_ssddata()
  out <- additive_hc(test_fits(), proportion = c(0.05, 0.1), resolution = 50)

  expect_s3_class(out, "tbl_df")
  expect_equal(names(out), c("boron", "cadmium", "additive_proportions", "proportion"))
  expect_s3_class(out$proportion, "factor")
  expect_equal(levels(out$proportion), c("0.05", "0.1"))
})

test_that("additive_hc reproduces the ccme_boron/cadmium co-dependence curves", {
  skip_if_no_ssddata()
  out <- additive_hc(test_fits(), proportion = c(0.05, 0.1), resolution = 50)

  expect_equal(nrow(out), 150L)
  expect_equal(as.integer(table(out$proportion)), c(74L, 76L))
  expect_equal(range(out$boron),
    c(0.00227016706682, 2.38970035308),
    tolerance = 1e-6
  )
  expect_equal(range(out$cadmium),
    c(0.000636603482595, 0.276761200626),
    tolerance = 1e-6
  )
})

test_that("additive_hc keeps every point within diff_error of the target proportion", {
  # This is the function's actual contract: diff_error is the percent tolerance
  # used to accept a grid point as a valid hazard concentration.
  skip_if_no_ssddata()
  diff_error <- 1
  out <- additive_hc(test_fits(),
    proportion = c(0.05, 0.1), resolution = 50, diff_error = diff_error
  )

  target <- as.numeric(as.character(out$proportion))
  rel_err <- abs(out$additive_proportions - target) / target

  expect_true(all(rel_err < diff_error / 100))
})

test_that("additive_hc tightening diff_error keeps fewer points", {
  skip_if_no_ssddata()
  loose <- additive_hc(test_fits(), proportion = 0.05, resolution = 50, diff_error = 1)
  tight <- additive_hc(test_fits(), proportion = 0.05, resolution = 50, diff_error = 0.1)

  expect_lte(nrow(tight), nrow(loose))
})

test_that("additive_hc trades off along the co-dependence curve", {
  # Higher concentrations of one stressor must be offset by lower
  # concentrations of the other for the joint effect to stay at the target.
  skip_if_no_ssddata()
  out <- additive_hc(test_fits(), proportion = 0.05, resolution = 50)

  expect_lt(stats::cor(out$boron, out$cadmium), 0)
})

test_that("additive_hc points satisfy Independent Action at the returned concentrations", {
  # Recomputes the joint proportion from the returned concentrations, so this
  # stays valid when fixes change how many points the curve has.
  skip_if_no_ssddata()
  fits <- test_fits()
  out <- additive_hc(fits, proportion = c(0.05, 0.1), resolution = 50)

  target <- as.numeric(as.character(out$proportion))
  joint <- 1 - (1 - ssd_prop(fits$boron, out$boron)) *
    (1 - ssd_prop(fits$cadmium, out$cadmium))

  expect_true(all(abs(joint - target) / target < 0.01))
})

test_that("additive_hc curve ends at the single-stressor hazard concentrations", {
  # At each end of the curve the other stressor is at the bottom of its grid
  # (proportion 0.0001), so the free one is close to its own HCp.
  skip_if_no_ssddata()
  fits <- test_fits()
  out <- additive_hc(fits, proportion = 0.05, resolution = 50)

  expect_equal(max(out$boron), ssdtools::ssd_hc(fits$boron, proportion = 0.05)$est,
    tolerance = 0.01
  )
  expect_equal(max(out$cadmium), ssdtools::ssd_hc(fits$cadmium, proportion = 0.05)$est,
    tolerance = 0.01
  )
})

test_that("additive_hc with fixed_prop inverts Independent Action for the free stressor", {
  # With boron fixed at q, cadmium must affect 1 - (1 - p) / (1 - q) for the
  # joint effect to equal p.
  skip_if_no_ssddata()
  fits <- test_fits()
  p <- 0.05
  q <- c(0.01, 0.02)
  out <- additive_hc(fits, proportion = p, resolution = 100, fixed_prop = list(boron = q))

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
  by_conc <- additive_hc(fits, proportion = 0.05, resolution = 100,
    fixed_conc = list(boron = conc)
  )
  by_prop <- additive_hc(fits, proportion = 0.05, resolution = 100,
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
  out <- additive_hc(fits, proportion = p, resolution = 100,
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

test_that("additive_hc handles three stressors", {
  skip_if_no_ssddata()
  fits <- test_fits3()
  out <- additive_hc(fits, proportion = 0.05, resolution = 30)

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
    withVisible(additive_hc(test_fits(), proportion = 0.05, resolution = 20))$visible
  )
})

test_that("CHARACTERISATION: additive_hc returns no rows on a coarse grid", {
  # UNDESIRABLE. The interpolation weights c(zc/2, zc/2 + 1) put every point
  # two thirds to three quarters of the way to the second grid row, and the
  # diff_error filter then drops them all. With linear weights
  # c(2 - zc, zc - 1) this returns 36 rows; assert that instead.
  skip_if_no_ssddata()
  out <- additive_hc(test_fits(), proportion = 0.05, resolution = 20)

  expect_equal(nrow(out), 0L)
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
