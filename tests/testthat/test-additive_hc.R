# additive_hc(): additive hazard concentrations at target proportions
#
# For two or more stressors these are co-dependence CURVES, not points, so the
# tests assert shape and tolerance rather than a single expected value.
#
# NOTE: the CHARACTERISATION test at the bottom locks in an outright failure of
# the fixed_conc branch (CLAUDE.md section 5, item 1).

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

test_that("CHARACTERISATION: additive_hc(fixed_conc = ) errors", {
  # UNDESIRABLE. The fixed_conc branch calls hp_fun() and feeds the result
  # straight back in as a proportion. Because hp_fun.fitdists() returns
  # percentages, the values exceed predict()'s [0, 1] domain and the function
  # aborts. This branch is currently unusable; expect it to start working when
  # item 1 is fixed.
  skip_if_no_ssddata()
  expect_error(
    suppress_hp_deprecation(
      additive_hc(test_fits(),
        proportion = 0.05, resolution = 50,
        fixed_conc = list(boron = c(1, 5))
      )
    ),
    "between 0 and 1"
  )
})
