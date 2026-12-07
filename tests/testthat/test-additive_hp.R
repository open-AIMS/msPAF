# additive_hp(): additive proportion affected at given concentrations
#
# NOTE: the CHARACTERISATION tests below lock in output that is KNOWN TO BE
# WRONG (see CLAUDE.md section 5, item 1). additive_hp() inherits the
# percentage-scale bug from hp_fun.fitdists() and currently returns large
# negative "proportions". They exist so the fix has a visible before/after.

test_that("additive_hp errors when x is not a named list", {
  skip_if_no_ssddata()
  expect_error(
    additive_hp(unname(test_fits()), fixed_conc = list(boron = 1, cadmium = 0.1)),
    "named list"
  )
})

test_that("additive_hp errors when fixed_conc is NULL", {
  skip_if_no_ssddata()
  expect_error(
    additive_hp(test_fits(), fixed_conc = NULL),
    "named list"
  )
})

test_that("additive_hp errors when fixed_conc omits a stressor", {
  skip_if_no_ssddata()
  expect_error(
    additive_hp(test_fits(), fixed_conc = list(boron = c(1, 5))),
    "must contain values for all elements"
  )
})

test_that("additive_hp expands to all combinations when expand = TRUE", {
  skip_if_no_ssddata()
  out <- suppress_hp_deprecation(additive_hp(test_fits(),
    fixed_conc = list(boron = c(1, 5), cadmium = c(0.1, 0.2))
  ))

  expect_equal(nrow(out), 4L)
  expect_equal(names(out), c("boron", "cadmium", "additive_proportions"))
  expect_equal(out$boron, c(1, 5, 1, 5))
  expect_equal(out$cadmium, c(0.1, 0.1, 0.2, 0.2))
})

test_that("additive_hp pairs concentrations elementwise when expand = FALSE", {
  skip_if_no_ssddata()
  out <- suppress_hp_deprecation(additive_hp(test_fits(),
    fixed_conc = list(boron = c(1, 5), cadmium = c(0.1, 0.2)),
    expand = FALSE
  ))

  expect_equal(nrow(out), 2L)
  expect_equal(out$boron, c(1, 5))
  expect_equal(out$cadmium, c(0.1, 0.2))
})

test_that("additive_hp returns visibly", {
  skip_if_no_ssddata()
  expect_true(
    suppress_hp_deprecation(
      withVisible(additive_hp(test_fits(), fixed_conc = list(boron = 1, cadmium = 0.1)))
    )$visible
  )
})

test_that("CHARACTERISATION: additive_hp returns negative, out-of-range values", {
  # UNDESIRABLE. These should be proportions on [0, 1]. They are not, because
  # hp_fun.fitdists() supplies percentages to 1 - prod(1 - p). Once fixed, the
  # first value should be 1 - (1 - 0.0389878) * (1 - 0.0114093) ~= 0.0499 and
  # this test should be replaced by the range assertion below it.
  skip_if_no_ssddata()
  out <- suppress_hp_deprecation(additive_hp(test_fits(),
    fixed_conc = list(boron = c(1, 5), cadmium = c(0.1, 0.2))
  ))

  expect_equal(out$additive_proportions,
    c(-4.78927155296, -38.37970443193, -16.79598004283, -120.05157406287),
    tolerance = 1e-8
  )
  expect_true(all(out$additive_proportions < 0))
})

test_that("CHARACTERISATION: additive_hp output is not a valid proportion", {
  # The assertion we WANT to hold. Flip expect_false to expect_true when the
  # percentage/proportion bug is fixed.
  skip_if_no_ssddata()
  out <- suppress_hp_deprecation(additive_hp(test_fits(),
    fixed_conc = list(boron = c(1, 5), cadmium = c(0.1, 0.2))
  ))

  expect_false(all(out$additive_proportions >= 0 & out$additive_proportions <= 1))
})

test_that("additive_hp keeps duplicate concentrations", {
  # ssd_hp() once rejected duplicate concentrations; additive_hp() calls it
  # one value at a time to avoid that.
  skip_if_no_ssddata()
  out <- suppress_hp_deprecation(additive_hp(test_fits(),
    fixed_conc = list(boron = c(1, 1), cadmium = 0.1)
  ))

  expect_equal(nrow(out), 2L)
  expect_equal(out$additive_proportions[1], out$additive_proportions[2])
})

test_that("additive_hp rejects unknown arguments for SSD fits", {
  skip_if_no_ssddata()
  expect_error(
    suppress_hp_deprecation(additive_hp(test_fits(),
      fixed_conc = list(boron = 1, cadmium = 0.1), not_an_argument = 3
    )),
    "must be unused"
  )
})

test_that("additive_hp reports unequal lengths when expand = FALSE", {
  skip_if_no_ssddata()
  expect_error(
    suppress_hp_deprecation(additive_hp(test_fits(),
      fixed_conc = list(boron = c(1, 5, 10), cadmium = c(0.1, 0.2)),
      expand = FALSE
    )),
    "same length.*boron = 3, cadmium = 2"
  )
})

test_that("additive_hp crosses unequal lengths when expand = TRUE", {
  skip_if_no_ssddata()
  out <- suppress_hp_deprecation(additive_hp(test_fits(),
    fixed_conc = list(boron = c(1, 5, 10), cadmium = c(0.1, 0.2)),
    expand = TRUE
  ))

  expect_equal(out$boron, c(1, 5, 10, 1, 5, 10))
  expect_equal(out$cadmium, c(0.1, 0.1, 0.1, 0.2, 0.2, 0.2))
})

test_that("CHARACTERISATION: additive_hp errors on bnecfit inputs", {
  # UNDESIRABLE. additive_hp() passes hp_fun() one concentration at a time,
  # and hp_fun.bnecfit() refuses fewer than two, so no bnecfit input works.
  # Expect a data frame with one row per combination.
  skip_if_no_bayesnec()
  fits <- bnec_fits()
  expect_error(
    additive_hp(list(nec = fits$nec, ecx = fits$ecx),
      fixed_conc = list(nec = c(1, 2), ecx = c(1, 2))
    ),
    "two or more concentrations"
  )
})
