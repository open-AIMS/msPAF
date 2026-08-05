# hp_fun(): concentration -> proportion affected
#
# NOTE: two tests below are marked CHARACTERISATION. They lock in behaviour that
# is believed to be WRONG (see CLAUDE.md section 5, item 1) so that we can see
# exactly what moves when it is fixed. They are not a statement of intent.

test_that("hp_fun is generic with fitdists and bnecfit methods", {
  expect_true(isGeneric("hp_fun") || is.function(hp_fun))
  expect_true("hp_fun.fitdists" %in% as.character(utils::methods("hp_fun")))
  expect_true("hp_fun.bnecfit" %in% as.character(utils::methods("hp_fun")))
})

test_that("hp_fun.fitdists returns one row per concentration", {
  skip_if_no_ssddata()
  out <- suppress_hp_deprecation(hp_fun(test_fits()$boron, conc = c(1, 5, 10)))

  expect_s3_class(out, "data.frame")
  expect_equal(nrow(out), 3L)
  expect_true(all(c("conc", "est") %in% names(out)))
  expect_equal(out$conc, c(1, 5, 10))
})

test_that("hp_fun.fitdists agrees with ssdtools::ssd_hp", {
  skip_if_no_ssddata()
  out <- suppress_hp_deprecation(hp_fun(test_fits()$boron, conc = c(1, 5, 10)))
  ref <- suppressWarnings(ssdtools::ssd_hp(test_fits()$boron, conc = c(1, 5, 10)))

  expect_equal(out$est, ref$est, tolerance = 1e-8)
})

test_that("CHARACTERISATION: hp_fun.fitdists returns est as a PERCENTAGE, not a proportion", {
  # UNDESIRABLE. ssd_hp() is called without proportion = TRUE, so est is on the
  # 0-100 scale. Every caller then feeds it into 1 - prod(1 - p), which assumes
  # [0, 1]. When this is fixed these values should become 0.0389878, 0.2071805,
  # 0.3695705 and the expectation below should be inverted.
  skip_if_no_ssddata()
  out <- suppress_hp_deprecation(hp_fun(test_fits()$boron, conc = c(1, 5, 10)))

  expect_equal(out$est, c(3.89878051502, 20.71804550027, 36.95705141332),
    tolerance = 1e-8
  )
  expect_true(any(out$est > 1))
})

test_that("CHARACTERISATION: hp_fun.fitdists adds a logical `proportion` column", {
  # UNDESIRABLE. `proportion = TRUE` was placed inside mutate() rather than
  # passed to ssd_hp(), producing a dead logical column. Expect this column to
  # disappear (or become numeric) when item 1 is fixed.
  skip_if_no_ssddata()
  out <- suppress_hp_deprecation(hp_fun(test_fits()$boron, conc = c(1, 5, 10)))

  expect_true("proportion" %in% names(out))
  expect_type(out$proportion, "logical")
  expect_true(all(out$proportion))
})

test_that("CHARACTERISATION: hp_fun.fitdists triggers the ssdtools deprecation warning", {
  # THE ROOT CAUSE. ssdtools 2.3.1 deprecated ssd_hp(proportion = FALSE) and
  # switched the default return from percentages to proportions. msPAF still
  # calls ssd_hp() without the argument, so it gets percentages plus this
  # warning. Fixing item 1 means passing proportion = TRUE, after which this
  # test SHOULD fail - that failure is the signal the fix landed.
  skip_if_no_ssddata()

  expect_warning(
    hp_fun(test_fits()$boron, conc = c(1, 5, 10)),
    "deprecated in ssdtools"
  )
})

test_that("hp_fun.bnecfit rejects fewer than two concentrations", {
  expect_error(
    hp_fun(fake_bnecfit(), conc = 1),
    "two or more concentrations"
  )
})
