# hp_fun(): concentration -> proportion affected

test_that("hp_fun is generic with fitdists and bnecfit methods", {
  expect_true(isGeneric("hp_fun") || is.function(hp_fun))
  expect_true("hp_fun.fitdists" %in% as.character(utils::methods("hp_fun")))
  expect_true("hp_fun.bnecfit" %in% as.character(utils::methods("hp_fun")))
})

test_that("hp_fun.fitdists returns one row per concentration", {
  skip_if_no_ssddata()
  out <- hp_fun(test_fits()$boron, conc = c(1, 5, 10))

  expect_s3_class(out, "data.frame")
  expect_equal(nrow(out), 3L)
  expect_true(all(c("conc", "est") %in% names(out)))
  expect_equal(out$conc, c(1, 5, 10))
})

test_that("hp_fun.fitdists agrees with ssdtools::ssd_hp(proportion = TRUE)", {
  skip_if_no_ssddata()
  out <- hp_fun(test_fits()$boron, conc = c(1, 5, 10))

  expect_equal(out$est, ssd_prop(test_fits()$boron, c(1, 5, 10)), tolerance = 1e-8)
})

test_that("hp_fun.fitdists returns est as a proportion on [0, 1]", {
  skip_if_no_ssddata()
  out <- hp_fun(test_fits()$boron, conc = c(1, 5, 10))

  expect_equal(out$est, c(0.0389878051502, 0.2071804550027, 0.3695705141332),
    tolerance = 1e-8
  )
  expect_true(all(out$est >= 0 & out$est <= 1))
})

test_that("hp_fun.fitdists adds no `proportion` column", {
  skip_if_no_ssddata()
  out <- hp_fun(test_fits()$boron, conc = c(1, 5, 10))

  expect_false("proportion" %in% names(out))
})

test_that("hp_fun.fitdists gives no ssdtools deprecation warning", {
  # ssd_hp() warns when proportion is not given, and then returns percentages.
  skip_if_no_ssddata()

  expect_no_warning(hp_fun(test_fits()$boron, conc = c(1, 5, 10)))
})

test_that("hp_fun.bnecfit accepts one concentration for single and averaged fits", {
  skip_if_no_bayesnec()
  for (fit in bnec_fits()[c("nec", "manec")]) {
    set.seed(13)
    single <- hp_fun(fit, conc = 1.5)
    set.seed(13)
    several <- hp_fun(fit, conc = c(0.5, 1.5))

    expect_equal(single$conc, 1.5)
    expect_equal(nrow(single), 1L)
    expect_equal(single$est, several$est[2], tolerance = 1e-12)
  }
})

test_that("hp_fun.fitdists keeps input order and duplicate concentrations", {
  skip_if_no_ssddata()
  fit <- test_fits()$boron
  conc <- c(1.5, 0.5, 1.5)
  out <- hp_fun(fit, conc = conc)

  expect_equal(out$conc, conc)
  expect_equal(out$est, vapply(conc, function(ci) ssd_prop(fit, ci), numeric(1)))
})

test_that("hp_fun.bnecfit keeps input order and duplicate concentrations", {
  skip_if_no_bayesnec()
  fit <- bnec_fits()$nec
  conc <- c(1.5, 0.5, 1.5)
  out <- hp_fun(fit, conc = conc)

  expect_equal(out$conc, conc)
  expect_equal(out$est, hp_fun(fit, conc = c(0.5, 1.5))$est[c(2, 1, 2)])
})

test_that("hp_fun.bnecfit rejects an unknown type", {
  expect_error(
    hp_fun(fake_bnecfit(), conc = c(1, 2), type = "linear"),
    "should be one of"
  )
})

test_that("hp_fun.bnecfit refuses bayesnec classes that contain more than one curve", {
  for (cls in c("bayesnecgroupfit", "bayesnechurdlefit", "bayesnecjointfit")) {
    fit <- structure(list(), class = c(cls, "bnecfit"))
    expect_error(hp_fun(fit, conc = c(1, 2)), cls)
  }
})

# Above a concentration of about 1.9 the median response of the gaussian
# nec4param example is below zero, which triggers a warning under
# type = "absolute". Tests that do not exercise that keep below it.

test_that("hp_fun.bnecfit returns one row per concentration", {
  skip_if_no_bayesnec()
  out <- hp_fun(bnec_fits()$nec, conc = c(0.5, 1, 1.5))

  expect_s3_class(out, "data.frame")
  expect_equal(names(out), c("conc", "lcl", "est", "ucl"))
  expect_equal(out$conc, c(0.5, 1, 1.5))
})

test_that("hp_fun.bnecfit dispatches on a model-averaged bayesmanecfit", {
  skip_if_no_bayesnec()
  out <- hp_fun(bnec_fits()$manec, conc = c(0.5, 1))

  expect_equal(nrow(out), 2L)
  expect_equal(names(out), c("conc", "lcl", "est", "ucl"))
})

test_that("hp_fun.bnecfit is 0 at the lowest observed concentration", {
  # The control response is the posterior median at the lowest concentration
  # in the data, so the effect there is zero by construction.
  skip_if_no_bayesnec()
  out <- hp_fun(bnec_fits()$nec, conc = c(bnec_fits()$x_range[1], 1))

  expect_equal(out$est[1], 0, tolerance = 1e-12)
})

test_that("hp_fun.bnecfit with type = 'relative' spans 0 to 1 over the observed range", {
  skip_if_no_bayesnec()
  out <- hp_fun(bnec_fits()$nec, conc = bnec_fits()$x_range, type = "relative")

  expect_equal(out$est, c(0, 1), tolerance = 1e-12)
})

test_that("hp_fun.bnecfit is non-decreasing in concentration", {
  skip_if_no_bayesnec()
  out <- hp_fun(bnec_fits()$nec, conc = seq(0.1, 1.7, length = 8))

  expect_false(is.unsorted(out$est))
})

test_that("hp_fun.bnecfit inverts hc_fun.bnecfit", {
  # hc_fun() goes through toxval::ecx() and hp_fun() through posterior_epred(),
  # both on [0, 1]; agreement checks that they share one definition of effect.
  skip_if_no_bayesnec()
  p <- c(0.1, 0.25, 0.5)
  conc <- hc_fun(bnec_fits()$nec, proportion = p)$est
  out <- hp_fun(bnec_fits()$nec, conc = conc)

  expect_equal(out$est, p, tolerance = 0.02)
})

test_that("hp_fun.bnecfit limits bracket the estimate", {
  skip_if_no_bayesnec()
  out <- hp_fun(bnec_fits()$nec, conc = c(1.5, 1.6, 1.7))

  expect_true(all(out$lcl <= out$est & out$est <= out$ucl))
  expect_true(all(out$lcl < out$ucl))
})

test_that("hp_fun.bnecfit sets proportions below 0 to 0 without a warning", {
  # Below the NEC the upper quantile of the response exceeds the control, so
  # the lower limit of the proportion is negative before it is bounded.
  skip_if_no_bayesnec()
  expect_no_warning(out <- hp_fun(bnec_fits()$nec, conc = c(0.5, 1)))

  expect_equal(out$lcl, c(0, 0))
})

test_that("hp_fun.bnecfit sets proportions above 1 to 1 with a warning", {
  # The gaussian example predicts a median response below zero at conc 2.
  skip_if_no_bayesnec()
  expect_warning(
    out <- hp_fun(bnec_fits()$nec, conc = c(1, 2)),
    "below zero at 1 concentration"
  )

  expect_equal(out$est[2], 1)
  expect_true(all(c(out$lcl, out$est, out$ucl) >= 0 & c(out$lcl, out$est, out$ucl) <= 1))
})

test_that("hp_fun.bnecfit bounds type = 'relative' to [0, 1] without a warning", {
  # On the relative scale the upper limit passes 1 at the highest observed
  # concentration by construction, which is not a sign of a poor model.
  skip_if_no_bayesnec()
  expect_no_warning(
    out <- hp_fun(bnec_fits()$nec, conc = bnec_fits()$x_range, type = "relative")
  )

  expect_equal(out$ucl[2], 1)
})
