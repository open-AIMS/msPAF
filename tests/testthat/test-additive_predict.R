# additive_predict(): full Independent Action response surface
#
# This is the one exported function whose output is currently believed correct,
# because predict_fun() returns proportions on [0, 1] rather than percentages.

test_that("additive_predict returns one row per combination of proportions", {
  skip_if_no_ssddata()
  out <- additive_predict(test_fits(), proportion = c(0.05, 0.1, 0.2))

  expect_s3_class(out, "data.frame")
  expect_equal(nrow(out), 9L)
  expect_equal(names(out), c("boron", "cadmium", "additive_proportions"))
})

test_that("additive_predict default proportion is 1:99/100", {
  skip_if_no_ssddata()
  out <- additive_predict(test_fits())

  expect_equal(nrow(out), 99L * 99L)
})

test_that("additive_predict applies the Independent Action equation exactly", {
  # The core of the package: 1 - prod(1 - p). Checked analytically rather than
  # against a stored value, so this test stays valid if ssdtools changes.
  skip_if_no_ssddata()
  p <- c(0.05, 0.1, 0.2)
  out <- additive_predict(test_fits(), proportion = p)

  expected <- 1 - apply(1 - expand.grid(p, p), MARGIN = 1, prod)
  expect_equal(out$additive_proportions, expected, tolerance = 1e-12)

  # Spot check one cell by hand: two stressors each at 5%.
  expect_equal(out$additive_proportions[1], 1 - (1 - 0.05) * (1 - 0.05))
})

test_that("additive_predict concentration columns match the single-stressor fits", {
  skip_if_no_ssddata()
  p <- c(0.05, 0.1, 0.2)
  out <- additive_predict(test_fits(), proportion = p)

  expect_equal(unique(out$boron), predict_fun(test_fits()$boron, proportion = p)$est,
    tolerance = 1e-8
  )
  expect_equal(unique(out$cadmium), predict_fun(test_fits()$cadmium, proportion = p)$est,
    tolerance = 1e-8
  )
})

test_that("additive_predict reproduces known ccme_boron/cadmium values", {
  skip_if_no_ssddata()
  out <- additive_predict(test_fits(), proportion = c(0.05, 0.1, 0.2))

  expect_equal(unique(out$boron),
    c(1.25677835382, 2.38164752886, 4.81003270634),
    tolerance = 1e-8
  )
  expect_equal(unique(out$cadmium),
    c(0.147588247993, 0.275763528261, 0.622093036044),
    tolerance = 1e-8
  )
  expect_equal(out$additive_proportions,
    c(0.0975, 0.1450, 0.2400, 0.1450, 0.1900, 0.2800, 0.2400, 0.2800, 0.3600),
    tolerance = 1e-12
  )
})

test_that("additive_predict returns proportions inside [0, 1]", {
  skip_if_no_ssddata()
  out <- additive_predict(test_fits(), proportion = c(0.01, 0.5, 0.99))

  expect_true(all(out$additive_proportions >= 0))
  expect_true(all(out$additive_proportions <= 1))
})

test_that("additive_predict returns visibly", {
  # Regression guard: the function used to end on an assignment, so calling it
  # at the console printed nothing.
  skip_if_no_ssddata()
  expect_true(withVisible(additive_predict(test_fits(), proportion = c(0.1, 0.2)))$visible)
})

test_that("additive_predict with one stressor returns that stressor's hazard concentrations", {
  skip_if_no_ssddata()
  p <- c(0.05, 0.1)
  out <- additive_predict(test_fits()["boron"], proportion = p)

  expect_equal(names(out), c("boron", "additive_proportions"))
  expect_equal(out$boron, predict_fun(test_fits()$boron, proportion = p)$est,
    tolerance = 1e-10
  )
  expect_equal(out$additive_proportions, p)
})

test_that("additive_predict applies Independent Action across three stressors", {
  skip_if_no_ssddata()
  p <- c(0.05, 0.1)
  out <- additive_predict(test_fits3(), proportion = p)

  expect_equal(nrow(out), 8L)
  expect_equal(out$additive_proportions,
    1 - apply(1 - expand.grid(p, p, p), MARGIN = 1, prod),
    tolerance = 1e-12
  )
})

test_that("additive_predict works on bnecfit inputs", {
  skip_if_no_bayesnec()
  fits <- bnec_fits()
  p <- c(0.1, 0.2)
  out <- additive_predict(list(nec = fits$nec, ecx = fits$ecx), proportion = p)

  expect_equal(names(out), c("nec", "ecx", "additive_proportions"))
  expect_equal(unique(out$nec), hc_fun(fits$nec, proportion = p)$est)
  expect_equal(out$additive_proportions,
    1 - apply(1 - expand.grid(p, p), MARGIN = 1, prod),
    tolerance = 1e-12
  )
})

test_that("CHARACTERISATION: additive_predict names columns Var1, Var2 for an unnamed list", {
  # UNDESIRABLE. Expect an error saying x must be a named list, as
  # additive_hp() gives.
  skip_if_no_ssddata()
  out <- additive_predict(unname(test_fits()), proportion = 0.05)

  expect_equal(names(out), c("Var1", "Var2", "additive_proportions"))
})
