# additive_predict(): full Independent Action response surface

test_that("additive_predict returns one row per combination of proportions", {
  skip_if_no_ssddata()
  out <- additive_predict(test_fits(), proportion = c(0.05, 0.1, 0.2))

  expect_s3_class(out, "data.frame")
  expect_equal(nrow(out), 9L)
  expect_equal(names(out), c("boron", "cadmium", "additive_proportions", "censored"))
  expect_false(any(out$censored))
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

  expect_equal(names(out), c("boron", "additive_proportions", "censored"))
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

  expect_equal(names(out), c("nec", "ecx", "additive_proportions", "censored"))
  expect_equal(unique(out$nec), hc_fun(fits$nec, proportion = p)$est)
  expect_equal(out$additive_proportions,
    1 - apply(1 - expand.grid(p, p), MARGIN = 1, prod),
    tolerance = 1e-12
  )
})

test_that("additive_predict keeps censored rows as Inf with one warning", {
  # The nec4param EC20 lies above 1.52, the upper limit passed to toxval::ecx().
  skip_if_no_bayesnec()
  fits <- bnec_fits()
  p <- c(0.1, 0.2)
  warnings <- capture_warnings(
    out <- additive_predict(list(nec = fits$nec, ecx = fits$ecx), proportion = p,
      x_range = c(fits$x_range[1], 1.52)
    )
  )

  expect_length(warnings, 1L)
  expect_match(warnings, "for nec at proportion(s) 0.2.", fixed = TRUE)
  expect_equal(nrow(out), 4L)
  expect_equal(out$censored, is.infinite(out$nec))
  expect_equal(out$censored, rep(c(FALSE, TRUE), times = 2))
  expect_true(all(is.finite(out$ecx)))
  expect_equal(out$additive_proportions,
    1 - apply(1 - expand.grid(p, p), MARGIN = 1, prod),
    tolerance = 1e-12
  )
})

test_that("additive_predict requires names for all stressors", {
  skip_if_no_ssddata()
  fits <- test_fits()

  expect_error(additive_predict(unname(fits), proportion = 0.05), "x must be a named list")
  names(fits)[1] <- ""
  expect_error(additive_predict(fits, proportion = 0.05), "x must be a named list")
})
test_that("additive_predict uses concentrations in fitted units", {
  expect_error(additive_predict(list(a = fake_bnecfit()), xform = log), "fitted units")
})

test_that("additive_predict reserves the names of its result columns", {
  expect_error(additive_predict(list(censored = NULL)), "Stressor names")
  expect_error(additive_predict(list(additive_proportions = NULL)), "Stressor names")
})

test_that("additive_predict combines a drc and a glm stressor", {
  skip_if_no_drc()
  fits <- list(survival = glm_fit(), ryegrass = drc_fit())
  p <- c(0.1, 0.5)
  out <- additive_predict(fits, proportion = p)

  expect_equal(names(out), c("survival", "ryegrass", "additive_proportions", "censored"))
  expect_equal(unique(out$ryegrass), hc_fun(drc_fit(), proportion = p)$est)
  expect_equal(out$additive_proportions,
    1 - apply(1 - expand.grid(p, p), MARGIN = 1, prod),
    tolerance = 1e-12
  )
})

test_that("additive_predict returns bounded proportions for two binomial single fits", {
  skip_if_no_bayesnec()
  fits <- species_b_fits()[c("contaminant_a", "ecx")]
  out <- additive_predict(fits, proportion = c(0.1, 0.25, 0.5))

  expect_equal(nrow(out), 9L)
  expect_true(all(out$additive_proportions >= 0 & out$additive_proportions <= 1))
})

test_that("additive_predict combines species A effects across the whole grid", {
  skip_if_no_bayesnec()
  fits <- species_a_fits()[c("contaminant_a", "contaminant_b")]
  p <- c(0.1, 0.25, 0.5)
  out <- additive_predict(fits, proportion = p)
  grid <- expand.grid(a = p, b = p)

  expect_true(all(out$additive_proportions >= 0 & out$additive_proportions <= 1))
  expect_equal(out$additive_proportions, 1 - (1 - grid$a) * (1 - grid$b))
})

test_that("additive_predict passes resolution to toxval", {
  skip_if_no_bayesnec()
  fits <- bnec_fits()[c("nec", "ecx")]
  p <- c(0.1, 0.5)
  out <- additive_predict(fits, proportion = p, resolution = 1000)

  expect_equal(unique(out$nec), hc_fun(fits$nec, p, resolution = 1000)$est)
  expect_equal(unique(out$ecx), hc_fun(fits$ecx, p, resolution = 1000)$est)
})

test_that("additive_predict refuses a list that mixes an SSD and a concentration-response fit", {
  skip_if_no_ssddata()
  skip_if_no_drc()
  fits <- list(boron = test_fits()$boron, ryegrass = drc_fit())
  expect_error(additive_predict(fits, proportion = 0.1),
               "^additive_predict\\(\\): x mixes species sensitivity distributions")
})
