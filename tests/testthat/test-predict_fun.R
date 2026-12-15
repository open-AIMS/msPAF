# predict_fun(): proportion affected -> hazard concentration, over a grid

test_that("predict_fun is generic with methods for every supported class", {
  methods <- as.character(utils::methods("predict_fun"))
  for (cls in c("fitdists", "bnecfit", "drc", "glm", "brmsfit")) {
    expect_true(paste0("predict_fun.", cls) %in% methods)
  }
})

test_that("predict_fun.fitdists agrees with ssdtools::predict", {
  skip_if_no_ssddata()
  out <- predict_fun(test_fits()$boron, proportion = c(0.05, 0.1))
  ref <- predict(test_fits()$boron, proportion = c(0.05, 0.1))

  expect_equal(out$est, ref$est, tolerance = 1e-10)
  expect_equal(out$proportion, ref$proportion)
})

test_that("predict_fun.fitdists and hc_fun.fitdists agree for fitdists objects", {
  # Different ssdtools entry points (predict vs ssd_hc) that should give the
  # same model-averaged answer; a divergence here would mean the two additive_*
  # code paths had silently drifted apart.
  skip_if_no_ssddata()
  p <- c(0.01, 0.05, 0.1, 0.2)

  expect_equal(
    predict_fun(test_fits()$boron, proportion = p)$est,
    hc_fun(test_fits()$boron, proportion = p)$est,
    tolerance = 1e-8
  )
})

test_that("predict_fun.fitdists rejects proportions outside [0, 1]", {
  skip_if_no_ssddata()
  expect_error(
    predict_fun(test_fits()$boron, proportion = c(0.5, 5)),
    "between 0 and 1"
  )
})

test_that("predict_fun.bnecfit equals hc_fun.bnecfit", {
  skip_if_no_bayesnec()
  p <- c(0.1, 0.25, 0.5)

  expect_identical(
    predict_fun(bnec_fits()$nec, proportion = p),
    hc_fun(bnec_fits()$nec, proportion = p)
  )
})

test_that("predict_fun equals hc_fun for drc and glm fits", {
  p <- c(0.1, 0.5)
  expect_identical(predict_fun(glm_fit(), proportion = p), hc_fun(glm_fit(), proportion = p))

  skip_if_no_drc()
  expect_identical(predict_fun(drc_fit(), proportion = p), hc_fun(drc_fit(), proportion = p))
})

test_that("predict_fun delegates to hc_fun for binomial bnecfit inputs", {
  skip_if_no_bayesnec()
  for (fit in species_b_fits()[c("contaminant_a", "contaminant_b")]) {
    set.seed(1)
    predicted <- predict_fun(fit, proportion = 0.25)
    set.seed(1)
    expect_equal(predicted, hc_fun(fit, proportion = 0.25))
  }
})

test_that("predict_fun agrees with predict on the non-default aluminium SSD", {
  skip_if_no_ssddata()
  fit <- aims_fits()$aims_aluminium_marine
  p <- c(0.05, 0.1)
  expect_equal(predict_fun(fit, proportion = p), predict(fit, proportion = p))
})
