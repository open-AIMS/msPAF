# hc_fun(): proportion affected -> hazard concentration

test_that("hc_fun is generic with fitdists and bnecfit methods", {
  expect_true("hc_fun.fitdists" %in% as.character(utils::methods("hc_fun")))
  expect_true("hc_fun.bnecfit" %in% as.character(utils::methods("hc_fun")))
})

test_that("hc_fun.fitdists returns one row per proportion", {
  skip_if_no_ssddata()
  out <- hc_fun(test_fits()$boron, proportion = c(0.05, 0.1))

  expect_s3_class(out, "data.frame")
  expect_equal(nrow(out), 2L)
  expect_true(all(c("proportion", "est") %in% names(out)))
  expect_equal(out$proportion, c(0.05, 0.1))
})

test_that("hc_fun.fitdists reproduces known ccme_boron hazard concentrations", {
  skip_if_no_ssddata()
  out <- hc_fun(test_fits()$boron, proportion = c(0.05, 0.1))

  expect_equal(out$est, c(1.25677835382, 2.38164752886), tolerance = 1e-8)
})

test_that("hc_fun.fitdists agrees with ssdtools::ssd_hc", {
  skip_if_no_ssddata()
  out <- hc_fun(test_fits()$boron, proportion = c(0.05, 0.1))
  ref <- ssdtools::ssd_hc(test_fits()$boron, proportion = c(0.05, 0.1))

  expect_equal(out$est, ref$est, tolerance = 1e-10)
})

test_that("hc_fun.fitdists is monotonically increasing in proportion", {
  skip_if_no_ssddata()
  out <- hc_fun(test_fits()$boron, proportion = c(0.01, 0.05, 0.1, 0.2, 0.5))

  expect_false(is.unsorted(out$est))
})

test_that("hc_fun.bnecfit returns proportions on the scale they were given", {
  # toxval::ecx() takes 0-100; hc_fun() converts in and back out.
  skip_if_no_bayesnec()
  p <- c(0.07, 0.1, 0.25, 0.5)
  out <- hc_fun(bnec_fits()$nec, proportion = p)

  expect_setequal(names(out), c("proportion", "est", "lcl", "ucl"))
  expect_equal(out$proportion, p)
})

test_that("hc_fun.bnecfit gives ordered limits inside the observed range", {
  skip_if_no_bayesnec()
  out <- hc_fun(bnec_fits()$nec, proportion = c(0.1, 0.25, 0.5))
  x_range <- bnec_fits()$x_range

  expect_true(all(out$lcl <= out$est & out$est <= out$ucl))
  expect_true(all(out$est > x_range[1] & out$est < x_range[2]))
  expect_false(is.unsorted(out$est))
})

test_that("hc_fun.bnecfit dispatches on a model-averaged bayesmanecfit", {
  # ecx() samples across the averaged models, hence the seed.
  skip_if_no_bayesnec()
  set.seed(1)
  out <- hc_fun(bnec_fits()$manec, proportion = c(0.1, 0.5))

  expect_equal(out$proportion, c(0.1, 0.5))
  expect_true(all(out$lcl <= out$est & out$est <= out$ucl))
})
