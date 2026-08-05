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
