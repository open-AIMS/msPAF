test_that("hp_draws and hc_draws are generic with methods for every supported class", {
  # Read the registrations, not utils::methods(): load_all() exports every
  # object, so a method found by name may have no S3method() entry.
  registered <- ls(get(".__S3MethodsTable__.", envir = asNamespace("msPAF")))
  for (generic in c("hp_draws", "hc_draws")) {
    for (cls in c("fitdists", "bnecfit", "drc", "glm", "brmsfit")) {
      expect_true(paste0(generic, ".", cls) %in% registered)
    }
  }
})

test_that("brmsfit draws equal bnecfit draws on the same model", {
  skip_if_no_bayesnec()
  fit <- bnec_fits()$nec
  p <- c(0.1, 0.5)
  conc <- c(0.5, 1)

  expect_equal(hc_draws(fit$fit, p, 100), hc_draws(fit, p, 100))
  expect_equal(hp_draws(fit$fit, conc, 100), hp_draws(fit, conc, 100))
})

test_that("SSD proportion draws preserve concentration order and align across columns", {
  skip_if_no_ssddata()
  fit <- test_fits()$boron
  conc <- c(10, 1, 3, 10)
  nboot <- 100L

  set.seed(16)
  out <- hp_draws(fit, conc, nboot)
  set.seed(16)
  expected <- ssdtools::ssd_hp(fit, conc = conc, proportion = TRUE, ci = TRUE,
                              nboot = nboot, samples = TRUE)

  expect_equal(dim(out), c(nboot, length(conc)))
  expect_equal(out, do.call(cbind, lapply(expected$samples, unlist)))
  expect_true(all(out[, 2] <= out[, 3] & out[, 3] <= out[, 1]))
})

test_that("SSD concentration draws invert proportion draws on the same bootstrap", {
  skip_if_no_ssddata()
  fit <- test_fits()$boron
  nboot <- 100L
  proportion <- 0.1
  proportions <- c(0.2, proportion, 0.05, 0.2)

  set.seed(16)
  hc <- hc_draws(fit, proportions, nboot)
  set.seed(16)
  expected <- ssdtools::ssd_hc(fit, proportion = proportions, ci = TRUE,
                              nboot = nboot, samples = TRUE)
  set.seed(16)
  hp <- hp_draws(fit, hc[1:5, 2], nboot)

  expect_equal(dim(hc), c(nboot, length(proportions)))
  expect_equal(hc, do.call(cbind, lapply(expected$samples, unlist)))
  expect_equal(hc[, 1], hc[, 4])
  expect_true(all(hc[, 3] <= hc[, 2] & hc[, 2] <= hc[, 1]))
  expect_equal(diag(hp[1:5, ]), rep(proportion, 5), tolerance = 1e-6)
})

test_that("posterior concentration and proportion draws retain toxval's realisations", {
  skip_if_no_bayesnec()
  fit <- bnec_fits()$ecx
  nboot <- 100L
  proportion <- 0.1

  set.seed(16)
  hc <- hc_draws(fit, c(proportion, 0, proportion), nboot)
  rows <- c(1L, 51L, 101L)
  hp <- hp_draws(fit, hc[rows, 1], nboot)
  expect_true(isTRUE(attr(hp, "posterior")))
  expect_true(isTRUE(attr(hc, "posterior")))
  expect_gt(nrow(hp), nboot)
  expect_equal(nrow(hp), nrow(hc))
  expect_equal(hc[, 2], rep(0, nrow(hc)))
  expect_equal(hc[, 1], hc[, 3])
  expect_true(all(hp >= 0 & hp <= 1))
  expect_equal(diag(hp[rows, ]), rep(proportion, length(rows)), tolerance = 1e-3)
})

test_that("drc draws use the same bootstrap for concentration and proportion", {
  skip_if_no_drc()
  fit <- drc_fit()
  nboot <- 100L
  proportion <- 0.1
  set.seed(16)
  hc <- hc_draws(fit, proportion, nboot)
  hp <- hp_draws(fit, hc[1:3, 1], nboot, n_boot = nboot)

  expect_equal(dim(hp), c(nboot, 3L))
  expect_true(all(hp >= 0 & hp <= 1))
  expect_equal(diag(hp[1:3, ]), rep(proportion, 3), tolerance = 1e-3)
  expect_equal(apply(hp, 2L, stats::median),
               hp_fun(fit, hc[1:3, 1], n_boot = nboot)$est)
  expect_error(hp_draws(fit, 2, nboot, n_boot = 5), "n_boot must equal nboot")
  expect_error(hc_draws(fit, proportion, nboot, n_boot = 5),
               "n_boot must equal nboot")
})

test_that("glm draws identify the concentration variable and map the relative effect type", {
  fit <- glm_fit()
  nboot <- 100L
  set.seed(16)
  out <- hp_draws(fit, c(4, 2), nboot, type = "relative", seed = 2L)
  expected <- toxval::effect_at(fit, x = c(4, 2), x_var = "conc",
                               n_boot = nboot, seed = 2L, type = "range", draws = TRUE)
  draws <- expected$draws[expected$direction == "decreasing"]
  expected <- do.call(cbind, lapply(draws, function(d) d$value.draw))
  expect_equal(out, pmin(pmax(expected, 0), 1))
})

test_that("proportion draws bound effects and retain exclusions above the range", {
  effect_draws <- list(
    data.frame(.draw = 1:2, value.draw = c(NA_real_, NA_real_)),
    data.frame(.draw = 1:2, value.draw = c(-0.1, 1.2)),
    data.frame(.draw = 1:2, value.draw = c(NA_real_, 0.8))
  )
  testthat::local_mocked_bindings(
    effect_at = function(object, x, ...) {
      list(direction = rep("decreasing", length(x)), draws = effect_draws)
    },
    toxval_range = function(x, ...) c(1, 3)
  )

  expect_no_warning(out <- hp_draws(fake_bnecfit(), c(0, 2, 4), 10))
  expect_equal(out[, 1], c(0, 0))
  expect_equal(out[, 2], c(0, 1))
  expect_equal(out[, 3], c(NA_real_, 0.8))

  effect_draws[[2]]$.draw <- 2:1
  expect_error(hp_draws(fake_bnecfit(), c(0, 2, 4), 10), "draw identifiers")
})

test_that("concentration draws preserve right censoring and reject left censoring", {
  values <- c(1, Inf)
  testthat::local_mocked_bindings(
    ecx = function(object, proportion, ...) {
      expect_identical(proportion, 0.1)
      list(direction = "decreasing",
           draws = list(data.frame(.draw = 1:2, value.draw = values)))
    }
  )

  out <- hc_draws(fake_bnecfit(), c(0, 0.1, 0), 10)
  expect_equal(out[, 1], c(0, 0))
  expect_equal(out[, 2], values)
  expect_equal(out[, 3], c(0, 0))
  expect_equal(hc_draws(fake_bnecfit(), c(0, 0), 10), matrix(0, 10, 2))

  values[2] <- -Inf
  expect_error(hc_draws(fake_bnecfit(), 0.1, 10), "without left censoring")
})

test_that("pair_draws permutes independently and truncates to the smallest count", {
  draws <- list(a = cbind(1:12, 21:32), b = cbind(1:7, 41:47))
  set.seed(16)
  rows_a <- sample.int(12, 7)
  rows_b <- sample.int(7, 7)
  set.seed(16)
  expect_no_warning(out <- pair_draws(draws, 10))
  expect_named(out, names(draws))
  expect_equal(out$a, draws$a[rows_a, , drop = FALSE])
  expect_equal(out$b, draws$b[rows_b, , drop = FALSE])
  expect_true(is.unsorted(out$b[, 1]))
})

test_that("pair_draws shares row indices within a group and warns once for a short posterior", {
  a <- matrix(1:7)
  b <- matrix(11:17)
  attr(a, "posterior") <- attr(b, "posterior") <- TRUE
  draws <- list(a = a, b = b, c = matrix(21:25))
  set.seed(16)
  warnings <- capture_warnings(out <- pair_draws(draws, 10, groups = c("a", "a", "c")))
  expect_length(warnings, 1L)
  expect_match(warnings, "posterior.*Used 5 paired draws")
  expect_equal(out$b[, 1], out$a[, 1] + 10)
  expect_equal(nrow(out$a), 5L)
  expect_error(pair_draws(draws, 10, groups = c("a", "a", "a")), "same number of rows")
})
