test_that("additive_contribution reproduces the three-stressor worked example", {
  skip_if_no_ssddata()
  out <- additive_contribution(test_fits3(),
    fixed_prop = list(boron = 0.2, cadmium = 0.6, chloride = 0.3)
  )

  expect_identical(class(out), "data.frame")
  expect_named(out, c("scenario", "stressor", "conc", "proportion",
                      "additive_proportions", "relative_contribution", "absolute_contribution"))
  expect_identical(out$stressor, c("boron", "cadmium", "chloride"))
  expect_equal(out$proportion, c(0.2, 0.6, 0.3))
  expect_equal(out$additive_proportions, rep(0.776, 3))
  expect_equal(out$relative_contribution, c(2, 6, 3) / 11 * 100, tolerance = 1e-10)
  expect_equal(out$absolute_contribution, c(2, 6, 3) / 11 * 0.776, tolerance = 1e-10)
})

test_that("additive_contribution aligns with crossed and paired additive_hp scenarios", {
  skip_if_no_ssddata()
  fits <- test_fits()
  conc <- list(cadmium = c(0.1, 0.2, 0.3))
  prop <- list(boron = c(0.05, 0.02, 0.02))

  for(expand in c(TRUE, FALSE)){
    hp <- additive_hp(fits, conc, expand, fixed_prop = prop)
    out <- additive_contribution(fits, conc, expand, fixed_prop = prop)
    expect_identical(out$scenario, rep(seq_len(nrow(hp)), each = length(fits)))
    expect_identical(out$stressor, rep(names(fits), times = nrow(hp)))
    expect_equal(out$conc, as.vector(rbind(hp$boron, hp$cadmium)))
    expect_equal(out$additive_proportions, rep(hp$additive_proportions, each = length(fits)))

    cadmium <- out[out$stressor == "cadmium", ]
    expect_equal(cadmium$proportion, ssd_prop(fits$cadmium, hp$cadmium))
    totals <- vapply(split(out$absolute_contribution, out$scenario), sum, numeric(1))
    expect_equal(unname(totals), hp$additive_proportions, tolerance = 1e-10)
  }
})

test_that("additive_contribution handles all-zero proportions without warning", {
  skip_if_no_ssddata()
  out <- expect_no_warning(additive_contribution(test_fits(),
    fixed_prop = list(boron = 0, cadmium = 0)
  ))

  expect_identical(out$relative_contribution, rep(NA_real_, 2))
  expect_equal(out$absolute_contribution, c(0, 0))
  expect_equal(out$additive_proportions, c(0, 0))
})

test_that("additive_contribution identifies itself in shared validation errors", {
  fits <- list(nec = fake_bnecfit(), ecx = fake_bnecfit())
  expect_error(
    additive_contribution(fits, list(nec = 1.5), fixed_prop = list(nec = 0.1, ecx = 0.1)),
    "additive_contribution\\(\\).*both fixed_conc and fixed_prop.*nec"
  )
  expect_error(
    additive_contribution(fits, list(ecx = 1.5)),
    "^additive_contribution\\(\\): The fixed_conc and fixed_prop.*Missing: nec"
  )
  expect_error(
    additive_hp(fits, list(ecx = 1.5)),
    "^additive_hp\\(\\): The fixed_conc and fixed_prop.*Missing: nec"
  )
  expect_error(
    additive_contribution(fits, list(ecx = 1.5), fixed_prop = list(nec = 0.1), xform = log),
    "additive_contribution\\(\\) requires concentrations in fitted units"
  )
})

test_that("additive_contribution retains censored concentrations and warns once", {
  skip_if_no_bayesnec()
  fixture <- bnec_fits()
  fits <- fixture[c("nec", "ecx")]
  warnings <- list()
  out <- withCallingHandlers(
    additive_contribution(fits, fixed_conc = list(ecx = c(1, 1.5)),
                          fixed_prop = list(nec = c(0, 0.5)),
                          x_range = c(fixture$x_range[1], 1.52)),
    warning = function(w){
      warnings[[length(warnings) + 1L]] <<- w
      invokeRestart("muffleWarning")
    }
  )

  expect_length(warnings, 1)
  expect_s3_class(warnings[[1]], "mspaf_censored")
  nec <- out[out$stressor == "nec", ]
  expect_equal(nec$conc, c(0, Inf, 0, Inf))
  expect_equal(nec$proportion, rep(c(0, 0.5), 2))
  censored <- out[is.infinite(out$conc), ]
  expect_true(all(is.finite(censored$relative_contribution)))
  expect_true(all(is.finite(censored$absolute_contribution)))
})

test_that("additive_contribution splits on the log scale with method = 'log'", {
  skip_if_no_ssddata()
  fits <- test_fits()
  prop <- list(boron = c(0.9, 0.05), cadmium = c(0.5, 0.02))
  out <- additive_contribution(fits, fixed_prop = prop, expand = FALSE, method = "log")
  default <- additive_contribution(fits, fixed_prop = prop, expand = FALSE)

  w <- -log(1 - c(0.9, 0.5, 0.05, 0.02))
  share <- c(w[1:2] / sum(w[1:2]), w[3:4] / sum(w[3:4]))
  expect_equal(out$relative_contribution, share * 100, tolerance = 1e-10)
  expect_equal(round(out$relative_contribution, 1), c(76.9, 23.1, 71.7, 28.3))
  expect_equal(round(default$relative_contribution, 1), c(64.3, 35.7, 71.4, 28.6))

  expect_equal(out[c("scenario", "stressor", "conc", "proportion", "additive_proportions")],
               default[c("scenario", "stressor", "conc", "proportion", "additive_proportions")])
  totals <- vapply(split(out$absolute_contribution, out$scenario), sum, numeric(1))
  expect_equal(unname(totals), c(0.95, 1 - 0.95 * 0.98), tolerance = 1e-10)
})

test_that("additive_contribution shares the msPAF among stressors at proportion 1 under the log method", {
  skip_if_no_ssddata()
  fits <- test_fits3()
  prop <- list(boron = c(1, 1, 0), cadmium = c(1, 0.5, 0), chloride = c(0.3, 0.3, 0))
  out <- additive_contribution(fits, fixed_prop = prop, expand = FALSE, method = "log")
  expect_equal(out$relative_contribution, c(50, 50, 0, 100, 0, 0, NA, NA, NA))
  expect_equal(out$absolute_contribution, c(0.5, 0.5, 0, 1, 0, 0, 0, 0, 0))

  default <- additive_contribution(fits, fixed_prop = prop, expand = FALSE)
  expect_equal(default$relative_contribution[4:6], c(1, 0.5, 0.3) / 1.8 * 100)
})

test_that("additive_contribution rejects an unknown method", {
  skip_if_no_ssddata()
  expect_error(
    additive_contribution(test_fits(), fixed_prop = list(boron = 0.1, cadmium = 0.1),
                          method = "shapley"),
    "should be one of"
  )
})

test_that("additive_contribution gives a ratio of averages from averaged proportions", {
  skip_if_no_ssddata()
  fits <- test_fits()
  daily <- list(boron = c(0.01, 0.2), cadmium = c(0.05, 0.02))
  means <- vapply(daily, mean, numeric(1))
  out <- additive_contribution(fits, fixed_prop = as.list(means))
  by_day <- additive_contribution(fits, fixed_prop = daily, expand = FALSE)

  expect_equal(out$relative_contribution, unname(means) / sum(means) * 100)
  expect_equal(round(out$relative_contribution, 1), c(75, 25))
  per_day_mean <- tapply(by_day$relative_contribution, by_day$stressor, mean)
  expect_equal(round(as.vector(per_day_mean[names(fits)]), 1), c(53.8, 46.2))
})
