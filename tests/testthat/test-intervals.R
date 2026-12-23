test_that("interval arguments are validated before prediction", {
  set.seed(16)
  x <- list(a = NULL, b = NULL)
  for(f in list(additive_hp, additive_hc, additive_predict)){
    for(bad in list(NA, 1, c(TRUE, FALSE))) expect_error(f(x, ci = bad), "ci must")
    for(bad in list(0, 1, NA_real_, Inf)) expect_error(f(x, level = bad), "level must")
    for(bad in list(9, 10.5, Inf, NULL)) expect_error(f(x, nboot = bad), "nboot must")
    expect_error(f(x, ci = TRUE, prob_vals = 0.5), "prob_vals")
    expect_error(f(x, ci = TRUE, n_boot = 150), "n_boot must equal nboot")
    expect_error(f(list(a = NULL, a_lcl = NULL), ci = TRUE), "reserved")
    expect_error(f(list(additive_proportions_ucl = NULL), ci = TRUE), "reserved")
  }
  expect_warning(check_ci(x, TRUE, 0.9, 20), "below 100")
  expect_error(additive_contribution(x, ci = FALSE), "does not compute intervals")
  expect_error(additive_contribution(x, level = 0.8), "does not compute intervals")
  expect_error(additive_contribution(x, nboot = 100), "does not compute intervals")
})

test_that("toxval_default_nboot is the count toxval bootstraps by default", {
  # additive_predict() reuses a prediction made without n_boot whenever nboot
  # equals this constant, so a change in toxval's own default must fail here.
  for(class in c("drc", "glm")){
    method <- utils::getS3method("toxval_predict", class, envir = asNamespace("toxval"))
    expect_equal(eval(formals(method)$n_boot), toxval_default_nboot, info = class)
  }
})

test_that("joint SSD limits reproduce independent bootstrap pairing across a grid", {
  skip_if_no_ssddata()
  fits <- test_fits()
  conc <- list(boron = c(1, 2), cadmium = c(0.5, 0.1))
  point <- additive_hp(fits, conc)
  expect_identical(additive_hp(fits, conc, ci = FALSE), point)
  set.seed(16)
  out <- additive_hp(fits, conc, ci = TRUE, nboot = 100, level = 0.9)
  expect_equal(out[names(point)], point, ignore_attr = TRUE)
  set.seed(16)
  samples <- Map(function(fit, z){
    res <- ssdtools::ssd_hp(fit, conc = z, proportion = TRUE, ci = TRUE,
                            samples = TRUE, level = 0.9, nboot = 100)
    do.call(cbind, lapply(res$samples, unlist))
  }, fits, conc)
  n <- min(vapply(samples, nrow, integer(1)), 100)
  b <- samples$boron[sample.int(nrow(samples$boron), n), ]
  cd <- samples$cadmium[sample.int(nrow(samples$cadmium), n), ]
  expected <- vapply(seq_len(nrow(point)), function(i){
    p <- b[, match(point$boron[i], conc$boron)]
    q <- cd[, match(point$cadmium[i], conc$cadmium)]
    quantile(1 - (1 - p) * (1 - q), c(0.05, 0.95), names = FALSE)
  }, numeric(2))
  expect_equal(out$additive_proportions_lcl, expected[1, ])
  expect_equal(out$additive_proportions_ucl, expected[2, ])
})

test_that("fixed effects stay exact and their concentration limits follow input order", {
  skip_if_no_ssddata()
  fits <- test_fits()
  prop <- list(boron = c(0.2, 0, 0.1, 0.2), cadmium = rep(0, 4))
  set.seed(16)
  out <- additive_hp(fits, fixed_prop = prop, expand = FALSE, ci = TRUE, nboot = 100)
  expect_identical(out$additive_proportions_lcl, out$additive_proportions)
  expect_identical(out$additive_proportions_ucl, out$additive_proportions)
  expect_equal(out$cadmium_lcl, rep(0, 4))
  set.seed(16)
  ref <- hc_fun(fits$boron, c(0.2, 0.1), ci = TRUE, nboot = 100)
  expect_equal(out$boron_lcl, c(ref$lcl[1], 0, ref$lcl[2], ref$lcl[1]))
  expect_equal(out$boron_ucl, c(ref$ucl[1], 0, ref$ucl[2], ref$ucl[1]))
})

test_that("predict expands marginal SSD intervals alongside each estimate", {
  skip_if_no_ssddata()
  fits <- test_fits()
  p <- c(0.05, 0.1)
  point <- additive_predict(fits, p)
  expect_identical(additive_predict(fits, p, ci = FALSE), point)
  set.seed(16)
  out <- additive_predict(fits, p, ci = TRUE, level = 0.8, nboot = 100)
  expect_named(out, c("boron", "boron_lcl", "boron_ucl", "cadmium", "cadmium_lcl",
                      "cadmium_ucl", "additive_proportions", "censored"))
  expect_equal(out[names(point)], point, ignore_attr = TRUE)
  set.seed(16)
  ref <- lapply(fits, predict_fun, proportion = p, ci = TRUE, level = 0.8, nboot = 100)
  for(limit in c("lcl", "ucl")){
    expect_equal(out[[paste0("boron_", limit)]], rep(ref$boron[[limit]], 2))
    expect_equal(out[[paste0("cadmium_", limit)]], rep(ref$cadmium[[limit]], each = 2))
  }
})

test_that("mixed bootstrap fits retain estimates and paired scenario order", {
  skip_if_no_drc()
  fits <- list(ryegrass = drc_fit(), survival = glm_fit())
  conc <- list(survival = c(1, 2), ryegrass = c(2, 3))
  set.seed(16)
  out <- additive_hp(fits, conc, expand = FALSE, ci = TRUE, nboot = 100)
  expect_equal(out$survival, conc$survival)
  expect_equal(out$ryegrass, conc$ryegrass)
  expect_true(all(out$additive_proportions_lcl <= out$additive_proportions))
  expect_true(all(out$additive_proportions_ucl >= out$additive_proportions))
  grid <- additive_predict(fits["survival"], 0.1, ci = TRUE, nboot = 100)
  expect_equal(grid$survival, additive_predict(fits["survival"], 0.1)$survival)
  ref <- hc_fun(fits$survival, 0.1, n_boot = 100)
  expect_equal(grid$survival_lcl, ref$lcl)
  expect_equal(grid$survival_ucl, ref$ucl)
})

test_that("posterior effects combine with fixed proportions across paired scenarios", {
  skip_if_no_bayesnec()
  fits <- bnec_fits()[c("nec", "ecx")]
  set.seed(16)
  out <- additive_hp(fits, list(nec = c(1, 1)), fixed_prop = list(ecx = c(0, 0.2)),
                     expand = FALSE, ci = TRUE, nboot = 200)
  expect_equal(out$ecx_lcl[1], 0)
  expect_equal(out$additive_proportions_lcl[2], 0.2 + 0.8 * out$additive_proportions_lcl[1])
  expect_equal(out$additive_proportions_ucl[2], 0.2 + 0.8 * out$additive_proportions_ucl[1])
  grid <- additive_predict(fits["ecx"], 0.1, ci = TRUE, level = 0.8)
  ref <- hc_fun(fits$ecx, 0.1, prob_vals = c(0.5, 0.1, 0.9))
  expect_equal(grid$ecx_lcl, ref$lcl)
  expect_equal(grid$ecx_ucl, ref$ucl)
})

test_that("undefined draws are excluded by scenario with one warning", {
  local_mocked_bindings(
    hp_fun = function(x, conc, ...) data.frame(est = c(0.2, NA_real_)),
    hp_draws = function(x, conc, nboot, ...) cbind(c(NA, 0.1, 0.3), NA_real_)
  )
  set.seed(16)
  expect_warning(out <- additive_hp(list(a = fake_bnecfit()), list(a = c(1, 2)),
                                    ci = TRUE, level = 0.8), "100% of draws")
  expect_equal(out$additive_proportions_lcl, c(0.12, NA))
  expect_equal(out$additive_proportions_ucl, c(0.28, NA))
})

test_that("an infinite upper limit alone does not flag a censored estimate", {
  local_mocked_bindings(
    predict_fun = function(x, proportion, ...){
      data.frame(proportion = proportion, est = 1, lcl = 0.5, ucl = Inf)
    }
  )
  set.seed(16)
  out <- additive_predict(list(a = fake_bnecfit()), 0.1, ci = TRUE)
  expect_equal(out$a_ucl, Inf)
  expect_false(out$censored)
  expect_equal(interval_limits(c(1, 2, 3, Inf), 0.5), c(1, 3))
})

test_that("a hurdle stressor carries its combined endpoint into the intervals", {
  skip_if_no_bayesnec()
  # The pair tests the mechanism: a hurdle fit alongside an ordinary one, both
  # synthetic. nboot is below toxval's default, hence the muffled warning.
  fits <- list(hurdle = hurdle_fit(), single = bnec_fits()$nec)
  set.seed(16)
  hp <- suppressWarnings(additive_hp(fits, fixed_conc = list(hurdle = 0.5, single = 1),
                                     ci = TRUE, nboot = 40, resolution = 50))
  expect_true(all(c("additive_proportions_lcl", "additive_proportions_ucl") %in% names(hp)))
  expect_true(hp$additive_proportions_lcl <= hp$additive_proportions &&
                hp$additive_proportions >= 0 &&
                hp$additive_proportions <= hp$additive_proportions_ucl)

  set.seed(16)
  hc <- suppressWarnings(additive_hc(fits, proportion = 0.3,
                                     fixed_conc = list(single = 1),
                                     ci = TRUE, nboot = 40, n_prop = 10,
                                     resolution = 50))
  expect_true(all(c("hurdle_lcl", "hurdle_ucl") %in% names(hc)))
  expect_true(all(hc$hurdle_lcl <= hc$hurdle & hc$hurdle <= hc$hurdle_ucl))
})

test_that("a hurdle stressor fixed by proportion receives concentration limits", {
  skip_if_no_bayesnec()
  # Fixing by proportion sends the hurdle fit through concentration_limits(),
  # which must not pass on the combined endpoint that toxval_draw_args() names:
  # predict_fun() names it itself and refuses a which in its dots.
  fits <- list(hurdle = hurdle_fit(), single = bnec_fits()$nec)
  set.seed(16)
  hp <- suppressWarnings(additive_hp(fits, fixed_prop = list(hurdle = 0.2),
                                     fixed_conc = list(single = 1.5),
                                     ci = TRUE, nboot = 40, resolution = 50))
  expect_true(all(c("hurdle_lcl", "hurdle_ucl") %in% names(hp)))
  expect_true(hp$hurdle_lcl <= hp$hurdle && hp$hurdle <= hp$hurdle_ucl)
  expect_gte(hp$additive_proportions, 0.2)
  expect_true(hp$additive_proportions_lcl <= hp$additive_proportions &&
                hp$additive_proportions <= hp$additive_proportions_ucl)

  set.seed(16)
  hc <- suppressWarnings(additive_hc(fits, proportion = 0.4,
                                     fixed_prop = list(hurdle = 0.2),
                                     ci = TRUE, nboot = 40, n_prop = 10,
                                     resolution = 50))
  expect_true(all(c("hurdle_lcl", "hurdle_ucl", "single_lcl", "single_ucl") %in%
                    names(hc)))
  expect_true(all(hc$hurdle_lcl <= hc$hurdle & hc$hurdle <= hc$hurdle_ucl))
  expect_true(all(hc$single_lcl <= hc$single & hc$single <= hc$single_ucl))
  # The combined endpoint still reaches toxval: dropping it would leave toxval's
  # own default, which can read one part of the hurdle fit instead.
  expect_equal(unique(hc$hurdle),
               suppressWarnings(hc_fun(fits$hurdle, 0.2, resolution = 50))$est)
})

test_that("which is refused by an additive function asking for intervals", {
  skip_if_no_bayesnec()
  fits <- list(hurdle = hurdle_fit(), single = bnec_fits()$nec)
  # The point estimates are computed first, so this stops before any draw.
  expect_error(additive_hp(fits, fixed_conc = list(hurdle = 0.5, single = 1),
                           ci = TRUE, which = "growth"),
               "reads the combined endpoint")
  # One stressor only, because ... reaches every stressor and toxval refuses an
  # unknown argument on an ordinary bayesnecfit with a message of its own.
  expect_error(additive_hp(fits["hurdle"], fixed_prop = list(hurdle = 0.2),
                           ci = TRUE, which = "survival"),
               "reads the combined endpoint")
})
