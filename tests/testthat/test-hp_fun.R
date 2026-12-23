# hp_fun(): concentration -> proportion affected

test_that("hp_fun is generic with methods for every supported class", {
  expect_true(isGeneric("hp_fun") || is.function(hp_fun))
  methods <- as.character(utils::methods("hp_fun"))
  for (cls in c("fitdists", "bnecfit", "drc", "glm", "brmsfit")) {
    expect_true(paste0("hp_fun.", cls) %in% methods)
  }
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
  # toxval takes the draws of a bayesmanecfit that bayesnec keeps, so no seed
  # is needed.
  skip_if_no_bayesnec()
  for (fit in bnec_fits()[c("nec", "manec")]) {
    single <- hp_fun(fit, conc = 1.5)
    several <- hp_fun(fit, conc = c(0.5, 1.5))

    expect_equal(names(single), c("conc", "lcl", "est", "ucl"))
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

test_that("hp_fun.bnecfit refuses bayesnec classes that hold several stressors", {
  for (cls in c("bayesnecgroupfit", "bayesnecjointfit")) {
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

test_that("hp_fun.bnecfit is 0 at and below the control concentration", {
  # Each draw's control is its response at the lowest observed concentration,
  # so the effect there is zero by construction. toxval returns NA below it.
  skip_if_no_bayesnec()
  conc <- c(0, bnec_fits()$x_range[1], 1)
  expect_no_warning(out <- hp_fun(bnec_fits()$nec, conc = conc))

  expect_equal(out$lcl[1:2], c(0, 0))
  expect_equal(out$est[1:2], c(0, 0))
  expect_equal(out$ucl[1:2], c(0, 0))
})

test_that("hp_fun.bnecfit agrees with toxval::effect_at() and a brmsfit of the same model", {
  skip_if_no_bayesnec()
  fit <- bnec_fits()$nec
  conc <- c(1.5, 1.6, 1.7)
  ref <- toxval::effect_at(fit, x = conc)
  ref <- ref[ref$direction == "decreasing", ]
  out <- hp_fun(fit, conc = conc)

  expect_equal(out$est, ref$estimate)
  expect_equal(out$lcl, pmax(ref$conf.low, 0))
  expect_equal(out$ucl, ref$conf.high)
  expect_equal(hp_fun(fit$fit, conc = conc), out)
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
  # Both directions use the same draws, controls and spans, so the median
  # effect at the median ECx is close to the target.
  skip_if_no_bayesnec()
  p <- c(0.1, 0.25, 0.5)
  conc <- hc_fun(bnec_fits()$nec, proportion = p)$est
  out <- hp_fun(bnec_fits()$nec, conc = conc)

  expect_equal(out$est, p, tolerance = 0.005)
})

test_that("hp_fun.bnecfit limits bracket the estimate", {
  skip_if_no_bayesnec()
  out <- hp_fun(bnec_fits()$nec, conc = c(1.5, 1.6, 1.7))

  expect_true(all(out$lcl <= out$est & out$est <= out$ucl))
  expect_true(all(out$lcl < out$ucl))
})

test_that("hp_fun sets proportions below 0 to 0 without a warning", {
  testthat::local_mocked_bindings(effect_at = function(object, x, ...) {
    mock_effect(x, estimate = c(-0.1, 0.2), conf.low = c(-0.3, -0.05),
                conf.high = c(0.05, 0.4))
  })
  expect_no_warning(out <- hp_fun(fake_bnecfit(), conc = c(0.5, 1)))

  expect_equal(out$est, c(0, 0.2))
  expect_equal(out$lcl, c(0, 0))
  expect_equal(out$ucl, c(0.05, 0.4))
})

test_that("hp_fun warns when realisations have an undefined effect", {
  testthat::local_mocked_bindings(
    effect_at = function(object, x, ...) {
      mock_effect(x, estimate = c(0.2, NA), conf.low = c(0.1, NA),
                  conf.high = c(0.3, NA), excluded = c(0.25, 1))
    },
    toxval_range = function(x, ...) c(0, 10)
  )
  warnings <- capture_warnings(out <- hp_fun(fake_bnecfit(), conc = c(1, 2)))

  expect_length(warnings, 2L)
  expect_match(warnings, "undefined for every realisation at concentration(s) 2,",
               fixed = TRUE, all = FALSE)
  expect_match(warnings, "up to 25% of realisations at concentration(s) 1;",
               fixed = TRUE, all = FALSE)
  expect_equal(out$est, c(0.2, NA))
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

test_that("hp_fun.drc returns one row per concentration in input order", {
  skip_if_no_drc()
  conc <- c(5, 1, 5, 0)
  out <- hp_fun(drc_fit(), conc = conc)

  expect_equal(names(out), c("conc", "lcl", "est", "ucl"))
  expect_equal(out$conc, conc)
  expect_equal(out[1, ], out[3, ])
  expect_equal(unlist(out[4, c("lcl", "est", "ucl")]), c(lcl = 0, est = 0, ucl = 0))
  expect_false(is.unsorted(out$est[c(4, 2, 1)]))
})

test_that("hp_fun.drc agrees with toxval::effect_at() under the default seed", {
  skip_if_no_drc()
  conc <- c(1, 3, 10)
  ref <- toxval::effect_at(drc_fit(), x = conc, seed = 1)
  ref <- ref[ref$direction == "decreasing", ]
  out <- hp_fun(drc_fit(), conc = conc)

  expect_equal(out$est, ref$estimate)
  expect_equal(out$lcl, ref$conf.low)
  expect_equal(out$ucl, ref$conf.high)
})

test_that("hp_fun.drc is reproducible and takes seed and n_boot", {
  skip_if_no_drc()
  conc <- c(1, 3)
  first <- hp_fun(drc_fit(), conc = conc)

  expect_identical(hp_fun(drc_fit(), conc = conc), first)
  expect_identical(hp_fun(drc_fit(), conc = conc, seed = 1L, n_boot = 1000), first)
  expect_false(identical(hp_fun(drc_fit(), conc = conc, seed = 2L), first))
  expect_false(identical(hp_fun(drc_fit(), conc = conc, n_boot = 200), first))
})

test_that("hp_fun.drc inverts hc_fun.drc", {
  skip_if_no_drc()
  p <- c(0.1, 0.25, 0.5)
  conc <- hc_fun(drc_fit(), proportion = p)$est

  expect_equal(hp_fun(drc_fit(), conc = conc)$est, p, tolerance = 0.005)
  conc <- hc_fun(drc_fit(), proportion = p, type = "relative")$est
  expect_equal(hp_fun(drc_fit(), conc = conc, type = "relative")$est, p, tolerance = 0.005)
})

test_that("hp_fun.drc returns NA above the evaluated range unless extrapolated", {
  skip_if_no_drc()
  expect_warning(
    out <- hp_fun(drc_fit(), conc = c(10, 40)),
    "Concentration(s) 40 are above the highest concentration evaluated", fixed = TRUE
  )
  expect_equal(is.na(out$est), c(FALSE, TRUE))

  expect_no_warning(out <- hp_fun(drc_fit(), conc = c(10, 40), extrapolate = TRUE))
  expect_true(out$est[2] > out$est[1] && out$est[2] <= 1)
})

test_that("hp_fun.glm infers the concentration variable and inverts hc_fun", {
  fit <- glm_fit()
  p <- c(0.1, 0.5)
  hc <- hc_fun(fit, proportion = p)
  out <- hp_fun(fit, conc = hc$est)

  expect_equal(fitted_x_var(fit), "conc")
  expect_equal(names(out), c("conc", "lcl", "est", "ucl"))
  expect_equal(out$est, p, tolerance = 0.005)
  expect_identical(hp_fun(fit, conc = hc$est, x_var = "conc"), out)
})

test_that("fitted_x_var asks for x_var when the fit has several candidates", {
  d <- data.frame(conc = c(0, 1, 2, 4), temp = c(1, 2, 1, 2), y = c(10, 9, 6, 2))
  fit <- stats::glm(y ~ conc + temp, data = d)

  expect_error(fitted_x_var(fit), "Supply x_var.*candidates conc, temp")
})

test_that("binomial fixtures have the expected classes and families", {
  skip_if_no_bayesnec()
  fits <- species_b_fits()
  expect_s3_class(fits$contaminant_a, "bayesnecfit")
  expect_s3_class(fits$contaminant_b, "bayesmanecfit")
  for (fit in fits[c("contaminant_a", "nec", "ecx")]) {
    expect_identical(stats::family(fit$fit)$family, "binomial")
  }
})

test_that("hp_fun agrees with decreasing toxval effects for binomial bnecfit inputs", {
  skip_if_no_bayesnec()
  fits <- species_b_fits()
  p <- c(0.1, 0.25, 0.5)
  for (name in c("contaminant_a", "contaminant_b")) {
    fit <- fits[[name]]
    x_range <- fits[[paste0(name, "_range")]]
    set.seed(1)
    hc <- hc_fun(fit, p)
    conc <- c(x_range[2], hc$est, x_range[1], hc$est[1])
    set.seed(1)
    out <- hp_fun(fit, conc)
    set.seed(1)
    direct <- toxval::effect_at(fit, x = conc, type = "absolute")

    expect_equal(nrow(out), length(conc))
    expect_equal(out$conc, conc)
    expect_equal(out$est, direct$estimate[direct$direction == "decreasing"])
    expect_equal(out$est[conc == x_range[1]], 0)
    expect_true(all(diff(out$est[order(conc)]) >= 0))
    expect_true(all(out$lcl >= 0 & out$lcl <= out$est &
                      out$est <= out$ucl & out$ucl <= 1))
    expect_true(all(abs(out$est[seq_along(p) + 1L] - p) <= 0.01))
  }
})

test_that("hp_fun uses the non-default aluminium SSD on the proportion scale", {
  skip_if_no_ssddata()
  fit <- aims_fits()$aims_aluminium_marine
  conc <- c(10, 35)
  expect_equal(hp_fun(fit, conc), ssdtools::ssd_hp(fit, conc = conc, proportion = TRUE))
})

test_that("species A fits use gaussian responses with left censoring at zero", {
  skip_if_no_bayesnec()
  for (fit in species_a_fits()[c("contaminant_a", "contaminant_b")]) {
    expect_s3_class(fit, "bayesnecfit")
    expect_identical(stats::family(fit$fit)$family, "gaussian")
    data <- fit$fit$data
    expect_true(any(data$response == 0))
    expect_equal(data$cens == "left", data$response == 0)
  }
})

test_that("hp_fun agrees with toxval and inverts hc_fun for species A", {
  skip_if_no_bayesnec()
  p <- c(0.1, 0.25, 0.5)
  for (fit in species_a_fits()[c("contaminant_a", "contaminant_b")]) {
    conc <- hc_fun(fit, p)$est
    out <- hp_fun(fit, conc)
    direct <- toxval::effect_at(fit, x = conc, type = "absolute")

    expect_equal(out$est, direct$estimate[direct$direction == "decreasing"])
    expect_true(all(abs(out$est - p) <= 0.01))
  }
})

test_that("CHARACTERISATION: hp_fun does not invert a small nec4param ECx on toxval's default grid", {
  # toxval::ecx() interpolates on a grid of concentrations, so the EC0.5 of a
  # nec4param fit lies below most realisations' threshold and hp_fun() returns 0.
  # Once toxval inverts the curve exactly, the first check should return 0.005.
  skip_if_no_bayesnec()
  fit <- species_a_fits()$contaminant_a
  expect_equal(hp_fun(fit, hc_fun(fit, 0.005)$est)$est, 0)

  fine <- hc_fun(fit, 0.005, resolution = 5000)$est
  expect_lt(abs(hp_fun(fit, fine)$est - 0.005), 5e-4)
})

test_that("a hurdle fit is read as its combined endpoint", {
  skip_if_no_bayesnec()
  fit <- hurdle_fit()
  conc <- c(0.5, 1)
  combined <- suppressWarnings(hp_fun(fit, conc, resolution = 50))
  growth <- suppressWarnings(hp_fun(fit$growth, conc, resolution = 50))
  survival <- suppressWarnings(hp_fun(fit$survival, conc, resolution = 50))

  expect_equal(combined$est,
               suppressWarnings(toxval::effect_at(fit, x = conc, type = "absolute",
                                                  resolution = 50,
                                                  which = "combined"))$estimate[c(1, 3)])
  # bayesnec takes the combined control as the product of the two part controls,
  # so the combined effect is 1 - (1 - growth)(1 - survival) at each draw.
  expect_true(all(combined$est >= pmax(growth$est, survival$est)))
})

test_that("which is refused on a hurdle fit, whichever part it names", {
  skip_if_no_bayesnec()
  fit <- hurdle_fit()
  expect_error(hp_fun(fit, conc = 1, which = "growth"), "reads the combined endpoint")
  expect_error(hc_fun(fit, proportion = 0.1, which = "survival"), "fit\\$survival")
  expect_error(hp_draws(fit, conc = 1, nboot = 5, which = "combined"),
               "reads the combined endpoint")
  # The parts are ordinary fits, so naming one as a stressor needs no argument.
  expect_s3_class(fit$growth, "bayesnecfit")
  expect_s3_class(fit$survival, "bayesnecfit")
})

test_that("hp_fun inverts hc_fun on a hurdle fit", {
  skip_if_no_bayesnec()
  fit <- hurdle_fit()
  p <- c(0.1, 0.25, 0.5)
  conc <- suppressWarnings(hc_fun(fit, p, resolution = 500))$est
  out <- suppressWarnings(hp_fun(fit, conc, resolution = 500))
  expect_true(all(abs(out$est - p) <= 0.01))
})

test_that("type = 'relative' spans the combined curve of a hurdle fit", {
  skip_if_no_bayesnec()
  fit <- hurdle_fit()
  conc <- c(0.5, 1)
  # bayesnec's own ecx() refuses type = "relative" on a combined curve, which has
  # no single fitted asymptote. msPAF asks toxval for "range" instead, the span to
  # the lowest combined response evaluated, which the combined curve does define.
  out <- suppressWarnings(hp_fun(fit, conc, type = "relative", resolution = 50))
  expect_equal(out$est,
               suppressWarnings(toxval::effect_at(fit, x = conc, type = "range",
                                                  resolution = 50,
                                                  which = "combined"))$estimate[c(1, 3)])

  p <- c(0.1, 0.25)
  back <- suppressWarnings(hc_fun(fit, p, type = "relative", resolution = 500))$est
  expect_true(all(abs(suppressWarnings(
    hp_fun(fit, back, type = "relative", resolution = 500))$est - p) <= 0.01))
})

test_that("a joint refit of a hurdle pair is one bayesnecfit and needs no which", {
  skip_if_no_bayesnec()
  fit <- joint_hurdle_fit()
  # bnec_joint() returns the two parts in one posterior as a bayesnecfit, whose
  # default prediction is the same combined endpoint. dpar would select a part.
  expect_s3_class(fit, "bayesnecfit")
  expect_false(inherits(fit, "bayesnechurdlefit"))
  out <- suppressWarnings(hp_fun(fit, conc = 1, resolution = 50))
  expect_equal(out$est,
               suppressWarnings(toxval::effect_at(fit, x = 1, type = "absolute",
                                                  resolution = 50))$estimate[1])
  expect_gt(out$est, suppressWarnings(hp_fun(fit, conc = 1, resolution = 50,
                                             dpar = "hu"))$est)
})
