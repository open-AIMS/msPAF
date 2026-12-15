# hc_fun(): proportion affected -> hazard concentration

test_that("hc_fun is generic with methods for every supported class", {
  methods <- as.character(utils::methods("hc_fun"))
  for (cls in c("fitdists", "bnecfit", "drc", "glm", "brmsfit")) {
    expect_true(paste0("hc_fun.", cls) %in% methods)
  }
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
  skip_if_no_bayesnec()
  p <- c(0.07, 0.1, 0.25, 0.5)
  out <- hc_fun(bnec_fits()$nec, proportion = p)

  expect_setequal(names(out), c("proportion", "est", "lcl", "ucl", "censored"))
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

test_that("hc_fun.bnecfit returns a censored estimate as Inf", {
  # The nec4param EC50 is about 1.67, so an upper limit of 1.52 censors it.
  skip_if_no_bayesnec()
  fits <- bnec_fits()
  warnings <- capture_warnings(
    out <- hc_fun(fits$nec, proportion = c(0.1, 0.5, 0.9),
      x_range = c(fits$x_range[1], 1.52)
    )
  )

  expect_length(warnings, 1L)
  expect_match(warnings, "0.1, 0.5, 0.9 and is returned as Inf")
  expect_equal(out$est[2:3], c(Inf, Inf))
  expect_true(all(out$censored[2:3] > 0.5))
  expect_true(is.finite(out$est[1]) && out$est[1] < 1.52)
  expect_true(out$censored[1] > 0 && out$censored[1] < 0.5)
  # Some draws at 0.1 are censored, so the upper limit is too.
  expect_equal(out$ucl[1], Inf)
})

test_that("hc_fun.bnecfit returns Inf where every draw is censored", {
  # toxval returns NA here, as no draw crosses the target.
  skip_if_no_bayesnec()
  fits <- bnec_fits()
  out <- suppressWarnings(
    hc_fun(fits$nec, proportion = 0.9, x_range = c(fits$x_range[1], 1.68))
  )

  expect_equal(out$censored, 1)
  expect_equal(unlist(out[c("est", "lcl", "ucl")], use.names = FALSE), rep(Inf, 3))
})

test_that("hc_fun.bnecfit applies increasing xform to finite concentration draws", {
  skip_if_no_bayesnec()
  fits <- bnec_fits()
  x_range <- c(fits$x_range[1], 1.52)
  out <- suppressWarnings(hc_fun(fits$nec, proportion = 0.1, x_range = x_range))
  transformed <- suppressWarnings(
    hc_fun(fits$nec, proportion = 0.1, x_range = x_range, xform = log)
  )

  expect_equal(transformed$est, log(out$est))
  expect_equal(transformed$lcl, log(out$lcl))
  expect_equal(transformed$ucl, Inf)
  expect_equal(transformed$censored, out$censored)
  expect_error(
    hc_fun(fits$nec, proportion = 0.1, x_range = x_range, xform = function(z) -z),
    "finite values in increasing order"
  )
})

test_that("hc_fun.bnecfit with type = 'relative' inverts hp_fun with the same type", {
  skip_if_no_bayesnec()
  fit <- bnec_fits()$nec
  p <- c(0.1, 0.25, 0.5)
  conc <- hc_fun(fit, proportion = p, type = "relative")$est

  expect_equal(hp_fun(fit, conc = conc, type = "relative")$est, p, tolerance = 0.02)
  expect_error(hc_fun(fake_bnecfit(), proportion = 0.1, type = "range"),
    "should be one of"
  )
})

test_that("hc_fun.bnecfit refuses bayesnec classes that contain more than one curve", {
  for (cls in c("bayesnecgroupfit", "bayesnechurdlefit", "bayesnecjointfit")) {
    fit <- structure(list(), class = c(cls, "bnecfit"))
    expect_error(hc_fun(fit, proportion = 0.1), cls)
  }
})

test_that("toxval's censoring warning is muffled and other warnings are kept", {
  # The texts follow toxval predev and toxval main (v2.0.0) respectively.
  predev <- paste0(
    "1 row has a reported interval limit at the evaluated range boundary ",
    "because 27.3% of its realisations did not cross within that range; see ",
    "the `censored` column. Consider a wider `x_range`."
  )
  excluded <- "1 row has excluded realisations (2.0%) because their controls were non-finite."
  main <- paste0(
    "Some realisations have no crossing within the evaluated range, so a ",
    "reported quantile is at the highest concentration, or have no reference ",
    "and were excluded. Consider a wider `x_range`.\n"
  )

  expect_no_warning(muffle_toxval_censoring(warning(predev)))
  expect_no_warning(muffle_toxval_censoring(warning(paste0(main, "* decreasing: 27.2% censored"))))
  expect_warning(
    muffle_toxval_censoring(warning(paste(predev, excluded, sep = "\n"))),
    "excluded realisations", fixed = TRUE
  )
  expect_warning(
    muffle_toxval_censoring(warning(paste0(main, "* decreasing: 5.0% censored, 2.0% excluded"))),
    "2.0% excluded", fixed = TRUE
  )
  expect_warning(muffle_toxval_censoring(warning("unrelated")), "unrelated")
})

test_that("hc_fun.brmsfit equals hc_fun.bnecfit on the same model", {
  skip_if_no_bayesnec()
  fit <- bnec_fits()$nec
  p <- c(0.1, 0.5)

  expect_equal(hc_fun(fit$fit, proportion = p), hc_fun(fit, proportion = p))
})

test_that("hc_fun.drc agrees with toxval::ecx() under the default seed", {
  skip_if_no_drc()
  p <- c(0.1, 0.5)
  ref <- toxval::ecx(drc_fit(), proportion = p, seed = 1)
  ref <- ref[ref$direction == "decreasing", ]
  out <- hc_fun(drc_fit(), proportion = p)

  expect_equal(names(out), c("proportion", "est", "lcl", "ucl", "censored"))
  expect_equal(out$proportion, p)
  expect_equal(out$est, ref$estimate)
  expect_equal(out$lcl, ref$conf.low)
  expect_equal(out$ucl, ref$conf.high)
  expect_equal(out$censored, c(0, 0))
})

test_that("hc_fun.drc is reproducible and takes seed and n_boot", {
  skip_if_no_drc()
  first <- hc_fun(drc_fit(), proportion = 0.2)

  expect_identical(hc_fun(drc_fit(), proportion = 0.2), first)
  expect_false(identical(hc_fun(drc_fit(), proportion = 0.2, seed = 2L), first))
  expect_false(identical(hc_fun(drc_fit(), proportion = 0.2, n_boot = 200), first))
})

test_that("hc_fun.drc returns a censored estimate as Inf", {
  # The ryegrass EC50 is about 3.2, above the upper limit of 2.
  skip_if_no_drc()
  expect_warning(
    out <- hc_fun(drc_fit(), proportion = c(0.1, 0.5), x_range = c(0, 2)),
    class = "mspaf_censored"
  )

  expect_true(is.finite(out$est[1]))
  expect_equal(out$est[2], Inf)
  expect_equal(out$censored[2], 1)
})

test_that("hc_fun agrees with decreasing toxval ECx for binomial bnecfit inputs", {
  skip_if_no_bayesnec()
  fits <- species_b_fits()
  p <- c(0.1, 0.25, 0.5)
  for (name in c("contaminant_a", "contaminant_b")) {
    fit <- fits[[name]]
    x_range <- fits[[paste0(name, "_range")]]
    set.seed(1)
    absolute <- hc_fun(fit, p)
    set.seed(1)
    direct <- toxval::ecx(fit, proportion = p, type = "absolute")
    set.seed(1)
    relative <- hc_fun(fit, p, type = "relative")

    expect_equal(absolute$proportion, p)
    expect_equal(absolute$est, direct$estimate[direct$direction == "decreasing"])
    expect_true(all(absolute$est >= x_range[1] & absolute$est <= x_range[2]))
    expect_true(all(is.finite(relative$est)))
    expect_false(isTRUE(all.equal(relative$est, absolute$est)))
  }
})

test_that("hc_fun uses the supplied aluminium SSD when fitting options change HC10", {
  skip_if_no_ssddata()
  fit <- aims_fits()$aims_aluminium_marine
  default <- ssdtools::ssd_fit_dists(ssddata::aims_aluminium_marine)
  out <- hc_fun(fit, proportion = 0.1)

  expect_equal(out, ssdtools::ssd_hc(fit, proportion = 0.1))
  expect_false(isTRUE(all.equal(out$est, ssdtools::ssd_hc(default, proportion = 0.1)$est)))
})

test_that("hc_fun agrees with decreasing toxval ECx for species A", {
  skip_if_no_bayesnec()
  p <- c(0.1, 0.25, 0.5)
  for (fit in species_a_fits()[c("contaminant_a", "contaminant_b")]) {
    out <- hc_fun(fit, p)
    direct <- toxval::ecx(fit, proportion = p, type = "absolute")
    expect_equal(out$est, direct$estimate[direct$direction == "decreasing"])
  }
})

test_that("hc_fun.fitdists ignores toxval arguments and refuses xform", {
  skip_if_no_ssddata()
  fit <- test_fits()$boron
  expect_equal(hc_fun(fit, 0.1, resolution = 10, type = "relative"), hc_fun(fit, 0.1))
  expect_error(hc_fun(fit, 0.1, xform = log), "must be unused")
})
