# additive_hp(): additive proportion affected at given concentrations

test_that("additive_hp errors when x is not a named list", {
  skip_if_no_ssddata()
  expect_error(
    additive_hp(unname(test_fits()), fixed_conc = list(boron = 1, cadmium = 0.1)),
    "named list"
  )
})

test_that("additive_hp errors when fixed_conc is NULL", {
  skip_if_no_ssddata()
  expect_error(
    additive_hp(test_fits(), fixed_conc = NULL),
    "named list"
  )
})

test_that("additive_hp errors when fixed_conc omits a stressor", {
  skip_if_no_ssddata()
  expect_error(
    additive_hp(test_fits(), fixed_conc = list(boron = c(1, 5))),
    "must contain values for all elements"
  )
})

test_that("additive_hp expands to all combinations when expand = TRUE", {
  skip_if_no_ssddata()
  out <- additive_hp(test_fits(),
    fixed_conc = list(boron = c(1, 5), cadmium = c(0.1, 0.2))
  )

  expect_equal(nrow(out), 4L)
  expect_equal(names(out), c("boron", "cadmium", "additive_proportions"))
  expect_equal(out$boron, c(1, 5, 1, 5))
  expect_equal(out$cadmium, c(0.1, 0.1, 0.2, 0.2))
})

test_that("additive_hp pairs concentrations elementwise when expand = FALSE", {
  skip_if_no_ssddata()
  out <- additive_hp(test_fits(),
    fixed_conc = list(boron = c(1, 5), cadmium = c(0.1, 0.2)),
    FALSE
  )

  expect_equal(nrow(out), 2L)
  expect_equal(out$boron, c(1, 5))
  expect_equal(out$cadmium, c(0.1, 0.2))
})

test_that("additive_hp returns visibly", {
  skip_if_no_ssddata()
  expect_true(
    withVisible(additive_hp(test_fits(), fixed_conc = list(boron = 1, cadmium = 0.1)))$visible
  )
})

test_that("additive_hp reproduces the ccme_boron/cadmium joint proportions", {
  skip_if_no_ssddata()
  out <- additive_hp(test_fits(),
    fixed_conc = list(boron = c(1, 5), cadmium = c(0.1, 0.2))
  )

  expect_equal(out$additive_proportions,
    c(0.067790689479, 0.230942369545, 0.107595680643, 0.263780844595),
    tolerance = 1e-8
  )
})

test_that("additive_hp output is a valid proportion", {
  skip_if_no_ssddata()
  out <- additive_hp(test_fits(),
    fixed_conc = list(boron = c(1, 5), cadmium = c(0.1, 0.2))
  )

  expect_true(all(out$additive_proportions >= 0 & out$additive_proportions <= 1))
})

test_that("additive_hp applies Independent Action to the ssd_hp proportions", {
  skip_if_no_ssddata()
  fits <- test_fits()
  conc <- list(boron = c(1, 5), cadmium = c(0.1, 0.2))

  out <- additive_hp(fits, fixed_conc = conc)
  expect_equal(out$additive_proportions,
    1 - (1 - ssd_prop(fits$boron, out$boron)) *
      (1 - ssd_prop(fits$cadmium, out$cadmium)),
    tolerance = 1e-12
  )

  paired <- additive_hp(fits, fixed_conc = conc, expand = FALSE)
  expect_equal(paired$additive_proportions,
    1 - (1 - ssd_prop(fits$boron, conc$boron)) *
      (1 - ssd_prop(fits$cadmium, conc$cadmium)),
    tolerance = 1e-12
  )
})

test_that("additive_hp keeps duplicate concentrations", {
  skip_if_no_ssddata()
  out <- additive_hp(test_fits(),
    fixed_conc = list(boron = c(1, 1), cadmium = 0.1)
  )

  expect_equal(nrow(out), 2L)
  expect_equal(out$additive_proportions[1], out$additive_proportions[2])
})

test_that("additive_hp on SSDs with unsorted duplicates agrees with per-value predictions", {
  skip_if_no_ssddata()
  fits <- test_fits()
  conc <- list(boron = c(10, 1, 5, 1), cadmium = c(0.1, 0.2))
  out <- additive_hp(fits, fixed_conc = conc)
  expected <- expand.grid(conc)
  p1 <- vapply(expected$boron, function(ci) ssd_prop(fits$boron, ci), numeric(1))
  p2 <- vapply(expected$cadmium, function(ci) ssd_prop(fits$cadmium, ci), numeric(1))

  expect_equal(out$boron, expected$boron)
  expect_equal(out$cadmium, expected$cadmium)
  expect_equal(out$additive_proportions, 1 - (1 - p1) * (1 - p2), tolerance = 1e-10)
})

test_that("additive_hp rejects unknown arguments for SSD fits", {
  skip_if_no_ssddata()
  expect_error(
    additive_hp(test_fits(),
      fixed_conc = list(boron = 1, cadmium = 0.1), not_an_argument = 3
    ),
    "must be unused"
  )
})

test_that("additive_hp reports unequal lengths when expand = FALSE", {
  skip_if_no_ssddata()
  expect_error(
    additive_hp(test_fits(),
      fixed_conc = list(boron = c(1, 5, 10), cadmium = c(0.1, 0.2)),
      expand = FALSE
    ),
    "same length.*boron = 3, cadmium = 2"
  )
})

test_that("additive_hp crosses unequal lengths when expand = TRUE", {
  skip_if_no_ssddata()
  out <- additive_hp(test_fits(),
    fixed_conc = list(boron = c(1, 5, 10), cadmium = c(0.1, 0.2)),
    expand = TRUE
  )

  expect_equal(out$boron, c(1, 5, 10, 1, 5, 10))
  expect_equal(out$cadmium, c(0.1, 0.1, 0.1, 0.2, 0.2, 0.2))
})

test_that("additive_hp crosses bnecfit concentrations and applies Independent Action", {
  skip_if_no_bayesnec()
  fits <- bnec_fits()[c("nec", "ecx")]
  conc <- list(nec = c(1.5, 0.5, 1.5), ecx = c(1, 1.5))
  p1 <- hp_fun(fits$nec, conc = conc$nec)$est
  p2 <- hp_fun(fits$ecx, conc = conc$ecx)$est
  out <- additive_hp(fits, fixed_conc = conc, expand = TRUE)

  expect_equal(nrow(out), 6L)
  expect_equal(out$nec, rep(conc$nec, times = 2))
  expect_equal(out$ecx, rep(conc$ecx, each = 3))
  expect_equal(out$additive_proportions,
    1 - (1 - rep(p1, times = 2)) * (1 - rep(p2, each = 3))
  )
})

test_that("additive_hp pairs bnecfit concentrations and applies Independent Action", {
  skip_if_no_bayesnec()
  fits <- bnec_fits()[c("nec", "ecx")]
  conc <- list(nec = c(1.5, 0.5), ecx = c(1, 1.5))
  p1 <- hp_fun(fits$nec, conc = conc$nec)$est
  p2 <- hp_fun(fits$ecx, conc = conc$ecx)$est
  out <- additive_hp(fits, fixed_conc = conc, expand = FALSE)

  expect_equal(nrow(out), 2L)
  expect_equal(out$nec, conc$nec)
  expect_equal(out$ecx, conc$ecx)
  expect_equal(out$additive_proportions, 1 - (1 - p1) * (1 - p2))
})


test_that("additive_hp uses supplied proportions and reports their concentrations", {
  skip_if_no_ssddata()
  fits <- test_fits()
  prop <- list(cadmium = c(0.02, 0.01), boron = c(0.05, 0.02, 0.05))
  expected <- expand.grid(prop[names(fits)])
  out <- additive_hp(fits, fixed_prop = prop)

  expect_equal(names(out), c(names(fits), "additive_proportions"))
  expect_true(all(out$additive_proportions >= 0 & out$additive_proportions <= 1))
  expect_equal(out$additive_proportions, 1 - apply(1 - expected, 1, prod))
  expect_equal(out$boron, predict_fun(fits$boron, proportion = expected$boron)$est)
  expect_equal(out$cadmium, predict_fun(fits$cadmium, proportion = expected$cadmium)$est)
})

test_that("additive_hp crosses or pairs mixed fixed values in fit order", {
  skip_if_no_ssddata()
  fits <- test_fits()
  conc <- list(cadmium = c(0.1, 0.2))
  prop <- list(boron = c(0.05, 0.02))
  boron_conc <- predict_fun(fits$boron, proportion = prop$boron)$est
  cadmium_prop <- ssd_prop(fits$cadmium, conc$cadmium)

  for(expand in c(TRUE, FALSE)){
    i <- if(expand) c(1, 2, 1, 2) else 1:2
    j <- if(expand) c(1, 1, 2, 2) else 1:2
    out <- additive_hp(fits, conc, expand = expand, fixed_prop = prop)
    expect_equal(names(out), c(names(fits), "additive_proportions"))
    expect_equal(out$boron, boron_conc[i])
    expect_equal(out$cadmium, conc$cadmium[j])
    expect_true(all(out$additive_proportions >= 0 & out$additive_proportions <= 1))
    expect_equal(out$additive_proportions, 1 - (1 - prop$boron[i]) * (1 - cadmium_prop[j]))
  }
})

test_that("additive_hp agrees when a concentration is replaced by its effect", {
  skip_if_no_ssddata()
  fits <- test_fits()
  conc <- list(boron = c(1, 5), cadmium = c(0.1, 0.2))
  by_conc <- additive_hp(fits, conc)
  prop <- list(boron = hp_fun(fits$boron, conc = conc$boron)$est)
  mixed <- additive_hp(fits, fixed_conc = conc["cadmium"], fixed_prop = prop)

  expect_equal(mixed$additive_proportions, by_conc$additive_proportions, tolerance = 1e-10)
})

test_that("additive_hp accepts SSD endpoints without a censoring warning", {
  skip_if_no_ssddata()
  out <- expect_no_warning(additive_hp(test_fits()["boron"],
    fixed_prop = list(boron = c(0, 1)), fixed_conc = NULL
  ))

  expect_equal(out$boron, c(0, Inf))
  expect_equal(out$additive_proportions, c(0, 1))
})

test_that("additive_hp validates names and lengths across both fixed lists", {
  skip_if_no_ssddata()
  fits <- test_fits()
  expect_error(
    additive_hp(fits, list(boron = 1), fixed_prop = list(boron = 0.05, cadmium = 0.02)),
    "both fixed_conc and fixed_prop.*boron"
  )
  expect_error(
    additive_hp(fits, fixed_prop = list(boron = 0.05)),
    "must contain values for all elements of x.*cadmium"
  )
  expect_error(
    additive_hp(fits, list(boron = 1), fixed_prop = list(cadmium = 0.02, nickel = 0.1)),
    "not in x.*nickel"
  )
  expect_error(
    additive_hp(fits, list(boron = 1:3), fixed_prop = list(cadmium = c(0.02, 0.03)), expand = FALSE),
    "same length.*boron = 3, cadmium = 2"
  )
})

test_that("additive_hp requires numeric, non-missing proportions within [0, 1]", {
  skip_if_no_ssddata()
  for(p in list(-0.01, 1.01, NA_real_, "0.05", matrix(0.05))){
    expect_error(
      additive_hp(test_fits(), list(boron = 1), fixed_prop = list(cadmium = p)),
      "fixed_prop.*within \\[0, 1\\].*cadmium"
    )
  }
})

test_that("additive_hp retains censored fixed concentrations and warns once", {
  skip_if_no_bayesnec()
  fixture <- bnec_fits()
  fits <- fixture[c("nec", "ecx")]
  conc <- c(1, 1.5)
  ecx_prop <- hp_fun(fits$ecx, conc = conc)$est
  warnings <- list()
  out <- withCallingHandlers(
    additive_hp(fits, fixed_conc = list(ecx = conc), fixed_prop = list(nec = c(0, 0.5)),
                x_range = c(fixture$x_range[1], 1.52)),
    warning = function(w){
      warnings[[length(warnings) + 1L]] <<- w
      invokeRestart("muffleWarning")
    }
  )

  expect_length(warnings, 1)
  expect_s3_class(warnings[[1]], "mspaf_censored")
  expect_equal(names(out), c("nec", "ecx", "additive_proportions"))
  expect_equal(out$nec, c(0, Inf, 0, Inf))
  expect_true(all(is.finite(out$additive_proportions)))
  expect_equal(out$additive_proportions, 1 - rep(c(1, 0.5), 2) * (1 - rep(ecx_prop, each = 2)))
})

test_that("additive_hp requires at least one value per fixed stressor", {
  fits <- list(boron = NULL, cadmium = NULL)
  expect_error(additive_hp(fits, list(boron = numeric()), fixed_prop = list(cadmium = 0.1)),
               "at least one fixed value.*boron")
  expect_error(additive_hp(fits, list(boron = 1), fixed_prop = list(cadmium = numeric())),
               "at least one fixed value.*cadmium")
})

test_that("additive_hp checks the fit class at zero effect", {
  fit <- structure(list(), class = c("bayesnecgroupfit", "bnecfit"))
  expect_error(additive_hp(list(nec = fit), fixed_prop = list(nec = 0)), "bayesnecgroupfit")
})

test_that("additive_hp preserves stressor names and reserves the result name", {
  skip_if_no_ssddata()
  fits <- setNames(test_fits(), c("...", "..1"))
  out <- additive_hp(fits, setNames(list(1, 0.1), names(fits)), FALSE)
  expect_named(out, c(names(fits), "additive_proportions"))
  names(fits)[1] <- "additive_proportions"
  expect_error(additive_hp(fits), "additive_proportions is reserved")
})

test_that("additive_hp passes x_range to hp_fun for a bnecfit", {
  # Under type = "relative" the span is the response range up to the upper limit.
  skip_if_no_bayesnec()
  fit <- bnec_fits()$nec
  conc <- c(1, 1.5)
  x_range <- c(bnec_fits()$x_range[1], 1.52)
  out <- additive_hp(list(nec = fit), list(nec = conc), FALSE, "relative", x_range = x_range)

  expected <- hp_fun(fit, conc = conc, type = "relative", x_range = x_range)$est
  expect_equal(out$additive_proportions, expected)
  expect_gt(expected[2], hp_fun(fit, conc = 1.5, type = "relative")$est)
})

test_that("additive_hp requires concentrations in fitted units", {
  fits <- list(nec = fake_bnecfit(), ecx = fake_bnecfit())
  expect_error(
    additive_hp(fits, list(ecx = 1.5), fixed_prop = list(nec = 0.1), xform = log),
    "requires concentrations in fitted units"
  )
})

test_that("additive_hp combines a drc and a glm stressor", {
  skip_if_no_drc()
  fits <- list(survival = glm_fit(), ryegrass = drc_fit())
  conc <- list(survival = c(1, 3), ryegrass = c(1, 3))
  out <- additive_hp(fits, fixed_conc = conc)

  expect_equal(out$survival, rep(conc$survival, 2))
  expect_equal(out$ryegrass, rep(conc$ryegrass, each = 2))
  expect_equal(out$additive_proportions,
    1 - (1 - rep(hp_fun(glm_fit(), conc = conc$survival)$est, 2)) *
      (1 - rep(hp_fun(drc_fit(), conc = conc$ryegrass)$est, each = 2))
  )
})

test_that("additive_hp reports a drc concentration of 0 at zero effect", {
  skip_if_no_drc()
  fits <- list(survival = glm_fit(), ryegrass = drc_fit())
  out <- additive_hp(fits, fixed_conc = list(survival = 1),
                     fixed_prop = list(ryegrass = c(0, 0.1)))

  expect_equal(out$ryegrass, c(0, hc_fun(drc_fit(), proportion = 0.1)$est))
  expect_equal(out$additive_proportions,
               1 - (1 - hp_fun(glm_fit(), conc = 1)$est) * c(1, 0.9))
})

test_that("additive_hp refuses a list that mixes an SSD and a concentration-response fit", {
  skip_if_no_ssddata()
  skip_if_no_drc()
  fits <- list(boron = test_fits()$boron, ryegrass = drc_fit())
  conc <- list(boron = 1, ryegrass = 1)
  expect_error(additive_hp(fits, fixed_conc = conc),
               "^additive_hp\\(\\): x mixes species sensitivity distributions")
})

test_that("additive_hp combines two binomial single fits by Independent Action", {
  skip_if_no_bayesnec()
  fits <- species_b_fits()[c("contaminant_a", "nec")]
  out <- additive_hp(fits, fixed_conc = list(contaminant_a = c(150, 200), nec = c(15, 30)))
  p_a <- hp_fun(fits$contaminant_a, out$contaminant_a)$est
  p_nec <- hp_fun(fits$nec, out$nec)$est

  expect_equal(nrow(out), 4L)
  expect_equal(out$additive_proportions, 1 - (1 - p_a) * (1 - p_nec))
})

test_that("additive_hp combines species B's two contaminants by Independent Action", {
  skip_if_no_bayesnec()
  species <- species_b_fits()
  fits <- list(contaminant_a = species$contaminant_a, contaminant_b = species$ecx)
  out <- additive_hp(fits, fixed_conc = list(contaminant_a = c(150, 200),
                                             contaminant_b = c(2, 4)))
  p_a <- hp_fun(fits$contaminant_a, out$contaminant_a)$est
  p_b <- hp_fun(fits$contaminant_b, out$contaminant_b)$est

  expect_equal(nrow(out), 4L)
  expect_equal(out$additive_proportions, 1 - (1 - p_a) * (1 - p_b))
})

test_that("additive_hp crosses species A concentrations and warns above the range", {
  skip_if_no_bayesnec()
  species <- species_a_fits()
  fits <- species[c("contaminant_a", "contaminant_b")]
  tested <- fits$contaminant_a$fit$data$conc
  low <- min(tested[tested > 0]) / 2
  high <- species$contaminant_a_range[2] + 1
  conc <- list(contaminant_a = c(low, 20, high), contaminant_b = c(25, 55))
  msg <- paste("Concentration(s)", high, "are above the highest concentration evaluated and return NA")
  expect_warning(out <- additive_hp(fits, fixed_conc = conc, expand = TRUE), msg, fixed = TRUE)

  expect_equal(out$contaminant_a, rep(conc$contaminant_a, 2))
  expect_equal(out$contaminant_b, rep(conc$contaminant_b, each = 3))
  expect_identical(is.na(out$additive_proportions), out$contaminant_a == high)
  expect_warning(a <- hp_fun(fits$contaminant_a, conc$contaminant_a)$est, msg, fixed = TRUE)
  b <- hp_fun(fits$contaminant_b, conc$contaminant_b)$est
  expect_equal(out$additive_proportions, 1 - (1 - rep(a, 2)) * (1 - rep(b, each = 3)))
})

test_that("additive_hp keeps unique species A scenarios paired", {
  skip_if_no_bayesnec()
  fits <- species_a_fits()[c("contaminant_a", "contaminant_b")]
  scenarios <- data.frame(
    sample = 1:4, contaminant_a = c(30, 20, 30, 30), contaminant_b = c(25, 55, 25, 55)
  )
  fixed_conc <- as.list(unique(scenarios[c("contaminant_a", "contaminant_b")]))
  out <- additive_hp(fits, fixed_conc = fixed_conc, expand = FALSE)

  expect_equal(nrow(out), 3L)
  expect_equal(out$contaminant_a, fixed_conc$contaminant_a)
  expect_equal(out$contaminant_b, fixed_conc$contaminant_b)
  a <- hp_fun(fits$contaminant_a, fixed_conc$contaminant_a)$est
  b <- hp_fun(fits$contaminant_b, fixed_conc$contaminant_b)$est
  expect_equal(out$additive_proportions, 1 - (1 - a) * (1 - b))
})
