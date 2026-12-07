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
    expand = FALSE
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
