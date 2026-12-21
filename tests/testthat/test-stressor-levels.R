fake_stressor_group <- function(levels, joint = FALSE){
  cls <- if (joint) "bayesnecjointfit" else "bayesnecgroupfit"
  structure(list(levels = levels), class = c(cls, "bnecfit"))
}

test_that("fitted levels expand in order and replace the enclosing fit name", {
  separate <- structure(list(), class = "glm")
  joint <- fake_stressor_group(c("copper", "zinc"), joint = TRUE)
  grouped <- fake_stressor_group(c("nickel", "lead"))
  x <- expand_stressor_levels(list(cadmium = separate, refit = joint,
                                  fit = grouped, other = fake_stressor_group("iron", joint = TRUE)),
                             "additive_hp")

  expect_named(x, c("cadmium", "copper", "zinc", "nickel", "lead", "iron"))
  expect_identical(x$cadmium, separate)
  expect_identical(x$copper$fit, joint)
  expect_identical(x$zinc$level, "zinc")
  ids <- stressor_groups(x)
  expect_identical(ids[2], ids[3])
  expect_length(unique(ids), 5)
})

test_that("expanded stressor names must be usable and unique", {
  joint <- fake_stressor_group(c("copper", "zinc"), joint = TRUE)
  expect_error(additive_predict(list(joint)), "named list")
  # A grouped fit is itself a list, so an unwrapped fit would otherwise reach
  # the stressor-name checks as a list of its internal elements.
  expect_error(additive_predict(joint), "inside a named list")
  expect_error(additive_hp(list(metals = joint), fixed_conc = list(metals = 1)),
               "Stressors in x: copper, zinc")
  expect_error(additive_hp(list(fit = fake_stressor_group(c("a", "a_ucl"))),
                           ci = TRUE), "reserved")
  expect_error(expand_stressor_levels(list(copper = 1, joint = joint), "additive_hc"),
               "Duplicate names: copper")
  expect_error(expand_stressor_levels(list(first = joint, second = joint), "additive_hc"),
               "Duplicate names: copper, zinc")
  expect_error(expand_stressor_levels(list(fits = fake_stressor_group(NA_character_)),
                                     "additive_hc"),
               "non-empty fitted level names")
  x <- expand_stressor_levels(list(fits = joint), "additive_hc")
  expect_error(stressor_metric(toxval::ecx, x$copper, proportion = 0.1, pool = "mixture"),
               "pool = \"none\"")
})

test_that("an unwrapped hurdle fit is named rather than read as a list of fits", {
  fit <- stored_fit("bayesnec_hurdle_log")
  expect_s3_class(fit, "bayesnechurdlefit")
  # A hurdle fit is one stressor, so it is never expanded into levels, but it is
  # a list of its two parts and would otherwise reach the stressor-name checks.
  expect_error(additive_hp(fit, fixed_conc = list(growth = 1, survival = 1)),
               "supply a bayesnechurdlefit inside a named list")
  expect_error(additive_hc(fit, proportion = 0.1),
               "supply a bayesnechurdlefit inside a named list")
  expect_named(expand_stressor_levels(list(both = fit), "additive_hp"), "both")
})

test_that("equal requests reuse all levels within one fit and one call", {
  fit <- fake_stressor_group(c("a", "b"), joint = TRUE)
  count <- 0L
  local_mocked_bindings(
    toxval_predict = function(object, ...){
      list(keys = list(group = object$levels), meta = list(x_range = list(c(0, 2), c(0, 2))))
    }
  )
  metric <- function(object, x, pool){
    count <<- count + 1L
    data.frame(group = object$levels, estimate = c(x, x + 1))
  }
  x <- expand_stressor_levels(list(fit = fit), "additive_hp")
  expect_equal(stressor_metric(metric, x$a, x = 1)$estimate, 1)
  expect_equal(stressor_metric(metric, x$b, x = 1)$estimate, 2)
  expect_equal(count, 1L)
  expect_equal(stressor_metric(metric, x$b, x = 2)$estimate, 3)
  expect_equal(count, 2L)
  other <- expand_stressor_levels(list(fit = fit), "additive_hp")
  expect_equal(stressor_metric(metric, other$b, x = 2)$estimate, 3)
  expect_equal(count, 3L)
})

test_that("draw pairing samples once per joint fit and separately for grouped levels", {
  joint <- fake_stressor_group(c("copper", "zinc"), joint = TRUE)
  grouped <- fake_stressor_group(c("nickel", "lead"))
  x <- expand_stressor_levels(list(joint = joint, grouped = grouped), "additive_hp")
  indexed_draws <- lapply(x, function(fit) matrix(seq_len(40L), ncol = 1L))
  set.seed(1)
  paired <- pair_draws(indexed_draws, 20L, stressor_groups(x))
  expect_identical(paired$copper, paired$zinc)
  expect_false(identical(paired$copper, paired$nickel))
  expect_false(identical(paired$nickel, paired$lead))
})

test_that("a joint fit keeps the fixed effect matched with the free curve", {
  fit <- fake_stressor_group(c("free", "fixed"), joint = TRUE)
  p <- seq(0.01, 0.15, length.out = 100)
  remaining <- (0.2 - p) / (1 - p)
  local_mocked_bindings(
    hp_fun = function(x, conc, ...) data.frame(est = 0.08),
    predict_fun = function(x, proportion, ...) data.frame(proportion, est = proportion),
    hp_draws = function(...) matrix(p),
    hc_draws = function(x, proportion, ...) outer(1 / remaining, proportion)
  )
  set.seed(40)
  out <- additive_hc(list(metals = fit), 0.2, fixed_conc = list(fixed = 1),
                     ci = TRUE, nboot = 100)
  # Each fixed draw's remaining effect is exactly the effect at concentration 1
  # on the corresponding free curve. Shuffling them separately breaks the identity.
  expect_equal(out$free_lcl, 1)
  expect_equal(out$free_ucl, 1)
})

test_that("grouped levels retain the control and full posterior of each separate fit", {
  fit <- stored_fit("bayesnec_group_unequal")
  x <- expand_stressor_levels(list(fits = fit), "additive_hp")
  expect_equal(toxval_range(x$a), c(0, 2))
  expect_equal(toxval_range(x$b), c(0.2, 2.2))
  n <- c(a = 40L, b = 32L)
  for (level in names(x)) {
    fx <- stressor_metric(toxval::effect_at, x[[level]], x = c(1, 0.9, 1),
                         resolution = 30, draws = TRUE)
    expected_fx <- toxval::effect_at(fit$fits[[level]], x = c(1, 0.9, 1),
                                    resolution = 30, draws = TRUE)
    expect_equal(fx$x[fx$direction == "decreasing"], c(1, 0.9, 1))
    expect_equal(fx$estimate, expected_fx$estimate)
    expect_identical(fx$draws, expected_fx$draws)
    expect_true(all(vapply(fx$draws, nrow, integer(1)) == n[[level]]))

    hc <- suppressWarnings(stressor_metric(toxval::ecx, x[[level]], proportion = 0.1,
                                           resolution = 30, draws = TRUE))
    expected_hc <- suppressWarnings(toxval::ecx(fit$fits[[level]], proportion = 0.1,
                                                resolution = 30, draws = TRUE))
    expect_equal(hc$estimate, expected_hc$estimate)
    expect_identical(hc$draws, expected_hc$draws)
  }
  expect_warning(unextended <- stressor_metric(toxval::effect_at, x$a, x = 2.1,
                                                resolution = 30), "exceed an evaluated range")
  expect_true(all(is.na(unextended$estimate)))
  extended <- stressor_metric(toxval::effect_at, x$a, x = 2.1, resolution = 30,
                              extrapolate = TRUE)
  expect_true(is.finite(extended$estimate[extended$direction == "decreasing"]))
  expect_gt(x$a$cache$args[["extrapolate"]], 2.2)
  # Level a ends at 2 and level b at 2.2. Within a's own range, extrapolate must
  # become FALSE rather than extending to b's maximum. An absolute or relative
  # effect does not depend on the upper limit, so read the translated value from
  # the cache: the estimate alone cannot distinguish the two.
  within <- stressor_metric(toxval::effect_at, x$a, x = 2, resolution = 30,
                            extrapolate = TRUE)
  expect_false(x$a$cache$args[["extrapolate"]])
  expect_equal(within$estimate,
               stressor_metric(toxval::effect_at, x$a, x = 2, resolution = 30)$estimate)
})

test_that("separate metric calls keep the joint posterior draw positions", {
  fit <- stored_fit("bayesnec_joint_shifted")
  x <- expand_stressor_levels(list(fits = fit), "additive_hp")
  expect_length(unique(stressor_groups(x)), 1)
  set.seed(1)
  observed_ecx <- lapply(x, function(stressor){
    suppressWarnings(stressor_metric(toxval::ecx, stressor, proportion = 0.1,
                                     resolution = 40, draws = TRUE))
  })
  expected_ecx <- suppressWarnings(bayesnec::ecx(fit, ecx_val = 10, resolution = 40,
                                                  pool = "none", posterior = TRUE))
  set.seed(2)
  first <- stressor_metric(toxval::effect_at, x$a, x = 1, resolution = 40, draws = TRUE)
  set.seed(3)
  x <- expand_stressor_levels(list(fits = fit), "additive_hp")
  second <- stressor_metric(toxval::effect_at, x$b, x = 1, resolution = 40, draws = TRUE)
  combined <- toxval::effect_at(fit, x = 1, pool = "none", resolution = 40, draws = TRUE)
  for (level in names(x)) {
    rows <- observed_ecx[[level]]
    observed <- rows$draws[[which(rows$direction == "decreasing")]]
    expect_identical(observed$.draw, seq_len(40L))
    expect_equal(observed$value.draw, as.numeric(expected_ecx[[level]]), tolerance = 2e-5)
  }
  expect_identical(first$draws, combined$draws[combined$group == "a"])
  expect_identical(second$draws, combined$draws[combined$group == "b"])
})

test_that("nested observed group curves cannot stand for one stressor each", {
  fit <- stored_fit("bayesnec_group_plates")
  x <- expand_stressor_levels(list(fits = fit), "additive_hp")
  expect_error(stressor_metric(toxval::effect_at, x$a, x = 1, resolution = 30),
               "one concentration-response curve per stressor level")
})

test_that("the additive functions use fitted levels as stressor names", {
  fit <- stored_fit("bayesnec_group_unequal")
  fits <- list(metals = fit)
  conc <- list(b = c(0.1, 1.1), a = c(0.5, 1))
  separate <- fit$fits[fit$levels]
  out <- additive_hp(fits, conc, expand = FALSE)
  expect_identical(names(out), c("a", "b", "additive_proportions"))
  expect_equal(out, additive_hp(separate, conc, expand = FALSE))
  expect_equal(additive_predict(fits, c(0.1, 0.2)),
               additive_predict(separate, c(0.1, 0.2)))
  contribution <- additive_contribution(fits, conc, expand = FALSE)
  expect_equal(contribution$stressor, rep(c("a", "b"), 2))
  expect_equal(contribution$additive_proportions, rep(out$additive_proportions, each = 2))
  expect_equal(additive_hc(fits, 0.2, fixed_prop = list(b = 0.05), n_prop = 10),
               additive_hc(separate, 0.2, fixed_prop = list(b = 0.05), n_prop = 10))
  # Levels of a bnec_group() fit are fitted separately, so their draws must be
  # permuted independently, as for the same levels supplied as separate fits.
  set.seed(11)
  expect_warning(grouped_ci <- additive_hp(fits, conc, expand = FALSE, ci = TRUE,
                                           nboot = 100), "32 paired draws")
  set.seed(11)
  expect_equal(grouped_ci, suppressWarnings(
    additive_hp(separate, conc, expand = FALSE, ci = TRUE, nboot = 100)))
  set.seed(12)
  grouped_hc <- suppressWarnings(
    additive_hc(fits, 0.3, fixed_conc = list(b = 0.3), n_prop = 10,
                ci = TRUE, nboot = 100))
  set.seed(12)
  expect_equal(grouped_hc, suppressWarnings(
    additive_hc(separate, 0.3, fixed_conc = list(b = 0.3), n_prop = 10,
                ci = TRUE, nboot = 100)))
  expect_error(additive_hp(fits, fixed_prop = list(metals = 0.1)), "not in x")
  expect_error(additive_predict(c(fits, list(a = fit$fits$a))), "Duplicate names")
})

test_that("joint HP intervals reproduce the original pairs of posterior draws", {
  fit <- stored_fit("bayesnec_joint_shifted")
  both <- toxval::effect_at(fit, x = 1, draws = TRUE, pool = "none")
  dec <- both[both$direction == "decreasing", ]
  effects <- lapply(dec$draws, function(d) pmin(1, pmax(0, d$value.draw)))
  expected <- 1 - (1 - effects[[1]]) * (1 - effects[[2]])
  set.seed(40)
  expect_warning(out <- additive_hp(list(metals = fit), list(b = 1, a = 1),
                                    ci = TRUE, nboot = 100), "40 paired draws")
  expect_equal(c(out$additive_proportions_lcl, out$additive_proportions_ucl),
               quantile(expected, c(0.025, 0.975), names = FALSE))
  expect_warning(hc <- additive_hc(list(metals = fit), 0.3, fixed_conc = list(b = 0.3),
                                   n_prop = 10, ci = TRUE, nboot = 100), "40 paired draws")
  expect_named(hc, c("a", "a_lcl", "a_ucl", "b", "additive_proportions", "proportion"))
  expect_equal(nrow(hc), 1L)
  expect_true(hc$a_lcl <= hc$a_ucl)
})
