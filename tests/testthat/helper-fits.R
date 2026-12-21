# Shared fixtures ------------------------------------------------------------
#
# The ccme_boron / ccme_cadmium datasets are small and the ssdtools fits are
# maximum likelihood, so they are deterministic and need no set.seed(). Fitting
# is cached in an environment rather than done at helper load time so that a
# machine without ssddata installed can still skip cleanly rather than error
# while sourcing helpers.

.mspaf_test_cache <- new.env(parent = emptyenv())

skip_if_no_ssddata <- function() {
  skip_if_not_installed("ssddata")
  skip_if_not_installed("ssdtools")
}

test_fits <- function() {
  if (is.null(.mspaf_test_cache$fits)) {
    .mspaf_test_cache$fits <- list(
      boron = ssdtools::ssd_fit_dists(ssddata::ccme_boron),
      cadmium = ssdtools::ssd_fit_dists(ssddata::ccme_cadmium)
    )
  }
  .mspaf_test_cache$fits
}

test_fits3 <- function() {
  if (is.null(.mspaf_test_cache$fits3)) {
    .mspaf_test_cache$fits3 <- c(
      test_fits(),
      chloride = list(ssdtools::ssd_fit_dists(ssddata::ccme_chloride))
    )
  }
  .mspaf_test_cache$fits3
}

aims_fits <- function() {
  if (is.null(.mspaf_test_cache$aims)) {
    marine <- list(
      aims_aluminium_marine = ssddata::aims_aluminium_marine,
      aims_gallium_marine = ssddata::aims_gallium_marine,
      aims_molybdenum_marine = ssddata::aims_molybdenum_marine
    )
    use_dists <- c("lnorm", "llogis", "lgumbel", "weibull", "gamma", "lnorm_lnorm")
    .mspaf_test_cache$aims <- lapply(marine, function(x) {
      ssdtools::ssd_fit_dists(
        data = x, left = "Conc", dists = use_dists, silent = TRUE,
        reweight = FALSE, min_pmix = 3 / nrow(x), computable = TRUE,
        at_boundary_ok = FALSE, rescale = FALSE
      )
    })
  }
  .mspaf_test_cache$aims
}

# Proportion affected on [0, 1], computed with ssdtools directly so that a check
# does not depend on hp_fun().
ssd_prop <- function(fit, conc) {
  ssdtools::ssd_hp(fit, conc = conc, proportion = TRUE)$est
}

# bayesnec ships manec_example, a fitted bayesmanecfit (gaussian, nec4param and
# ecx4param), so the bnecfit methods run without Stan. ecx() on the model
# average draws at random; the single models pulled out of it do not.
skip_if_no_bayesnec <- function() {
  skip_if_not_installed("bayesnec")
  skip_if_not_installed("brms")
}

bnec_fits <- function() {
  if (is.null(.mspaf_test_cache$bnec)) {
    ex <- bayesnec::manec_example
    # pull_out() recomputes bayesnec's own summaries on a grid of `resolution`
    # points. msPAF predicts from the brmsfit, so a coarse grid changes no result.
    .mspaf_test_cache$bnec <- list(
      manec = ex,
      nec = suppressMessages(bayesnec::pull_out(ex, model = "nec4param", resolution = 10)),
      ecx = suppressMessages(bayesnec::pull_out(ex, model = "ecx4param", resolution = 10)),
      x_range = range(ex$mod_fits[[1]]$fit$data$x)
    )
  }
  .mspaf_test_cache$bnec
}

species_a_fits <- function() {
  if (is.null(.mspaf_test_cache$continuous)) {
    a_fit <- readRDS(test_path("fixtures", "species_a_contaminant_a_nec4param.rds"))
    b_fit <- readRDS(test_path("fixtures", "species_a_contaminant_b_ecx4param.rds"))
    .mspaf_test_cache$continuous <- list(
      contaminant_a = a_fit, contaminant_b = b_fit,
      contaminant_a_range = range(a_fit$fit$data$conc),
      contaminant_b_range = range(b_fit$fit$data$conc)
    )
  }
  .mspaf_test_cache$continuous
}

species_b_fits <- function() {
  if (is.null(.mspaf_test_cache$binomial)) {
    a_fit <- readRDS(test_path("fixtures", "species_b_contaminant_a_ecx4param.rds"))
    b_fit <- readRDS(test_path("fixtures", "species_b_contaminant_b_manec.rds"))
    nec <- suppressMessages(bayesnec::pull_out(b_fit, model = "nec4param", resolution = 10))
    ecx <- suppressMessages(bayesnec::pull_out(b_fit, model = "ecx4param", resolution = 10))
    .mspaf_test_cache$binomial <- list(
      contaminant_a = a_fit, contaminant_b = b_fit, nec = nec, ecx = ecx,
      contaminant_a_range = range(a_fit$fit$data$conc),
      contaminant_b_range = range(nec$fit$data$conc)
    )
  }
  .mspaf_test_cache$binomial
}

# A stored bayesnechurdlefit, so the hurdle tests need no Stan. Its two parts
# are ordinary bayesnecfit objects, which msPAF takes as stressors of their own.
hurdle_fit <- function() {
  if (is.null(.mspaf_test_cache$hurdle)) {
    .mspaf_test_cache$hurdle <- stored_fit("bayesnec_hurdle_log")
  }
  .mspaf_test_cache$hurdle
}

# bnec_joint() refits the two parts of a hurdle fit in one posterior and
# returns a bayesnecfit, which msPAF accepts as any other single fit.
joint_hurdle_fit <- function() {
  if (is.null(.mspaf_test_cache$joint_hurdle)) {
    .mspaf_test_cache$joint_hurdle <- stored_fit("bayesnec_joint_hurdle_gamma")
  }
  .mspaf_test_cache$joint_hurdle
}

# The stored .rda fixtures were saved by bayesnec 3.0.0, which is also the first
# version whose classes msPAF reads, so skip rather than error on an older one.
stored_fit <- function(name) {
  skip_if_not_installed("bayesnec", minimum_version = "3.0.0")
  skip_if_no_bayesnec()
  env <- new.env(parent = emptyenv())
  load(test_path("fixtures", paste0(name, ".rda")), envir = env)
  env[[name]]
}

# A minimal object that dispatches to the bnecfit methods without needing Stan.
# Only usable for tests that fail before any model is touched.
fake_bnecfit <- function() structure(list(), class = "bnecfit")

# toxval bootstraps drc and glm fits, and msPAF passes seed = 1 unless another
# seed is given, so results from these fixtures are reproducible.
skip_if_no_drc <- function() {
  skip_if_not_installed("drc")
}

drc_fit <- function() {
  if (is.null(.mspaf_test_cache$drc)) {
    .mspaf_test_cache$drc <- drc::drm(rootl ~ conc, data = drc::ryegrass, fct = drc::LL.4())
  }
  .mspaf_test_cache$drc
}

# A binomial glm of survival, which decreases with concentration.
glm_fit <- function() {
  if (is.null(.mspaf_test_cache$glm)) {
    d <- data.frame(conc = rep(c(0, 1, 2, 4, 8), each = 2), n = 20,
                    dead = c(1, 0, 2, 3, 5, 6, 11, 12, 18, 19))
    .mspaf_test_cache$glm <- stats::glm(cbind(n - dead, dead) ~ conc,
                                        family = stats::binomial, data = d)
  }
  .mspaf_test_cache$glm
}

# A decreasing-direction result in the shape toxval::effect_at() returns, for
# tests of hp_fun()'s handling of it without a model.
mock_effect <- function(x, estimate, conf.low, conf.high, excluded = 0) {
  tibble::tibble(metric = "effect_at", direction = "decreasing",
                 estimate = estimate, conf.low = conf.low, conf.high = conf.high,
                 x = x, excluded = excluded)
}
