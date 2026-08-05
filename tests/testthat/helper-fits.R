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

# A minimal object that dispatches to the bnecfit methods without needing Stan.
# Only usable for tests that fail before any model is touched.
fake_bnecfit <- function() structure(list(), class = "bnecfit")

# hp_fun.fitdists() calls ssd_hp() without proportion = TRUE, which ssdtools
# deprecated in 2.3.1. That warning is asserted once, explicitly, in
# test-hp_fun.R so the root cause is documented; everywhere else it is muffled
# to keep test output readable. Once the call is fixed these wrappers become
# harmless no-ops and the explicit assertion fails, flagging the tests for
# review.
suppress_hp_deprecation <- function(expr) suppressWarnings(expr)
