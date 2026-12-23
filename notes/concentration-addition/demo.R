# Numbers in explainer.md. Run from the repository root with the predev library
# first on the library path.
#
#   R_LIBS="<mspaf-predev-lib>" Rscript notes/concentration-addition/demo.R
#
# ssdtools 2.7.0, ssddata 2.0.0.9000, toxval 2.0.0.9000, R 4.5.1.

suppressMessages(pkgload::load_all(".", quiet = TRUE))
set.seed(1)

# Three photosystem II inhibiting herbicides, which share a mode of action, so
# concentration addition is the model that applies to them. Concentrations are
# micrograms per litre.
fits <- list(
  diuron = ssdtools::ssd_fit_dists(ssddata::anzg_diuron_fresh, left = "Conc"),
  ametryn = ssdtools::ssd_fit_dists(ssddata::anzg_ametryn_fresh, left = "Conc"),
  simazine = ssdtools::ssd_fit_dists(ssddata::anzg_simazine_fresh, left = "Conc")
)

report <- function(label, value) {
  cat("\n== ", label, " ==\n", sep = "")
  print(value)
}

# 1. Hazard concentrations of each herbicide on its own ----------------------
targets <- c(0.01, 0.05, 0.1, 0.2)
single <- vapply(fits, function(fit) {
  ssdtools::ssd_hc(fit, proportion = targets)$est
}, numeric(length(targets)))
rownames(single) <- targets
report("single-stressor hazard concentrations (ug/L)", signif(single, 4))

# 2. The two co-dependence curves for diuron and ametryn ---------------------
pair <- fits[c("diuron", "ametryn")]
ia_curve <- additive_hc(pair, proportion = 0.05, n_prop = 200)
ca_curve <- additive_hc(pair, proportion = 0.05, n_prop = 11, model = "ca")
report("rows returned at a target of 0.05", c(ia = nrow(ia_curve), ca = nrow(ca_curve)))
report("concentration addition curve (ug/L)", as.data.frame(signif(
  ca_curve[c("diuron", "ametryn")], 4)))

# The toxic units sum to 1 at every point concentration addition returns.
hc_05 <- vapply(pair, function(fit) ssdtools::ssd_hc(fit, proportion = 0.05)$est,
                numeric(1))
toxic_units <- as.matrix(ca_curve[names(pair)]) %*% (1 / hc_05)
report("largest departure of the toxic-unit sum from 1",
       max(abs(toxic_units - 1)))

# Independent Action needs more ametryn at the same diuron concentration,
# because a stressor taking a share of the toxic units removes more of the
# target than its own proportion affected.
common <- seq(0, min(max(ia_curve$diuron), max(ca_curve$diuron)), length.out = 6)
comparison <- data.frame(
  diuron = common,
  ia = stats::approx(ia_curve$diuron, ia_curve$ametryn, xout = common)$y,
  ca = stats::approx(ca_curve$diuron, ca_curve$ametryn, xout = common)$y
)
comparison$ratio <- comparison$ca / comparison$ia
report("ametryn needed at the same diuron concentration (ug/L)",
       signif(comparison, 4))

# 3. The joint proportion affected at the same concentrations ----------------
grid <- additive_predict(pair, proportion = c(0.01, 0.05, 0.2, 0.5))
grid_ca <- additive_predict(pair, proportion = c(0.01, 0.05, 0.2, 0.5), model = "ca")
surface <- data.frame(
  diuron = signif(grid$diuron, 4), ametryn = signif(grid$ametryn, 4),
  ia = signif(grid$additive_proportions, 4),
  ca = signif(grid_ca$additive_proportions, 4)
)
surface$difference <- signif(surface$ca - surface$ia, 3)
report("joint proportion affected at the same concentrations", surface)
report("rows where concentration addition gives the larger joint proportion",
       c(larger = sum(surface$ca > surface$ia), of = nrow(surface)))

# 4. Accuracy of the interpolated root in additive_predict() -----------------
exact <- ca_joint_proportion(grid_ca[names(pair)], pair)
report("largest relative departure of the interpolated root from uniroot",
       max(abs(grid_ca$additive_proportions - exact) / exact))

# 5. Which model gives the larger joint proportion, and why ------------------
# For two identical lognormal distributions with each stressor at its own HC50,
# Independent Action gives 0.75 whatever the spread. Concentration addition
# gives pnorm(log(2) / sigma), which crosses 0.75 at sigma = 1.028.
sigma <- c(0.5, 1, 1.028, 2)
report("two identical lognormals, each stressor at its own HC50", data.frame(
  sigma = sigma, ia = 0.75, ca = signif(stats::pnorm(log(2) / sigma), 4)
))
spread <- vapply(fits, function(fit) {
  hc <- ssdtools::ssd_hc(fit, proportion = c(0.05, 0.5))$est
  log(hc[2L] / hc[1L]) / stats::qnorm(0.95)
}, numeric(1))
report("log-scale spread of each fit, from its own HC5 and HC50",
       signif(spread, 3))

# 6. Contributions under the two models --------------------------------------
scenario <- list(diuron = 0.2, ametryn = 0.5)
report("relative contribution (per cent)", data.frame(
  stressor = names(pair),
  ia = signif(additive_contribution(pair, fixed_conc = scenario)$relative_contribution, 4),
  ca = signif(additive_contribution(pair, fixed_conc = scenario,
                                    model = "ca")$relative_contribution, 4)
))

# 7. All three herbicides ----------------------------------------------------
three <- additive_hc(fits, proportion = 0.05, n_prop = 5, model = "ca")
hc_three <- vapply(fits, function(fit) ssdtools::ssd_hc(fit, proportion = 0.05)$est,
                   numeric(1))
report("points on the plane for three free stressors (ug/L)",
       as.data.frame(signif(three[names(fits)], 4)))
report("largest departure of the toxic-unit sum from 1 for three stressors",
       max(abs(as.matrix(three[names(fits)]) %*% (1 / hc_three) - 1)))

# 8. Timing of additive_predict() on the default grid -------------------------
report("seconds to cross the default proportion grid for two stressors", c(
  ia = system.time(additive_predict(pair))[["elapsed"]],
  ca = system.time(additive_predict(pair, model = "ca"))[["elapsed"]]
))
