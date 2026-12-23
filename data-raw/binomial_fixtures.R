# Fit the binomial bnecfit test fixtures from the simulated survival data for
# species B exposed to contaminants A and B, in
# tests/testthat/fixtures/species_b_binomial.csv.
#
# Needs bayesnec >= 3.0.0 and a working CmdStan. Run from the package root.
# Each fit takes a few minutes. The fixtures are kept small (4 chains, 2,000
# post-warmup draws in all), so their summaries are coarser than a full fit's.

library(bayesnec)
options(brms.backend = "cmdstanr")

set.seed(18)
fixtures <- file.path("tests", "testthat", "fixtures")
bin <- read.csv(file.path(fixtures, "species_b_binomial.csv"))
# bnec() refuses integer concentrations.
bin$conc <- as.numeric(bin$conc)

fit_binomial <- function(k, models){
  bnec(response | trials(total) ~ crf(conc, model = models),
       data = bin[bin$contaminant == k, c("conc", "response", "total")],
       chains = 4, iter = 2500, warmup = 2000, seed = 18,
       control = list(adapt_delta = 0.99))
}

# Only three concentrations (130, 170 and 250) describe the decline for
# contaminant A, so nec4param has two modes for its threshold and does not converge.
# Only ecx4param is fitted, which gives a single-model bayesnecfit.
contaminant_a <- fit_binomial("A", "ecx4param")
contaminant_b <- fit_binomial("B", c("nec4param", "ecx4param"))

saveRDS(contaminant_a, file.path(fixtures, "species_b_contaminant_a_ecx4param.rds"), compress = "xz")
saveRDS(contaminant_b, file.path(fixtures, "species_b_contaminant_b_manec.rds"), compress = "xz")

# Check convergence before committing new fixtures.
diagnose <- function(fit){
  d <- posterior::summarise_draws(fit, "rhat", "ess_bulk")
  np <- brms::nuts_params(fit)
  c(max_rhat = max(d$rhat, na.rm = TRUE), min_ess_bulk = min(d$ess_bulk, na.rm = TRUE),
    divergent = sum(np$Value[np$Parameter == "divergent__"]))
}
print(rbind(
  a_ecx4param = diagnose(contaminant_a$fit),
  b_nec4param = diagnose(pull_out(contaminant_b, model = "nec4param")$fit),
  b_ecx4param = diagnose(pull_out(contaminant_b, model = "ecx4param")$fit)
))
print(contaminant_b$mod_stats[, c("model", "wi")])
