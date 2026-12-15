# Fit the continuous bnecfit test fixtures from the simulated data for species A
# exposed to contaminants A and B, in tests/testthat/fixtures/species_a_continuous.csv.
#
# Needs bayesnec >= 3.0.0 and a working CmdStan. Run from the package root.
# Each fit takes a few minutes.

library(bayesnec)
options(brms.backend = "cmdstanr")

set.seed(18)
fixtures <- file.path("tests", "testthat", "fixtures")
cont <- read.csv(file.path(fixtures, "species_a_continuous.csv"))
# bnec() refuses integer concentrations.
cont$conc <- as.numeric(cont$conc)
# Declare responses at or below zero left-censored at zero under a gaussian
# family, as in the bayesnec article on negative growth rates. A Gamma or Beta
# family would move the zeros and bias the estimates.
cont$cens <- ifelse(cont$response <= 0, "left", "none")
cont$response <- pmax(cont$response, 0)

# Each contaminant is fitted with the one equation that took at least 0.97 of the
# weight when nec4param and ecx4param were fitted together.
fit_continuous <- function(k, model, warmup = 2000){
  bnec(response | cens(cens) ~ crf(conc, model = model),
       data = cont[cont$contaminant == k, c("conc", "response", "cens")],
       family = gaussian(link = "identity"),
       chains = 4, iter = warmup + 500, warmup = warmup, seed = 18,
       control = list(adapt_delta = 0.99))
}
# Contaminant A needs a longer warmup for an Rhat below 1.01.
contaminant_a <- fit_continuous("A", "nec4param", warmup = 2500)
contaminant_b <- fit_continuous("B", "ecx4param")

saveRDS(contaminant_a, file.path(fixtures, "species_a_contaminant_a_nec4param.rds"), compress = "xz")
saveRDS(contaminant_b, file.path(fixtures, "species_a_contaminant_b_ecx4param.rds"), compress = "xz")

# Check convergence before committing new fixtures.
diagnose <- function(fit){
  d <- posterior::summarise_draws(fit, "rhat", "ess_bulk")
  np <- brms::nuts_params(fit)
  c(max_rhat = max(d$rhat, na.rm = TRUE), min_ess_bulk = min(d$ess_bulk, na.rm = TRUE),
    divergent = sum(np$Value[np$Parameter == "divergent__"]))
}
print(rbind(
  a_nec4param = diagnose(contaminant_a$fit),
  b_ecx4param = diagnose(contaminant_b$fit)
))
