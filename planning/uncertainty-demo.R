# Numbers quoted in uncertainty-human.md and uncertainty-claude.md (#16).
# Run from the package root with the predev library: ssdtools 2.7.0, ssddata,
# toxval predev 9f7ec3a, bayesnec 3.0.0.
suppressMessages({
  library(ssdtools)
  devtools::load_all(quiet = TRUE)
  library(testthat)
})
source("tests/testthat/helper-fits.R")
set.seed(16)

fits <- test_fits()
nboot <- 1000
conc <- c(boron = 2, cadmium = 0.5)

# 1. additive_hp(): joint proportion at fixed concentrations, two SSDs.
timing <- system.time({
  hp <- lapply(names(conc), function(k) {
    ssd_hp(fits[[k]], conc = conc[[k]], proportion = TRUE, ci = TRUE,
           nboot = nboot, samples = TRUE)
  })
})
names(hp) <- names(conc)
est <- vapply(hp, function(h) h$est, numeric(1))
lcl <- vapply(hp, function(h) h$lcl, numeric(1))
ucl <- vapply(hp, function(h) h$ucl, numeric(1))
cat("samples per SSD:", vapply(hp, function(h) length(unlist(h$samples)), integer(1)), " pboot:", vapply(hp, function(h) h$pboot, numeric(1)), "\n")
draws <- sapply(hp, function(h) unlist(h$samples)[seq_len(min(vapply(hp, function(h) length(unlist(h$samples)), integer(1))))])
joint_draws <- 1 - apply(1 - draws, 1, prod)
ia <- function(p) 1 - prod(1 - p)
cat("bootstrap time for both SSDs (s):", round(timing[["elapsed"]], 1), "\n")
cat("component est:", round(est, 4), " lcl:", round(lcl, 4), " ucl:", round(ucl, 4), "\n")
cat("joint est (IA of estimates):", round(ia(est), 4), "\n")
cat("joint interval from paired draws:", round(quantile(joint_draws, c(0.025, 0.975), names = FALSE), 4), "\n")
cat("IA applied to the bounds:", round(c(ia(lcl), ia(ucl)), 4), "\n")
cat("median of joint draws:", round(median(joint_draws), 4), "\n")

# 2. additive_hc() with one free stressor: boron free, cadmium fixed at a
# concentration that affects about 4% of species alone, target 0.1. The
# per-draw proportion boron must contribute is closed form; boron's
# concentration per draw is read from its own bootstrap HC curve, whose samples
# are aligned across proportions.
target <- 0.1
cad_conc <- signif(ssd_hc(fits$cadmium, proportion = 0.04)$est, 2)
cad <- ssd_hp(fits$cadmium, conc = cad_conc, proportion = TRUE, ci = TRUE,
              nboot = nboot, samples = TRUE)
p_cad <- unlist(cad$samples)
grid <- seq(0.0005, 0.5, length.out = 500)
hc <- ssd_hc(fits$boron, proportion = grid, ci = TRUE, nboot = nboot, samples = TRUE)
curves <- do.call(cbind, lapply(hc$samples, unlist))   # draws x length(grid)
n <- min(nrow(curves), length(p_cad))
p_free <- 1 - (1 - target) / (1 - p_cad[seq_len(n)])
boron_draws <- vapply(seq_len(n), function(j) {
  if (p_free[j] <= 0) return(0)
  stats::approx(grid, curves[j, ], xout = p_free[j])$y
}, numeric(1))
point <- additive_hc(fits, proportion = target, n_prop = 100,
                     fixed_conc = list(cadmium = cad_conc))
cat("cadmium fixed at", cad_conc, "; its proportion: est", round(cad$est, 4),
    "interval", round(c(cad$lcl, cad$ucl), 4), "\n")
cat("paired draws:", n, "; share where cadmium alone reaches the target:", mean(p_free <= 0), "\n")
cat("additive_hc point estimate, boron:", round(point$boron, 3), "\n")
cat("boron interval from paired draws:",
    round(quantile(boron_draws, c(0.025, 0.975), names = FALSE), 3), "\n")
p_point <- 1 - (1 - target) / (1 - cad$est)
cat("boron HC interval at the point-estimate share", round(p_point, 4),
    "(cadmium uncertainty ignored):",
    round(unlist(ssd_hc(fits$boron, proportion = p_point, ci = TRUE,
                        nboot = nboot)[c("lcl", "ucl")]), 3), "\n")
