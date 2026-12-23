# Measurements behind the draw-wise solve of #60. Run from the package root
# with the predev library first on the path:
#   R_LIBS="$LOCALAPPDATA/R/mspaf-predev-lib" Rscript notes/ca-joint-draws/measurements.R

suppressMessages(pkgload::load_all(".", quiet = TRUE))
suppressMessages(library(ssdtools))
set.seed(42)

fits <- list(boron = ssd_fit_dists(ssddata::ccme_boron),
             cadmium = ssd_fit_dists(ssddata::ccme_cadmium))

scen <- list(boron = c(0.5, 2, 10, 40, 150), cadmium = c(0.02, 0.1, 0.5, 2, 8))
est <- suppressWarnings(
  additive_hp(fits, fixed_conc = scen, expand = FALSE, model = "ca"))
cat("--- point estimates ---\n")
print(as.data.frame(est))

nboot <- 1000
full <- pnorm(seq(qnorm(1e-10), qnorm(1 - 1e-10), length.out = 200))
t0 <- Sys.time()
draws <- lapply(fits, function(f) hc_draws(f, full, nboot))
cat("\nhc_draws(200 proportions, nboot = 1000), two SSDs:",
    round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1), "s\n")
paired <- pair_draws(draws, nboot, stressor_groups(fits))
cat("paired dims:", paste(vapply(paired, function(m) paste(dim(m), collapse = "x"),
                                 character(1)), collapse = " "), "\n")

z_full <- qnorm(full)
root_z <- function(i){
  sums <- 0
  for (k in names(fits)) sums <- sums + scen[[k]][i] / paired[[k]]
  counts <- rowSums(sums >= 1)
  out <- rep(NA_real_, nrow(sums))
  out[counts == 0L] <- -Inf          # root below the smallest proportion searched
  out[counts == ncol(sums)] <- Inf   # root above the largest
  ins <- which(counts > 0L & counts < ncol(sums))
  l <- counts[ins]
  lg <- log(sums[cbind(ins, l)]); rg <- log(sums[cbind(ins, l + 1L)])
  w <- lg / (lg - rg); w[!is.finite(w)] <- 0
  out[ins] <- z_full[l] + (z_full[l + 1L] - z_full[l]) * w
  out
}

cat("\n--- spread of draw-wise roots, on the normal quantile (z) scale ---\n")
cat(sprintf("%-10s %9s %9s %9s %9s %9s %9s %9s\n",
            "scenario", "est_p", "z_est", "z_min", "z_2.5%", "z_97.5%", "z_max",
            "halfwidth"))
for (i in seq_along(scen$boron)) {
  rz <- root_z(i)
  z_est <- qnorm(est$additive_proportions[i])
  q <- stats::quantile(rz[is.finite(rz)], c(0.025, 0.975))
  cat(sprintf("%-10s %9.3g %9.3f %9.3f %9.3f %9.3f %9.3f %9.3f\n",
              paste0("s", i), est$additive_proportions[i], z_est,
              min(rz), q[1], q[2], max(rz),
              max(abs(range(rz[is.finite(rz)]) - z_est))))
  cat(sprintf("           draws below grid: %d   above grid: %d   lcl/ucl p: %.4g / %.4g\n",
              sum(rz == -Inf), sum(rz == Inf),
              pnorm(q[1]), pnorm(q[2])))
}

cat("\n--- how many draws a grid of half-width h around z_est would miss ---\n")
cat(sprintf("%-10s %8s %8s %8s %8s %8s\n", "scenario", "h=1", "h=2", "h=3", "h=4", "h=5"))
for (i in seq_along(scen$boron)) {
  rz <- root_z(i)
  z_est <- qnorm(est$additive_proportions[i])
  miss <- vapply(1:5, function(h) sum(abs(rz - z_est) > h), integer(1))
  cat(sprintf("%-10s %8d %8d %8d %8d %8d\n", paste0("s", i), miss[1], miss[2],
              miss[3], miss[4], miss[5]))
}

cat("\n--- grid spacing on the z scale ---\n")
cat("full range 1e-10 to 1-1e-10 over 200 points:",
    signif(diff(range(z_full)) / 199, 3), "z per step\n")
cat("half-width 4 around z_est over 200 points:", signif(8 / 199, 3), "z per step\n")

# --------------------------------------------------------------------------

suppressMessages(pkgload::load_all(".", quiet = TRUE))
suppressMessages(library(ssdtools))
set.seed(42)

fits <- list(boron = ssd_fit_dists(ssddata::ccme_boron),
             cadmium = ssd_fit_dists(ssddata::ccme_cadmium))
scen <- data.frame(boron = c(0.5, 2, 10, 40, 150),
                   cadmium = c(0.02, 0.1, 0.5, 2, 8))

exact <- suppressWarnings(ca_joint_proportion(scen, fits))
z_est <- qnorm(exact)
cat("uniroot estimates:", paste(signif(exact, 6), collapse = " "), "\n\n")

make_grid <- function(lo, hi, n) pnorm(seq(lo, hi, length.out = n))
cases <- list(
  "full range, 200 pts"        = make_grid(qnorm(1e-10), qnorm(1 - 1e-10), 200),
  "full range, 100 pts"        = make_grid(qnorm(1e-10), qnorm(1 - 1e-10), 100),
  "full range, 400 pts"        = make_grid(qnorm(1e-10), qnorm(1 - 1e-10), 400),
  "est span +/- 4 z, 200 pts"  = make_grid(min(z_est) - 4, max(z_est) + 4, 200),
  "est span +/- 2 z, 200 pts"  = make_grid(min(z_est) - 2, max(z_est) + 2, 200)
)

cat(sprintf("%-28s %10s %12s %12s\n", "grid", "z per step", "max rel err", "max abs err"))
for (nm in names(cases)) {
  g <- cases[[nm]]
  got <- suppressWarnings(ca_joint_proportion(scen, fits, grid = g))
  rel <- max(abs(got - exact) / exact)
  cat(sprintf("%-28s %10.4f %12.2e %12.2e\n", nm,
              diff(range(qnorm(g))) / (length(g) - 1), rel, max(abs(got - exact))))
}

cat("\n--- timing of one hc_draws() call by number of grid proportions (one SSD) ---\n")
for (n in c(50, 100, 200)) {
  g <- make_grid(qnorm(1e-10), qnorm(1 - 1e-10), n)
  t0 <- Sys.time()
  invisible(hc_draws(fits$boron, g, 1000))
  cat(sprintf("%4d proportions: %5.1f s\n", n,
              as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}

# --------------------------------------------------------------------------

suppressMessages(pkgload::load_all(".", quiet = TRUE))
suppressMessages({library(ssdtools); library(ggplot2); library(dplyr); library(tidyr)})
set.seed(42)
out_dir <- "notes/ca-joint-draws"

fits <- list(boron = ssd_fit_dists(ssddata::ccme_boron),
             cadmium = ssd_fit_dists(ssddata::ccme_cadmium))
conc <- c(boron = 150, cadmium = 8)   # the scenario whose estimate is 0.990

cache <- file.path(tempdir(), "ca_draws_cache.rds")
grid <- pnorm(seq(qnorm(1e-10), qnorm(1 - 1e-10), length.out = 200))
if (file.exists(cache)) {
  paired <- readRDS(cache)
} else {
  draws <- lapply(fits, function(f) hc_draws(f, grid, 1000))
  paired <- pair_draws(draws, 1000, stressor_groups(fits))
  saveRDS(paired, cache)
}

z <- qnorm(grid)
sums <- conc[["boron"]] / paired$boron + conc[["cadmium"]] / paired$cadmium
est <- suppressWarnings(ca_joint_proportion(as.data.frame(as.list(conc)), fits))
hc_est <- ca_hazard(fits, grid)
sums_est <- as.vector(conc[["boron"]] / hc_est[, "boron"] +
                      conc[["cadmium"]] / hc_est[, "cadmium"])

# Draw-wise roots, on the z scale; Inf where the sum never falls to 1.
counts <- rowSums(sums >= 1)
root_z <- rep(Inf, nrow(sums))
ins <- which(counts > 0L & counts < ncol(sums))
l <- counts[ins]
lg <- log(sums[cbind(ins, l)]); rg <- log(sums[cbind(ins, l + 1L)])
w <- lg / (lg - rg); w[!is.finite(w)] <- 0
root_z[ins] <- z[l] + (z[l + 1L] - z[l]) * w
n_out <- sum(!is.finite(root_z))
cat("draws whose root is above the largest proportion searched:", n_out,
    "of", length(root_z), "\n")

z_hi <- qnorm(1 - 1e-10)
keep <- which(z > 1)   # plot the upper tail, where the decision bites
show <- c(sample(setdiff(seq_len(nrow(sums)), which(!is.finite(root_z))), 80),
          which(!is.finite(root_z)))
curves <- data.frame(
  draw = rep(show, each = length(keep)),
  z = rep(z[keep], times = length(show)),
  sum = as.vector(t(sums[show, keep, drop = FALSE])),
  unbracketed = rep(!is.finite(root_z[show]), each = length(keep)))

p_breaks <- c(0.9, 0.99, 0.999, 1 - 1e-5, 1 - 1e-8)
axis_p <- scale_x_continuous(
  name = "Proportion affected",
  breaks = qnorm(p_breaks),
  labels = c("0.9", "0.99", "0.999", expression(1 - 10^-5), expression(1 - 10^-8)))

panel_a <- ggplot(curves, aes(z, sum, group = draw)) +
  geom_line(data = ~ dplyr::filter(.x, !unbracketed), colour = "grey70",
            linewidth = 0.25, alpha = 0.6) +
  geom_line(data = ~ dplyr::filter(.x, unbracketed), colour = "#b2182b",
            linewidth = 0.8) +
  geom_line(data = data.frame(z = z[keep], sum = sums_est[keep], draw = 0L),
            colour = "black", linewidth = 0.9) +
  geom_hline(yintercept = 1, linetype = "dashed") +
  geom_vline(xintercept = z_hi, linetype = "dotted") +
  annotate("text", x = z_hi, y = 12, label = "largest proportion searched",
           angle = 90, vjust = -0.5, hjust = 1, size = 2.9, colour = "grey30") +
  annotate("text", x = 1.1, y = 1.25, label = "one toxic unit",
           hjust = 0, size = 2.9) +
  scale_y_log10(name = "Toxic-unit sum") +
  axis_p +
  labs(title = "A. Where each draw crosses one toxic unit",
       subtitle = paste0("boron 150, cadmium 8; black is the point estimate, ",
                         n_out, " of ", length(root_z),
                         " draws (red) never cross")) +
  theme_bw(base_size = 9)

finite_roots <- root_z[is.finite(root_z)]
opt_bound <- stats::quantile(c(finite_roots, rep(z_hi, n_out)), 0.975, names = FALSE)
opt_drop  <- stats::quantile(finite_roots, 0.975, names = FALSE)
marks <- data.frame(
  z = c(opt_bound, opt_drop, qnorm(est)),
  what = c("Option A: unbracketed draw held at the bound",
           "Option B: unbracketed draw dropped as missing",
           "Point estimate"))

panel_b <- ggplot(data.frame(z = finite_roots), aes(z)) +
  stat_ecdf(geom = "step", colour = "grey30") +
  geom_vline(data = marks, aes(xintercept = z, colour = what, linetype = what),
             linewidth = 0.7) +
  geom_hline(yintercept = 0.975, linetype = "dashed", colour = "grey60") +
  scale_colour_manual(values = c("#2166ac", "#b2182b", "black"), name = NULL) +
  scale_linetype_manual(values = c("solid", "solid", "dashed"), name = NULL) +
  scale_y_continuous(name = "Cumulative share of draws") +
  axis_p +
  coord_cartesian(xlim = c(1, 5)) +
  labs(title = "B. The upper limit each option gives",
       subtitle = sprintf("upper limits %.6f and %.6f; the estimate is %.4f",
                          pnorm(opt_bound), pnorm(opt_drop), est)) +
  theme_bw(base_size = 9) +
  theme(legend.position = "bottom", legend.direction = "vertical",
        legend.key.size = unit(0.8, "lines"))

ggsave(file.path(out_dir, "grid-end-A.png"), panel_a, width = 6.5, height = 3.4, dpi = 150)
ggsave(file.path(out_dir, "grid-end-B.png"), panel_b, width = 6.5, height = 3.8, dpi = 150)
cat("upper limit, option A (hold at bound):", format(pnorm(opt_bound), digits = 12), "\n")
cat("upper limit, option B (drop as missing):", format(pnorm(opt_drop), digits = 12), "\n")
cat("point estimate:", format(est, digits = 8), "\n")
cat("lower limit (unaffected by the choice):",
    format(pnorm(stats::quantile(finite_roots, 0.025, names = FALSE)), digits = 8), "\n")
