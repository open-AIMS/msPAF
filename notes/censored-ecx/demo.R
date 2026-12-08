# Reproduces the numbers in explainer.html (PR #30, toxval 2.0.0 censored ECx).
# Run from the msPAF root on the feature/toxval2-censored-ecx branch, with
# MSPAF_PREDEV_LIB set to the library holding the predev toxval and bayesnec.
.libPaths(c(Sys.getenv("MSPAF_PREDEV_LIB"), .libPaths()))
suppressMessages(devtools::load_all(quiet = TRUE))
set.seed(1)
ex <- bayesnec::manec_example
nec <- suppressMessages(bayesnec::pull_out(ex, model = "nec4param", resolution = 10))
ecx <- suppressMessages(bayesnec::pull_out(ex, model = "ecx4param", resolution = 10))
xr <- range(ex$mod_fits[[1]]$fit$data$x)
cat("data range", xr, "\n")
out_dir <- file.path(tempdir(), "")

p <- seq(0.05, 0.6, by = 0.05)
full <- hc_fun(nec, proportion = p)
cut <- withCallingHandlers(hc_fun(nec, proportion = p, x_range = c(xr[1], 1.6)),
  warning = function(w) { cat("WARN:", conditionMessage(w), "\n"); invokeRestart("muffleWarning") })
print(cbind(full = full[, c("proportion", "est", "lcl", "ucl", "censored")], cut = cut[, c("est", "lcl", "ucl", "censored")]))
cat("hp_fun at 1.6:\n"); print(hp_fun(nec, conc = 1.6))
write.csv(full, paste0(out_dir, "hc_full.csv"), row.names = FALSE)
write.csv(cut, paste0(out_dir, "hc_cut.csv"), row.names = FALSE)

x <- list(nec = nec, ecx = ecx)
cap <- function(expr) withCallingHandlers(expr, warning = function(w) {
  cat("WARN:", conditionMessage(w), "\n"); invokeRestart("muffleWarning") })
a_full <- cap(additive_hc(x, proportion = 0.3, resolution = 30))
a_cut <- cap(additive_hc(x, proportion = 0.3, resolution = 30, x_range = c(xr[1], 1.6)))
cat("rows full", nrow(a_full), "rows cut", nrow(a_cut), "\n")
cat("nec range full", range(a_full$nec), " cut", range(a_cut$nec), "\n")
cat("ecx range full", range(a_full$ecx), " cut", range(a_cut$ecx), "\n")
write.csv(a_full, paste0(out_dir, "a_full.csv"), row.names = FALSE)
write.csv(a_cut, paste0(out_dir, "a_cut.csv"), row.names = FALSE)

cat("\n-- fixed_conc nec = 1.55, x_range to 1.6 --\n")
f1 <- cap(additive_hc(x, proportion = 0.5, resolution = 30, fixed_conc = list(nec = 1.55),
  x_range = c(xr[1], 1.6)))
print(f1)
cat("\n-- additive_predict --\n")
ap <- cap(additive_predict(x, proportion = c(0.1, 0.3, 0.5), x_range = c(xr[1], 1.6)))
print(ap)

# ---- Truncation at a target of 0.4 and the fixed_conc round trip ----
print(hc_fun(ecx, proportion = c(0.3, 0.35, 0.4, 0.45), x_range = c(xr[1], 1.6))[, c("proportion","est","censored")])
a_full <- cap(additive_hc(x, proportion = 0.4, resolution = 40))
a_cut <- cap(additive_hc(x, proportion = 0.4, resolution = 40, x_range = c(xr[1], 1.6)))
cat("rows full", nrow(a_full), "rows cut", nrow(a_cut), "\n")
cat("nec range full", range(a_full$nec), " cut", range(a_cut$nec), "\n")
cat("ecx range full", range(a_full$ecx), " cut", range(a_cut$ecx), "\n")
write.csv(a_full, paste0(out_dir, "a_full.csv"), row.names = FALSE)
write.csv(a_cut, paste0(out_dir, "a_cut.csv"), row.names = FALSE)
cat("\n-- fixed_conc nec = 1.62, x_range to 1.6 --\n")
print(cap(additive_hc(x, proportion = 0.5, resolution = 30, fixed_conc = list(nec = 1.62), x_range = c(xr[1], 1.6))))
cat("\n-- fixed_conc nec = 3.4 (above data max), default range --\n")
print(cap(additive_hc(x, proportion = 0.5, resolution = 30, fixed_conc = list(nec = 3.4))))
