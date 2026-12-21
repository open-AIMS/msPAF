# Reproduces every number in explainer.md: what additive_hc() returns for two
# and for three free stressors, and how the counts vary with the target.
#
# Run with the predev dependency library first on the library path, as
# CLAUDE.md section 3 describes. The three fits are SSDs, so toxval is not
# exercised here.

library(msPAF)

set.seed(1)

fits <- list(
  boron = ssdtools::ssd_fit_dists(ssddata::ccme_boron),
  cadmium = ssdtools::ssd_fit_dists(ssddata::ccme_cadmium),
  chloride = ssdtools::ssd_fit_dists(ssddata::ccme_chloride)
)

targets <- c(0.01, 0.05, 0.1, 0.2)
n_prop <- 30

two <- additive_hc(fits[c("boron", "cadmium")], proportion = targets, n_prop = n_prop)
three <- additive_hc(fits, proportion = targets, n_prop = n_prop)

target_of <- function(d) as.numeric(as.character(d$proportion))

# An axis point has at least one free stressor at concentration 0.
split_rows <- function(d, stressors) {
  interior <- rowSums(d[, stressors, drop = FALSE] > 0) == length(stressors)
  data.frame(
    target = sort(unique(target_of(d))),
    rows = as.integer(table(d$proportion)),
    interior = as.integer(table(factor(d$proportion[interior],
                                       levels = levels(d$proportion)))),
    axis = as.integer(table(factor(d$proportion[!interior],
                                   levels = levels(d$proportion))))
  )
}

# A path visits each stressor's concentrations in one direction. Count the
# reversals in the step direction of each column within one target.
reversals <- function(d, stressors) {
  do.call(rbind, lapply(sort(unique(target_of(d))), function(p) {
    k <- d[target_of(d) == p, , drop = FALSE]
    out <- vapply(stressors, function(cl) {
      s <- sign(diff(k[[cl]]))
      s <- s[s != 0]
      if (length(s) < 2) return(0L)
      sum(s[-1] != s[-length(s)])
    }, integer(1))
    data.frame(target = p, as.list(out))
  }))
}

# Recompute Independent Action from ssd_hp(proportion = TRUE), so the accuracy
# of the returned concentrations is checked without hp_fun().
relative_error <- function(d, stressors) {
  props <- vapply(stressors, function(s) {
    conc <- d[[s]]
    out <- rep(0, length(conc))
    pos <- conc > 0
    if (any(pos)) {
      out[pos] <- ssdtools::ssd_hp(fits[[s]], conc = conc[pos],
                                   proportion = TRUE)$est
    }
    out
  }, numeric(nrow(d)))
  joint <- 1 - apply(1 - props, 1, prod)
  max(abs(joint - target_of(d)) / target_of(d))
}

two_names <- c("boron", "cadmium")
three_names <- c("boron", "cadmium", "chloride")

cat("ssdtools", as.character(packageVersion("ssdtools")),
    "; ssddata", as.character(packageVersion("ssddata")),
    "; R", paste0(R.version$major, ".", R.version$minor), "\n\n")

cat("two free stressors, n_prop =", n_prop, "\n")
print(split_rows(two, two_names), row.names = FALSE)
print(reversals(two, two_names), row.names = FALSE)
cat("slices searched:", 2 * n_prop, "\n")
cat("maximum relative error of the returned concentrations:",
    signif(relative_error(two, two_names), 2), "\n\n")

cat("three free stressors, n_prop =", n_prop, "\n")
print(split_rows(three, three_names), row.names = FALSE)
print(reversals(three, three_names), row.names = FALSE)
cat("slices searched:", 3 * n_prop^2, "\n")
cat("maximum relative error of the returned concentrations:",
    signif(relative_error(three, three_names), 2), "\n")
