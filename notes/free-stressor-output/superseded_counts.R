# Reproduces the row counts recorded on issue #14 and attributes them: 1029 rows
# at a target of 0.05 against 357 at 0.10 for three CCME SSDs, and 42 against 30
# for two. It also counts the grid slices in which the joint effect crossed the
# target, which is what shows that the swing came from the diff_error filter and
# not from the number of crossings found.
#
# The function that produced those counts was replaced in PR #29, so it is
# written out of git history rather than copied here. Run this script from
# inside the repository. It calls modelbased::zero_crossings() through that old
# code, which is a dependency msPAF no longer has: install modelbased to run it.
#
# Run with the predev dependency library first on the library path, as
# CLAUDE.md section 3 describes.

library(msPAF)
suppressMessages(library(dplyr))

stopifnot(requireNamespace("modelbased", quietly = TRUE))
zero_crossings <- modelbased::zero_crossings

set.seed(1)

fits <- list(
  boron = ssdtools::ssd_fit_dists(ssddata::ccme_boron),
  cadmium = ssdtools::ssd_fit_dists(ssddata::ccme_cadmium),
  chloride = ssdtools::ssd_fit_dists(ssddata::ccme_chloride)
)

targets <- c(0.05, 0.1)
resolution <- 30

old_file <- file.path(tempdir(), "additive_hc_dba3b54.R")
stopifnot(system2("git", c("show", "dba3b54:R/additive_hc.R"), stdout = old_file) == 0)
# Defines additive_hc() in the global environment, masking the package's own for
# the rest of this script.
source(old_file)

# The grid and group loop of the same code, counting what each group did rather
# than returning its rows. `one_crossing` is the groups that reached the
# weighted mean, and `kept` is those whose point the diff_error filter then
# accepted.
attribute <- function(x, p, resolution, diff_error = 1) {
  names_all <- names(x)
  cols <- c(names_all, "additive_proportions")
  pred_vals <- lapply(setNames(nm = names_all), function(y) {
    predict_fun(x[[y]], proportion = seq(0.0001, p * 1.1, length = resolution))
  })
  prop_vals <- expand.grid(lapply(pred_vals, function(y) y$proportion))
  hc_vals <- expand.grid(lapply(pred_vals, function(y) y$est))
  additive_proportions <- 1 - apply(1 - prop_vals, MARGIN = 1, prod)
  tt <- cbind(hc_vals, additive_proportions) |>
    mutate(diff_vals = (additive_proportions - p) / p) |>
    arrange(across(everything()))

  out <- lapply(names_all, function(l) {
    tt_l <- tt
    if (is.null(dim(tt[, setdiff(names_all, l)]))) {
      tt_l$fact_x <- as.factor(tt[, setdiff(names_all, l)])
    } else {
      tt_l$fact_x <- as.factor(do.call("paste", tt[, setdiff(names_all, l)]))
    }
    groups <- tt_l |> group_split(fact_x)
    one <- 0L
    kept <- 0L
    for (k in groups) {
      z <- which(c(diff(sign(k$diff_vals)), 0) != 0)
      if (length(z) == 1) {
        one <- one + 1L
        pair <- k[c(z, z + 1), ]
        zc <- zero_crossings(pair$diff_vals) / 2
        point <- apply(pair[, cols], MARGIN = 2, FUN = weighted.mean,
                       w = c(zc, zc + 1))
        if (abs(point["additive_proportions"] - p) / p < diff_error / 100) {
          kept <- kept + 1L
        }
      }
    }
    data.frame(free = l, groups = length(groups), one_crossing = one, kept = kept)
  })
  cbind(target = p, do.call(rbind, out))
}

report <- function(stressors) {
  d <- additive_hc(fits[stressors], proportion = targets, resolution = resolution)
  cat(length(stressors), "stressors, resolution =", resolution, "\n")
  print(table(d$proportion))
  print(do.call(rbind, lapply(targets, function(p) {
    attribute(fits[stressors], p, resolution)
  })), row.names = FALSE)
  cat("\n")
}

cat("code of commit dba3b54; ssdtools", as.character(packageVersion("ssdtools")),
    "; ssddata", as.character(packageVersion("ssddata")),
    "; R", paste0(R.version$major, ".", R.version$minor), "\n\n")

report(c("boron", "cadmium"))
report(c("boron", "cadmium", "chloride"))
