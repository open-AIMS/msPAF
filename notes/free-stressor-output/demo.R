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

target_of <- function(d) as.numeric(as.character(d$proportion))

# crossing_points() is internal, and nothing in the returned data frame says
# which grid slice a row came from or how it was found. Count both by replacing
# it with a wrapper that records each call and then delegates, so the rows
# returned are the package's own.
run <- function(stressors, proportion, n_prop) {
  orig <- msPAF:::crossing_points
  env <- new.env(parent = asNamespace("msPAF"))
  env$orig <- orig
  env$calls <- list()
  wrapper <- function(k, cols, diff_error, free_col = NULL) {
    d <- k$diff_vals
    valid <- is.finite(d) & Reduce(`&`, lapply(k[, cols, drop = FALSE], is.finite))
    d[!valid] <- NA_real_
    if (!is.null(free_col)) {
      run_id <- 2 * cumsum(!valid) - !valid
      d <- d[order(run_id, k[[free_col]])]
    }
    hits <- which(d == 0)
    left <- seq_len(max(0L, length(d) - 1L))
    z <- which(sign(d[left]) * sign(d[left + 1L]) < 0)
    out <- orig(k, cols, diff_error, free_col)
    closest <- length(hits) == 0 && length(z) == 0 && nrow(out) > 0
    calls[[length(calls) + 1L]] <<- data.frame(
      rows = nrow(out), exact = length(hits), crossings = length(z),
      closest = as.integer(closest),
      closest_diff = if (closest) min(abs(d), na.rm = TRUE) else NA_real_
    )
    out
  }
  environment(wrapper) <- env
  assignInNamespace("crossing_points", wrapper, ns = "msPAF")
  on.exit(assignInNamespace("crossing_points", orig, ns = "msPAF"))

  d <- additive_hc(fits[stressors], proportion = proportion, n_prop = n_prop)
  calls <- do.call(rbind, env$calls)
  # Each target searches the same grid, one sweep per free stressor, so the
  # calls split into equal consecutive blocks in the order the targets were
  # passed. Stop if they do not, rather than report counts against the wrong
  # target.
  per_target <- length(stressors) * n_prop^(length(stressors) - 1)
  stopifnot(nrow(calls) == length(proportion) * per_target)
  calls$target <- rep(proportion, each = per_target)
  list(d = d, calls = calls, stressors = stressors)
}

# An axis point has at least one free stressor at concentration 0.
split_rows <- function(r, proportion) {
  d <- r$d
  interior <- rowSums(d[, r$stressors, drop = FALSE] > 0) == length(r$stressors)
  do.call(rbind, lapply(proportion, function(p) {
    k <- target_of(d) == p
    data.frame(target = p, rows = sum(k), interior = sum(k & interior),
               axis = sum(k & !interior))
  }))
}

# How each returned row was found, and how many slices returned one.
slice_counts <- function(r, proportion) {
  do.call(rbind, lapply(proportion, function(p) {
    k <- r$calls[r$calls$target == p, , drop = FALSE]
    data.frame(target = p, slices = nrow(k), returned = sum(k$rows > 0),
               crossings = sum(k$crossings), exact = sum(k$exact),
               closest = sum(k$closest),
               multi_row_slices = sum(k$rows > 1),
               worst_closest_pc = if (any(k$closest == 1L)) {
                 100 * max(k$closest_diff, na.rm = TRUE)
               } else {
                 NA_real_
               })
  }))
}

# A path visits each stressor's concentrations in one direction. Count the
# reversals in the step direction of each column within one target.
reversals <- function(r, proportion) {
  d <- r$d
  do.call(rbind, lapply(proportion, function(p) {
    k <- d[target_of(d) == p, , drop = FALSE]
    out <- vapply(r$stressors, function(cl) {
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
relative_error <- function(r) {
  d <- r$d
  props <- vapply(r$stressors, function(s) {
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

two <- run(c("boron", "cadmium"), targets, n_prop)
three <- run(c("boron", "cadmium", "chloride"), targets, n_prop)

cat("ssdtools", as.character(packageVersion("ssdtools")),
    "; ssddata", as.character(packageVersion("ssddata")),
    "; R", paste0(R.version$major, ".", R.version$minor), "\n\n")

report <- function(r, proportion) {
  cat(length(r$stressors), "free stressors, n_prop =", n_prop, "\n")
  print(split_rows(r, proportion), row.names = FALSE)
  print(slice_counts(r, proportion), row.names = FALSE)
  print(reversals(r, proportion), row.names = FALSE)
  cat("maximum relative error of the returned concentrations:",
      signif(relative_error(r), 2), "\n\n")
}

report(two, targets)
report(three, targets)
