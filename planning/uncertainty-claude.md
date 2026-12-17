# Specification for uncertainty in the additive functions

The implementation specification for #16, for a Claude Code session. The collaborator
document is `uncertainty-human.md`; every decision here also appears there, and the two
are edited together. Numbers come from `planning/uncertainty-demo.R` (Windows, R 4.5.1,
ssdtools 2.7.0, toxval 2.0.0 `predev` `9f7ec3a`, bayesnec 3.0.0, seed 16).

The work is in three phases in one pull request to `predev`. Phase 1 adds the
internal draw functions and intervals in `additive_hp()`, and makes
`additive_contribution()` refuse `ci`; phase 2 adds concentration intervals in
`additive_predict()`; phase 3 adds intervals in `additive_hc()` with one free stressor.

The maintainer approved all three recommendations on #16 on 2026-12-17.

| Decision | Recommendation | Affects |
|---|---|---|
| Fits for different stressors are treated as independent; draws are paired at random | yes | all phases |
| `additive_predict()` reports intervals on concentrations only | yes | phase 2 |
| `additive_hc()` gives intervals only with exactly one free stressor; otherwise error | yes | phase 3 |

---

## Facts established before planning

### ssdtools

- `ssd_hc(x, proportion, ci = TRUE, nboot, level, samples = TRUE)` and
  `ssd_hp(x, conc, proportion = TRUE, ci = TRUE, nboot, level, samples = TRUE)` return a
  list column `samples`, one numeric vector per row. `predict.fitdists()` takes `ci`,
  `nboot` and `level` but has no `samples` argument.
- Within one call, samples are aligned across rows: on boron (200 bootstraps), every
  sample was monotone across proportions 0.05, 0.1, 0.2 and across concentrations 1, 3, 10.
- Across `ssd_hc()` and `ssd_hp()` with the same seed, sample `j` comes from the same
  bootstrap fit: `ssd_hp()` at the `j`-th `ssd_hc(proportion = 0.1)` sample returned exactly
  0.1 for `j = 1..5`. Phase 3 does not rely on this, but it is the fallback if a
  design needs both directions from one stressor.
- Samples are grouped by distribution, in proportion to the model-averaging weights. For
  boron with 1,000 bootstraps: 357 gamma, 13 lgumbel, 66 llogis, 177 lnorm, 30
  lnorm_lnorm, 357 weibull, with weights 0.357, 0.013, 0.066, 0.177, 0.030, 0.357. Any
  truncation must therefore be of a random subset, never the first rows.
- A bootstrap fit can fail: cadmium gave 997 samples from `nboot = 1000` (`pboot` 0.997).
  ssdtools errors when `pboot < min_pboot` (default 0.8). Different stressors therefore
  return different numbers of draws.
- Time: 1,000 bootstraps of boron and of cadmium (`ssd_hp()`, one concentration each) took
  12–14 s in total; 200 bootstraps of boron at three proportions took 1.9 s. Additional
  proportions or concentrations in the same call add little.
- ssdtools uses R's random number generator; it has no `seed` argument.

### toxval

- `ecx(..., draws = TRUE)` and `effect_at(..., draws = TRUE)` add a list column `draws`,
  each a tibble with columns `.draw` (integer) and `value.draw`. Use rows with
  `direction == "decreasing"`.
- `.draw` is identical across the rows of one call, and across `ecx()` and `effect_at()`
  for the same fit: `effect_at()` draw `j` at `ecx()` draw `j`'s concentration returned
  0.1 (range 0.1–0.1) for `manec_example`'s `ecx4param` and `nec4param`, and 0.0999–0.1 for
  the `drc` ryegrass fit with `seed = 1`.
- A `bayesnec` single model has 2,400 draws under bayesnec 3.0.0; the `drc` fit gave 1,000
  replicates (toxval's default `n_boot`).
- A censored ECx draw is `Inf`. `effect_at()` gives `NA` for a draw below the control
  concentration or above the evaluated range ("excluded"); msPAF's `hp_toxval()` sets the
  summary to 0 below the control and warns above the range. Effects can be negative
  (hormesis) or above 1; msPAF bounds the summaries to [0, 1] (#6).
- `glm` fits need `x_var`; msPAF supplies it through `fitted_x_var()`.

### msPAF on predev

- `hc_toxval()` already calls `ecx(draws = TRUE)` and summarises by `prob_vals`; it
  discards the draws after use.
- `hp_toxval()` calls `effect_at()` without draws.
- `additive_hp_values()` (serving `additive_hp()` and `additive_contribution()`) computes
  `prop_vals` and `hc_vals` with `expand.grid()` or `list2DF()` from `fixed_values()`.
- `additive_predict()` computes `additive_proportions` from the supplied proportions only.
- `additive_hc()` builds a grid of `n_prop` proportions per free stressor; with one free
  stressor, `axis_points()` is not called (`length(names_free) > 1` only).
- `check_one_level()` refuses lists that mix SSDs and concentration-response fits, so a
  list is either all `fitdists` or all toxval classes. A toxval list can mix `bnecfit`
  posterior draws with `drc`/`glm` bootstrap replicates.

### Prototype results

Boron at 2 mg/L and cadmium at 0.5 µg/L, `nboot = 1000`:

| Quantity | Value |
|---|---|
| Component estimates (boron, cadmium) | 0.0830, 0.1695 |
| Component intervals | 0.0177–0.1747, 0.0672–0.2660 |
| Joint estimate from component estimates | 0.2384 |
| Joint interval from paired draws | 0.1193–0.3514 |
| Equation applied to the limits | 0.0837–0.3943 |
| Median of the joint draws | 0.2297 |

`additive_hc()`, target 0.1, cadmium fixed at 0.12 µg/L (`ssd_hc(cadmium, 0.04)` rounded),
boron free:

| Quantity | Value |
|---|---|
| Cadmium proportion: estimate, interval | 0.0384, 0.0049–0.1001 |
| Paired draws | 999 |
| Share of draws where cadmium alone gives at least the target | 0.027 |
| Boron point estimate (`additive_hc()`, `n_prop = 100`) | 1.576 |
| Boron interval from paired draws | 0–4.207 |
| Boron interval at the point-estimate share 0.0641, cadmium uncertainty ignored | 0.514–4.117 |

---

## Principles

1. Combine at the level of draws. Never apply Independent Action to `lcl` and `ucl`
   columns.
2. The point estimate is unchanged by `ci`: `additive_proportions` and every concentration
   column are computed exactly as now. Only new `*_lcl` and `*_ucl` columns are added.
3. With `ci = FALSE` (the default), output is identical to the current output: same
   columns, same values, same attributes. No stored test value may change.
4. Posterior methods return draws in posterior order without subsampling. Permute once
   per independently fitted object and truncate to the
   smallest count. Keep matching within an object. Never keep matching across separate
   objects, even for bootstrap fits that use the same default seed. Levels of a
   joint fit share one permutation. Each separately fitted group has its own.
5. Limits are quantiles of the paired results at `(1 - level) / 2` and `(1 + level) / 2`,
   `type = 7`, unless an `Inf` is present, in which case `type = 1` (as `hc_toxval()` does,
   so that a limit among censored draws is `Inf`, not an interpolation towards it).

---

## Interface

### New arguments

Added after `...` in `additive_hp()`, `additive_predict()` and `additive_hc()`, so they
must be named and can never be absorbed by `...`:

```r
additive_hp(x, fixed_conc = NA, expand = TRUE, ..., fixed_prop = NA, xform = identity,
            ci = FALSE, level = 0.95, nboot = 1000)
additive_predict(x, proportion = 1:99/100, ..., xform = identity,
                 ci = FALSE, level = 0.95, nboot = 1000)
additive_hc(x, proportion = c(0.01, 0.05, 0.1, 0.2), n_prop = 100, diff_error = 1,
            fixed_prop = NA, fixed_conc = NA, ..., xform = identity,
            ci = FALSE, level = 0.95, nboot = 1000)
```

Document them once in `R/params.R` (`@param ci`, `@param level`, `@param nboot`), including
the independence assumption and the shared-control example from the human document.

Validation (in each function, before any fitting):

- `ci` is `TRUE` or `FALSE` (length 1, not `NA`).
- `level` is a single number strictly between 0 and 1.
- `nboot` is a single whole number, at least 10. (ssdtools accepts fewer, but quantiles at
  2.5% need at least 40 for a stable limit; warn below 100 rather than refuse.)
- `prob_vals` in `...` together with `ci = TRUE` is an error: the limits come from `level`.
- `ci`, `level` or `nboot` passed to `additive_contribution()` (they would reach `hp_fun()`
  through `...`) is an error: "additive_contribution() does not compute intervals." Do this
  in phase 1.

### Output columns

Every interval column is the name of the column it qualifies with `_lcl` or `_ucl`
appended, placed immediately after that column.

| Function | Columns added when `ci = TRUE` |
|---|---|
| `additive_hp()` | `additive_proportions_lcl`, `additive_proportions_ucl`; `<s>_lcl`, `<s>_ucl` for each stressor `s` in `fixed_prop` |
| `additive_predict()` | `<s>_lcl`, `<s>_ucl` for every stressor |
| `additive_hc()` | `<free>_lcl`, `<free>_ucl`; `<s>_lcl`, `<s>_ucl` for each stressor `s` in `fixed_prop` |

Stressors in `fixed_conc` get no concentration interval: the concentration was supplied.
`additive_predict()` and `additive_hc()` add no interval on `additive_proportions`: it is
computed from supplied proportions (predict) or equals the target (hc).

With `ci = TRUE`, refuse stressor names that would collide with an interval column: any
name equal to `<other>_lcl` or `<other>_ucl` for another stressor or for
`additive_proportions`. Extend the reserved-name checks already in each function.

`additive_hc()` also returns its `proportion` factor column; keep it last.

---

## Algorithms

### Internal draw generics

Phase 1.

Two internal generics in a new file `R/draws.R`, `@noRd`, with methods for `fitdists` and
for the toxval classes (one shared helper, as `hc_toxval()`/`hp_toxval()` are shared):

```r
hp_draws(x, conc, nboot, ...)        # matrix: draws x length(conc), proportions on [0, 1]
hc_draws(x, proportion, nboot, ...)  # matrix: draws x length(proportion), concentrations
```

`fitdists` methods:

```r
s <- ssd_hp(x, conc = conc, proportion = TRUE, ci = TRUE, nboot = nboot, samples = TRUE,
            level = level)  # level is irrelevant to the samples; pass for consistency
m <- do.call(cbind, lapply(s$samples, unlist))
```

`ssd_hc()` likewise for `hc_draws()`. Check that every row's samples have the same length
(they do within one call; assert it). `...` goes to ssdtools as in `hp_fun.fitdists()`.

toxval methods: call `effect_at(x, x = conc, type = ..., draws = TRUE, ...)` or
`ecx(x, proportion = ..., draws = TRUE, ...)`, keep `direction == "decreasing"`, and build
the matrix by `.draw` (assert the `.draw` vectors are identical across rows). Then:

- `drc` and `glm`: pass `n_boot = nboot` unless the user gave `n_boot` (then error if it
  differs from `nboot`), and the msPAF default `seed = 1`.
- `bnecfit` and `brmsfit`: use all draws here; subsampling happens in pairing.
- `hp_draws`: draws `NA` below the control concentration become 0 (as `hp_toxval()`);
  draws `NA` above the range stay `NA`. Bound every draw to [0, 1]. Do not warn per draw;
  the caller warns once about `NA` shares.
- `hc_draws`: `Inf` stays `Inf`. `-Inf` is an error, as in `hc_toxval()`. A proportion of 0
  gives concentration 0 without calling toxval (toxval needs positive proportions; see
  `fixed_values()`).
- `type = "relative"` maps to toxval's `"range"`, as in `hc_toxval()`.

### Pairing

```r
pair_draws <- function(draws, nboot)   # draws: named list of matrices, one per stressor
```

1. `n <- min(nboot, vapply(draws, nrow, integer(1)))`.
2. For each independent fit, take `rows <- sample.int(nrow(m), n)` and keep
   `m[rows, , drop = FALSE]` for every matrix from that fit.
   Sampling without replacement both truncates and permutes. Permutation is required for
   SSDs (samples grouped by distribution; see the ssdtools facts) and harmless for the others.
3. If `n < nboot` for an SSD because of failed bootstraps, no message (ssdtools already
   enforces `min_pboot`). If a posterior has fewer than `nboot` draws, warn once that
   `n` draws were used.

Use R's random number generator, so `set.seed()` before the call reproduces the result.
Call `pair_draws()` once per additive call, after all draws are obtained, so the order of
random-number use is fixed.

### `additive_hp()`

Phase 1.

In `additive_hp_values()`, when `ci = TRUE`:

1. For each stressor `s` in `fixed_conc`: `D[[s]] <- hp_draws(x[[s]], fixed_conc[[s]],
   nboot, ...)`.
2. For each stressor `s` in `fixed_prop`: a matrix of the supplied proportions repeated in
   every draw (no uncertainty), so it pairs trivially. Its concentration limits come from
   `hc_fun(x[[s]], p, ...)` with `ci = TRUE, nboot = nboot, level = level` for an SSD, or
   `prob_vals = c(0.5, (1 - level) / 2, (1 + level) / 2)` for a toxval class; `p == 0`
   gives 0, 0, 0.
3. `pair_draws()` over the `fixed_conc` stressors.
4. Scenario indices: the same `expand.grid()`/`list2DF()` over value indices that builds
   `prop_vals`. For scenario `r` and paired draw `i`,
   `joint[i, r] <- -expm1(sum_s log1p(-D[[s]][i, idx_s[r]]))`.
5. Limits per scenario from the non-`NA` draws. If a scenario has `NA` draws, warn once
   across scenarios with the largest share, worded like `hp_toxval()`'s partial warning. If
   all draws are `NA`, limits are `NA` (the estimate is already `NA` with its own warning).
6. `additive_contribution()` calls `additive_hp_values()` with `ci = FALSE` always.

Test that the interval contains `additive_proportions` for the fixtures; it is not
guaranteed in general (the estimate is not the median of the draws), so do not assert it in
code.

### `additive_predict()`

Phase 2.

No draws. For each stressor, call `predict_fun(x[[s]], proportion, ...)` with `ci = TRUE,
nboot, level` (SSD; `predict.fitdists()` supports them) or `prob_vals` from `level`
(toxval). Expand `lcl` and `ucl` with the same `expand.grid()` as `est`, and place them
after each concentration column. Censored limits are `Inf`, kept, and flagged by the
existing `censored` column logic only for `est` (do not widen `censored` to limits; note
this in the help page).

### `additive_hc()` with a single free stressor

Phase 3.

Refuse `ci = TRUE` unless exactly one stressor is free:
"additive_hc() computes intervals only when every stressor but one is fixed. Free
stressors: a, b."

For each target `p` and each combination of fixed values (the rows `fixed_values()`
produces, crossed as now):

1. Fixed-by-concentration stressors: `hp_draws()` at their fixed concentrations (one call
   per stressor over all its values). Fixed-by-proportion: constant, as in the `additive_hp()` algorithm.
2. Pair the fixed stressors' draws and the free stressor's curve draws (the next step) with
   `pair_draws()` (one call per `additive_hc()` call, over all stressors with draws).
3. Per draw `i`: `log_fixed_i = sum_s log1p(-p_s[i])`;
   `p_free_i = -expm1(log1p(-p) - log_fixed_i)` (as `axis_points()` computes the point
   value). If `p_free_i <= 0`, the fixed stressors alone reach the target in draw `i`;
   the free concentration is 0. If any `p_s[i]` is `NA`, the draw is excluded (warn once).
4. Free stressor curve per draw: `hc_draws(x[[free]], G, nboot, ...)` on a proportion grid
   `G` of `n_prop` points from `min(p_free_i[p_free_i > 0])` to `max(p_free_i)` (use
   `seq()` on the log scale when the range spans more than a factor of 10). For each draw,
   `approx(G, curve_i, xout = p_free_i)`; at the ends of `G` the value is exact. An `Inf` in
   `curve_i` at or below `p_free_i` gives `Inf`.
5. Limits from the per-draw concentrations (type 1 if any `Inf`).
6. Attach limits to the output row with the same fixed values. Each combination of fixed
   values gives one crossing with one free stressor, because the joint proportion is
   monotone in the free concentration; assert one row per combination before joining, and
   join on the fixed concentrations and `proportion`.

Reason for a grid over exact per-draw inversion: exact inversion needs `ecx()` or
`ssd_hc()` at up to `n` distinct proportions. `ecx()` takes about 0.2 s per proportion on a
`bayesnec` single model (msPAF CLAUDE.md), so 1,000 proportions would take about 200 s. The
grid error is of the same kind as toxval's own evaluation grid; with `n_prop = 100` over
the range of `p_free` it is far below the interval width. The prototype used 500 points
over 0.0005–0.5.

Point estimates are unchanged: the search and interpolation that produce `est` are not
touched.

---

## Edge cases

| Case | Behaviour |
|---|---|
| `ci = TRUE`, every stressor fixed by proportion in `additive_hp()` | joint limits equal the estimate (all draws identical) |
| A draw `NA` above the evaluated range (toxval) | excluded from that scenario's quantiles; one warning with the largest share |
| A free-stressor curve censored in some draws | those draws give `Inf`; quantiles type 1; limit can be `Inf` |
| Fixed stressors alone reach the target in some draws | free concentration 0 in those draws; lower limit can be 0 |
| SSD bootstrap failures (`pboot < 1`) | `n` reduced to the smallest count; no message |
| Posterior with fewer than `nboot` draws | all draws used; one warning |
| User passes `n_boot` (toxval) different from `nboot` | error |
| `xform` not identity | already refused by every additive function |
| Stressor named `boron_lcl` alongside `boron`, `ci = TRUE` | error (reserved column name) |
| `additive_hc()`, `ci = TRUE`, two or more free stressors | error naming the free stressors |
| `additive_contribution(ci = TRUE)` | error |

---

## Tests

Use `set.seed()` in every test that sets `ci = TRUE`. Keep `nboot` small (100–200) except
where a numeric comparison needs more. Prefer recomputation from independently obtained
draws over stored limits.

Phase 1:

- `hp_draws()` for `fitdists`: dimensions; equals `unlist(ssd_hp(..., samples = TRUE)$samples)`
  under the same seed; monotone across increasing concentrations in every row.
- `hp_draws()` for a `bnecfit` (`bnec_fits()$ecx`) and for `drc_fit()`: `.draw` alignment;
  values on [0, 1]; agrees with `hp_fun()` medians within the bounding rule.
- `hc_draws()` for both classes: `hp_draws()` at `hc_draws()` row `j` returns the
  proportion (as in the ssdtools and toxval facts).
- `pair_draws()`: output rows `min(nboot, counts)`; uses a permutation (a matrix sorted by
  a grouping column is no longer sorted).
- `additive_hp(ci = TRUE)` on `test_fits()`: limits equal quantiles of the joint draws
  recomputed by hand from `ssd_hp(samples = TRUE)` with the same seed and the same
  permutation (compute the permutation with the same `set.seed()` sequence, or expose
  `pair_draws()` results through an internal function used by both).
- `additive_hp(ci = FALSE)` identical to the result before this work (snapshot of the
  current output, or comparison with a call that omits `ci`).
- All stressors in `fixed_prop`: limits equal the estimate.
- `fixed_prop` stressor: `<s>_lcl`, `<s>_ucl` equal `hc_fun(ci = TRUE)` limits under the
  same seed.
- Two `bnecfit`s (`bnec_fits()[c("nec", "ecx")]`) and `drc_fit()` with `glm_fit()`: limits
  contain the estimate; joint draws on [0, 1].
- Errors: invalid `ci`, `level`, `nboot`; `prob_vals` with `ci`; `additive_contribution()`
  with `ci`; reserved names.

Phase 2:

- `additive_predict(ci = TRUE)`: each `<s>_lcl`, `<s>_ucl` equals `predict_fun()` limits at
  that proportion (SSD under the same seed; `bnecfit` deterministic given toxval's draws).
- `ci = FALSE` unchanged.

Phase 3:

- The prototype case (boron free, cadmium fixed at 0.12, target 0.1) at `nboot = 200`:
  limits equal a hand computation following the `additive_hc()` algorithm with the same seed.
- A case where some draws have the fixed stressors alone reaching the target: lower limit 0.
- Fixed by proportion only: free limits equal `hc_fun(ci = TRUE)` limits at the point
  `p_free` (no fixed-stressor uncertainty).
- Two free stressors with `ci = TRUE`: error.
- Two `bnecfit`s from species A with contaminant B fixed by concentration: limits finite and
  ordered.

Timing: keep each new test under 15 s; the full suite is about 370 s now.

---

## Documentation per phase

- `R/params.R`: `ci`, `level`, `nboot`, with the independence assumption.
- Each function's `@details`: which quantity has an interval (the output-columns table), the
  pairing, `set.seed()`, and the time taken.
- `NEWS.md`: one entry per phase under new features.
- `CLAUDE.md`: architecture table (new columns), a gotcha on sample grouping by
  distribution and the need to permute, test count and time.
- `ROADMAP.md`: #16 progress.

---

## Rejected alternatives

| Alternative | Reason rejected |
|---|---|
| Apply Independent Action to the `lcl` and `ucl` columns | Assumes both stressors at their limit together; 37% wider than the paired-draw interval in the prototype results, with no defined coverage |
| Report the median of the joint draws as the estimate | 0.2297 against 0.2384 in the prototype results; the estimate would depend on the seed and differ between `ci = TRUE` and `FALSE`, and stored values would change. ssdtools takes the estimate from the fit and only the limits from the bootstrap |
| Draw-level combination over the whole grid in `additive_predict()` (as #16 first proposed) | The joint proportion there is computed from supplied proportions and has no uncertainty; every concentration depends on one fit only |
| Intervals on curves with two or more free stressors in `additive_hc()` now | Needs a choice of direction (one stressor held at each curve point, or lines from the origin); deferred until #14 documents the curve output |
| Exact per-draw inversion in `additive_hc()` | About 200 s per call on a `bayesnec` model at 1,000 draws (see the `additive_hc()` algorithm) |
| Use every posterior draw and recycle SSD bootstraps to match | Gives some bootstrap samples more weight than others |
| Truncate to the first `n` rows without permuting | Drops whole distributions from an SSD's samples (see the ssdtools facts) |
| Delta method or a normal approximation | Proportions are bounded and skewed near 0 and 1, and the draws are available |
| Seed arguments on the additive functions | ssdtools has none; `set.seed()` before the call reproduces every step because all randomness goes through R's generator once per call |
| Intervals in `additive_contribution()` | Open questions (whether shares in a draw sum to 100%) and no request; refused for now |
