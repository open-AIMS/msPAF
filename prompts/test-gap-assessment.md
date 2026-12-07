## Session: test gap assessment before working the issue backlog
Date: 2026-12-07
Model: Claude Opus 5.5 (claude-opus-5-5)

### Prompts and Responses

**User:** can you assess the state of this repo? I indend to work through the open issues, but want to fill in any test gaps before I start that.

**Claude:** Read `ROADMAP.md`, all of `R/` and `tests/testthat/`, the open issues #1–#19 and
the comments on #4, #5, #6, #7 and #9. Ran the suite, `covr::package_coverage()` and
`R CMD check`, and probed untested paths with scripts against `ssddata::ccme_boron`,
`ccme_cadmium`, `ccme_chloride` and `bayesnec::manec_example`.

State: 72 tests pass under ssdtools 2.7.0 and ssddata 2.0.0.9000 (the August baseline was
ssdtools 2.4.0, ssddata 1.0.0), so the stored values survived the upgrade. `R CMD check --as-cran` gave 0 errors,
1 warning (toxval), 0 notes. Line coverage
is 66.7%: `hp_fun.R` 10%, `hc_fun.R` 20%, `predict_fun.R` 67%, `additive_hc.R` 93%,
`additive_hp.R` and `additive_predict.R` 100%. Issues #5 and #6, which block #1 and #17,
are still unanswered. `CLAUDE.md`, `.Rbuildignore` and `ROADMAP.md` are uncommitted.

Uncovered code: every `bnecfit` method body; the `fixed_prop` path in `additive_hc()` with
a free stressor (line 56), so the path #3 is to be checked against has no test; the
>2-stressor grouping branch (line 82); the mixed `fixed_prop`/`fixed_conc` merge (41–42);
and the dead branch of #4 (line 100).

Defects found by execution that no open issue records:

1. `additive_hc()` interpolation weights are wrong. `zero_crossings()` returns the
   fractional index of the crossing (1.25 for `c(-1, 3)`); the code sets weights
   `c(zc/2, zc/2 + 1)`, which normalise to 0.278/0.722 where linear interpolation needs
   0.75/0.25. The `diff_error` filter then discards most interpolated rows: boron/cadmium
   at p = 0.05 return 0 rows at `resolution = 20`, 74 of 100 possible at 50, 180 of 200 at
   100. Three stressors at `resolution = 20` also return 0 rows. Issue #7 quotes the lines
   but discusses only multiple crossings.
2. `hp_fun.bnecfit()` labels its interval backwards. Quantiles 0.025/0.5/0.975 of the
   response are labelled lcl/est/ucl, then mapped through the decreasing transform
   `1 - (value - min)/dif`, so the returned `lcl` exceeds `est` (0.054 > 0.003 at conc 0.5).
3. `hp_fun.bnecfit()` returns proportions above 1 (1.15 at conc 2 on `manec_example`, a
   gaussian fit with negative responses). Only values below 0 are clamped. Related to #6.
4. `additive_hc()` errors for any target proportion above 1/1.1 (about 0.909), because the
   search grid is `seq(0.0001, p * 1.1)`.
5. `additive_hc()` with a single stressor errors ("replacement has 0 rows").
6. `additive_hc()` on an unnamed list silently returns a 0 × 0 tibble;
   `additive_predict()` returns columns `Var1`, `Var2`.
7. The mixed-fixing merge `setNames(mapply(c, ...), keys)` simplifies to a matrix when the
   merged vectors have equal lengths, after which `fixed_prop[["boron"]]` returns one
   element instead of the vector. Unreachable until #1 is fixed; belongs in #3/#11.

Confirmed: #10 (unknown arguments silently accepted) and #12 (unequal lengths under
`expand = FALSE` currently error with a dplyr recycling message, not a validation message).
`ssd_hp()` in 2.7.0 now accepts duplicate concentrations directly.

`bayesnec::manec_example` (class `bayesmanecfit`/`bnecfit`, 1.3 MB, ships with bayesnec)
runs through `hp_fun()`, `hc_fun()`, `predict_fun()` and `bayesnec::pull_out()` with no
Stan, `hp_fun()` taking about 5 s. A round trip `hp_fun(hc_fun(p))` returned 0.098, 0.302,
0.501 for p = 0.1, 0.3, 0.5. This replaces the plan in #9 to fit and commit an `.rds`
fixture. It does not cover the binomial (trials column) branch of `hp_fun.bnecfit()`.

Proposed tests, in three groups. Invariant tests that pass now and stay valid through #1,
#4, #7 and #19: each `additive_hc()` row satisfies Independent Action when re-evaluated
with `ssd_hp(proportion = TRUE)`; `fixed_prop` matches the analytic inversion
(boron = HC1, cadmium = HC at `1 - 0.95/0.99`; 0.2673 and 0.1248 reproduced); curve
endpoints approach the single-stressor HC; three-stressor `additive_predict()` and
`additive_hc()`; single-stressor `additive_predict()` equals `predict_fun()`; duplicate
concentrations in `additive_hp()`. `bnecfit` tests on `manec_example` and a `pull_out()`
model: shape, scale, `predict_fun` = `hc_fun`, round trip within 0.02, `type = "relative"`.
CHARACTERISATION tests for defects 1–6 above, each to flip when its fix lands.

---

**User:** yes file the issues, if there are related ones make them one issue. And then go ahead and write the tests proposed

**Claude:** Grouped the new defects by the code and the decision they share, folding them into an
existing issue where one covered the same lines:

- Interpolation weights: added to #7 (same lines), retitled "additive_hc(): crossing
  interpolation misplaces points, and multi-crossing groups are dropped", `bug` label added,
  update comment posted. Measured on boron/cadmium at p = 0.05 by replicating the grouping
  step: groups with one crossing / rows kept with current weights / with linear weights
  `c(2 - zc, zc - 1)` were 36/0/36 at resolution 20, 90/74/90 at 50, 180/180/180 at 100;
  the largest error of kept rows against recomputed Independent Action fell from 0.0073 to
  0.0011 at 50 and 0.0083 to 0.0001 at 100.
- Reversed limits in `hp_fun.bnecfit()`: new issue #20.
- Proportions above 1 from `hp_fun.bnecfit()`: added to #6, the clamp decision, retitled
  "Decide on rounding and bounding of proportions in hp_fun.bnecfit()", update comment posted.
- High target proportion, single stressor, unnamed list: one new issue #21.
- `mapply` merge simplifying to a matrix: comment on #3 (acceptance tests), pointing to #11.
- `manec_example` as the `bnecfit` fixture: comment on #9.
- New finding while writing tests: `additive_hp()` calls `hp_fun()` once per concentration, so
  `hp_fun.bnecfit()` always refuses and `additive_hp()` fails for every `bnecfit` input.
  Added to #13 (same cause) as a comment, `bug` label added.

Tests written on branch `tests/fill-gaps` (not committed). Fixtures in `helper-fits.R`:
`test_fits3()` (adds `ccme_chloride`), `ssd_prop()` (`ssd_hp(proportion = TRUE)` so checks do
not depend on `hp_fun()`), `skip_if_no_bayesnec()`, `bnec_fits()` (memoised `manec_example`,
`nec4param` and `ecx4param` pulled out, observed concentration range). Single pulled models are
used where possible: `ecx()` on the model average draws at random and took about 4.6 s per call,
against 0.5 s and deterministic output for a single model.

Tests that hold now and through the planned fixes: Independent Action recomputed at the
`additive_hc()` points; curve ends at the single-stressor HC5 (tolerance 1%); `fixed_prop`
inversion (`boron` exact, `cadmium` within 1%); three stressors in `additive_hc()` and
`additive_predict()`; single-stressor `additive_predict()`; duplicate concentrations in
`additive_hp()`; `additive_predict()` on two `bnecfit` models. `bnecfit` methods: shape,
`bayesmanecfit` dispatch, `hp_fun` zero at the lowest observed concentration, `type =
"relative"` giving exactly 0 and 1 at the ends of the observed range, monotonicity,
`hp_fun(hc_fun(p))` within 0.02 (observed within 0.002 on `nec4param`), proportion scale
returned unchanged by `hc_fun` (including 0.07), ordered limits within the observed range,
`predict_fun` identical to `hc_fun`.

CHARACTERISATION tests added (ten): zero rows at resolution 20; error for p = 0.95;
error for one stressor; empty tibble for an unnamed list in `additive_hc()`; `Var1`/`Var2`
in `additive_predict()`; unknown argument accepted and dplyr recycling error in
`additive_hp()`; `additive_hp()` failing on `bnecfit`; reversed limits and proportion above 1
in `hp_fun.bnecfit()`.

One test was adjusted after a failure: three-stressor points at resolution 30 had a largest
recomputed error of 0.0100 (2 of 1029 rows above 1%; 0.0077 at resolution 50), because
`diff_error` is applied to the interpolated proportion, not the recomputed one. The tolerance
for that test was set to 2%, with a comment saying why.

Result: 121 expectations in 67 tests, all passing, about 39 s. Coverage 66.7% to 97.7%; the
uncovered lines are the `fixed_prop`/`fixed_conc` merge (unreachable until #1), the dead branch
of #4, and the binomial trials branch of `hp_fun.bnecfit()`. `R CMD check --as-cran`: 0
errors, 1 warning (toxval), 0 notes.

---

**User:** update anything out of date then open the PR

**Claude:** Updated the documents that no longer matched the code or the issue list:

- `CLAUDE.md`: dependency versions (ssdtools 2.7.0, ssddata 2.0.0.9000); `cmdstanr` needed
  only to fit, not to test; test count and run time; check baseline 0/1/0; the new fixtures
  in `helper-fits.R`; the remaining untested binomial branch in place of the `tests/local/`
  plan; issues #1–#21; the line of the commented-out `/100` (34, not 33); which
  `CHARACTERISATION:` tests belong to #1 and which to other issues; two gotchas
  (`additive_hp()` on `bnecfit`, the reversed quantiles).
- `ROADMAP.md`: header and baseline; current state; dependency map with #20, #21 and the
  active half of #7; #6 now including the upper bound; #20, #21 and #13 as quick independent
  fixes; #9 reduced to the binomial branch; golden-value collisions for #7, #13, #16 and
  #20; the quick-reference table.
- `NEWS.md`: the new known issues (#7 weights, #21, #20, #6 upper bound, #13).

These files carried uncommitted changes from the earlier session (the `ROADMAP.md`
pointer in `CLAUDE.md` and `.Rbuildignore`); they are committed with this update.
Committed the tests and the documents separately on `tests/fill-gaps` and opened the pull
request.

---
