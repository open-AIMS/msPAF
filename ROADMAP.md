# msPAF development roadmap

A plan for working through the open issues, ordered by dependency and risk.

Written 2026-08-05 against commit `dba3b54`, and updated 2026-12-07 when the test-gap pull
request added the `bnecfit` tests and issues #20 and #21, again when #1, #2, #3, #8,
#10, #12 and #21 were fixed, #27 was filed and #13 was fixed, and on 2026-12-08 when #4
and #7 were fixed on `dev` and #27 on `predev`, and on 2026-12-14 when #17 was done and
the concentration-response layer was planned onto toxval (#18, toxval#153), and when
toxval#153 was merged into toxval `predev` (`9f7ec3a`) and #18 was done (PR #35), and on 2026-12-15 when #9 was done (PR #36), #15 was done (PR #37) and the contribution column was renamed (PR #38). It was updated
again on 2026-12-18, when #16 was done (PR #43) and #40 was done (PR #44), and #45 was
filed, and on 2026-12-21, when #41 was done (PR #53) and #14 was done (PR #52), and on
2026-12-23, when #60 completed #48, and on 2026-12-24, when #67 was filed.
If the issue list has moved on substantially, trust the issues over this document.

---

## Start here

A fresh session should do these four things before touching code:

1. **Read `CLAUDE.md`** — package architecture, dev workflow, known issues, gotchas.
2. **Read `NEWS.md`** — what the 2026-08-05 housekeeping pass did and, importantly, what
   it deliberately did *not* do.
3. **Confirm the baseline still holds:**
   ```r
   devtools::test()      # on predev, expect 844 pass / 0 fail / 0 skip (2026-12-21)
   rcmdcheck::rcmdcheck(args = c("--no-manual", "--as-cran"), error_on = "never")
   # expect 0 errors, 1 warning (toxval not on CRAN - unavoidable), 0 notes
   # (a note "unable to verify current time" on some runs is an environment artefact)
   ```
   If that does not reproduce, stop and work out why before starting anything else.
4. **Read the issue you are about to work on *and its comments*.** Several issues carry
   follow-up comments with material that is not in the original body — notably #6 (the
   decision and its evidence), #9 (the `manec_example` fixture), #11 (acceptance criteria)
   and #27 (the treatment of a censored ECx).

---

## Current state

**What works and is trusted.** `additive_predict()` is correct — its Independent Action
maths is verified analytically, not against stored values. `hc_fun()`, `predict_fun()` and
the `fitdists` dispatch layer agree with ssdtools directly. `additive_hc()` works for the
default, `fixed_prop` and `fixed_conc` cases: its points are interpolated linearly between
the bracketing grid rows, satisfy Independent Action when recomputed with
`ssd_hp(proportion = TRUE)`, and the fixed results match the analytic inversion.
`additive_hp()` returns proportions, equals Independent Action computed directly from
`ssd_hp()`, and accepts `bnecfit` input. `hc_fun.bnecfit()` and `predict_fun.bnecfit()` are
tested on `bayesnec::manec_example`, under toxval 1.0.0.

**What is broken.**

- `dev` still runs against toxval 1.0.0, under which the `bnecfit` hazard-concentration
  paths work; under toxval 2.0.0 they work only on `predev`, where #27 was fixed (PR #30).
  A censored ECx is `Inf` there, with a `censored` column.

**What is unverified.** A `bnecfit` whose curve levels off well above zero. A binomial
`bnecfit` is tested on `predev` with two simulated fixtures (#9, PR #36), both of which
fall to a lower asymptote near 0.01.

**Test suite.** 971 expectations on `predev` as of 2026-12-24, all passing, with no skips.
One `CHARACTERISATION:` test remains, in `test-hp_fun.R`, recording the small-ECx error that
toxval#40 would remove; the convention for them is in `CLAUDE.md`.

---

## Dependency map

```
DECISIONS (maintainer input, no code)
  #5  commented /100 -------------------> decided 2026-12-07, closed: delete it
  #6  bound to [0, 1], delete rounding --> decided 2026-12-07; done with #20
  #18 hazard concentrations via toxval::ecx() for bayesnec and drc -> decided 2026-12-07

DONE 2026-12-07
  #1, #2, #3, #8 (scale fix, PR #26); #10, #12 (PR #24); #21 (PR #25)

TOXVAL 2.0.0
  #27 done on predev 2026-12-08 (PR #30) -> #16, #18 unblocked

additive_hc INTERNALS
  #4, #7 done 2026-12-08 (PR #29) -> #19 done on predev 2026-12-08 (PR #31)
    -> #14 (docs) done on predev 2026-12-21 (PR #52)

API HYGIENE
  #11 done on predev 2026-12-08 (PR #32)

bnecfit
  #13 done 2026-12-07 (PR #28)
  #9 done on predev 2026-12-15 (PR #36)

TEST INFRASTRUCTURE
  #15 done on predev 2026-12-15 (PR #37)

FEATURES
  #17 (contribution) done on predev 2026-12-14 (PR #33); column renamed (PR #38)
  toxval#153 (effect at supplied concentrations) done on toxval predev 2026-12-14
    -> #18 (every concentration-response class through toxval, drc included) done on
       predev 2026-12-14 (PR #35)
    -> #16 (uncertainty)
```

---

## Phases

### Phase 0 — Decisions

Both decisions that blocked code were made on 2026-12-07; the evidence is on each issue.

- **#5** (closed) — the commented-out `/100` in `additive_hc.R` is an earlier copy of the
  scale conversion, replaced when the conversion was placed in `hp_fun.fitdists()`
  (commit `05ee2d1`); commit `91e8a50` then removed that conversion, causing #1. Fixing #1
  converts the scale once. Delete the commented line in the same pull request.
- **#6** — `hp_fun.bnecfit()` bounds proportions to [0, 1]: values below 0 (hormesis) are
  set to 0 without a warning, values above 1 are set to 1 with a warning, and the
  commented-out 1% rounding is deleted. Negri et al. (2020, eq. 3) defines the Independent
  Action inputs on [0, 1].
- **#18** — hazard concentrations for every concentration-response class come from
  `toxval::ecx()`. The review for #27 found that toxval 2.0.0 already accepts `drc` fits in
  `ecx()`, so `hc_fun.drc()` waits only on the rewrite under #27.

### Phase 1 — The scale fix (done)

#1, #2, #3 and #8 were fixed together in PR #26 (2026-12-07). `hp_fun.fitdists()` passes
`proportion = TRUE` to `ssd_hp()`; `hp_fun()` values were divided by exactly 100 and
`additive_hp()` values changed accordingly, while `hc_fun()`, `predict_fun()`,
`additive_predict()` and the default `additive_hc()` were unchanged.

### Phase 2 — Independent corrections

#10 and #12 (PR #24), #21 (PR #25) and #13 (PR #28) are done. `additive_hp()` now calls
`hp_fun()` once per stressor with the whole concentration vector.

- **#27** — done on `predev` (PR #30, 2026-12-08). `hc_fun.bnecfit()` reads toxval 2.0.0's
  `ecx()`, a censored ECx is `Inf` with a `censored` column, `additive_hc()` never returns
  one, and `fixed_conc` values enter the grid as supplied. msPAF on `predev` requires
  `toxval (>= 2.0.0)`.

### Phase 3 — `additive_hc()` internals

#4 and #7 were fixed together in PR #29 (2026-12-08). Each crossing is now interpolated
linearly, a slice with several crossings returns one row per crossing, and a slice with
none returns its closest grid point when the proportion there is within `diff_error` of
the target. The follow-up review grouped slices by prediction index, stopped interpolation
across missing predictions, extended the grid to small targets, and removed the modelbased
dependency.
At proportion 0.05 for `ccme_boron` and `ccme_cadmium`, 36, 90 and 182 rows are returned
at `resolution` (now `n_prop`) 20, 50 and 100, where 0, 74 and 180 were.

- **#19** — done on `predev` 2026-12-08 (PR #31). `additive_hc()` appends the exact axis
  intercepts to each co-dependence curve.
- **#14** — done on `predev` 2026-12-21 (PR #52). The help page states that with three or
  more free stressors the target is met on a surface rather than a curve, that the row order
  is a sort and not a path, what each row of the grid search is, and that a vector of fixed
  concentrations returns one curve per combination. The row counts on the issue, 1029 at a
  target of 0.05 against 357 at 0.10, are not reproduced on the current code: the number of
  crossings found barely differed between those targets, and what differed is how many the
  `diff_error` filter kept. The measurements and the script behind them are in
  `notes/free-stressor-output/`.

- **#67** — done on `predev` 2026-12-24 (PR #68). With two free stressors the finite points of a co-dependence
  curve stop at each stressor's hazard concentration for a proportion of 0.0001, the lowest
  proportion the grid searches, so a curve drawn on logarithmic axes ends part way across
  the panel once the axis point at a concentration of 0 is filtered out. For `ccme_boron`
  with `ccme_silver` the lowest finite concentrations are 0.128 and 0.0112, against axis
  points at 2.63939 and 0.33281. Raising `n_prop` subdivides the range above 0.0001 and
  leaves the lowest point where it is. The fix is a ladder of exact points between the
  lowest grid point and the axis point, computed as `axis_points()` computes the axis
  point, for two free stressors only. Nine proportions log-spaced from 1e-08 to the grid's
  lowest proportion, for each free stressor and combination of fixed values. The
  independent review of PR #68 also found that `additive_hc()` read a stressor column
  named `p` or `diff_error` in place of the variable of that name, which decided which
  grid rows were kept, and that a stressor named `p` replaced the target labels with its
  concentrations. Both are fixed, and `average = FALSE` is now refused where an SSD gives
  several predictions per proportion.

### Phase 4 — Test infrastructure

- **#9** — done on `predev` 2026-12-15 (PR #36). The simulated case studies are two
  species, each exposed to contaminants A and B: `species_a_continuous.csv` (a continuous
  response) and `species_b_binomial.csv` (survival), both in `tests/testthat/fixtures/`.
  Two binomial fixtures for species B, fitted with bayesnec 3.0.0, test a binomial
  `bnecfit` end to end through toxval: contaminant A with `ecx4param`, and contaminant B
  with a model average of `nec4param` and `ecx4param`. Contaminants are combined only
  within one species.
- **#15** — done on `predev` 2026-12-15 (PR #37). Tests cover SSDs fitted with
  non-default settings, the exploratory `additive_hc()` calls, and two continuous fits for
  species A. `additive_hc()`'s grid argument is renamed `n_prop`, so `resolution` in `...`
  sets toxval's concentration grid. The additive functions refuse a list that mixes SSDs
  with concentration-response fits, because the two proportions measure different things
  (decision on #15). A small ECx of a `nec4param` fit is located on toxval's grid, so its
  round trip fails below a proportion of about 0.02; a `CHARACTERISATION:` test records
  this until toxval#40 inverts the curve exactly. Data files in
  `scratch/` are not used in tests or documentation; where a case needs a
  concentration-response fit, it uses the simulated case studies from #9. Species A's
  continuous responses reach zero, and are fitted with those zeros left-censored under a
  gaussian family.

### Phase 5 — New capability

- **#18 (every concentration-response class through toxval)** — done on `predev`
  2026-12-14 (PR #35), as decided 2026-12-14.
  toxval `predev` already supports `bnecfit`, `drc`, `glm` and `brmsfit` fits, so both
  directions of the dispatch layer are to come from toxval for all of them:
  - `hc_fun()` from `toxval::ecx()`. `hc_fun.bnecfit()` already does this; the same code
    serves `drc` with `seed` passed, because toxval bootstraps `drc` fits.
  - `hp_fun()` from a new toxval function returning the effect at supplied concentrations,
    the inverse of `ecx()` (toxval#153). It replaces msPAF's own `posterior_epred()` code in
    `hp_fun.bnecfit()`, which differs from `ecx()` in its control, in summarising quantiles
    of the response rather than per-realisation proportions, and in an untested binomial
    branch. msPAF still bounds the result to [0, 1], as decided in #6.

  toxval#153 added `toxval::effect_at()` on toxval `predev` (`9f7ec3a`). PR #35 added methods
  for `drc`, `glm` and `brmsfit`; `drc` and `glm` fits use `seed = 1` unless another is
  given. The `bnecfit` values of `hp_fun()` changed by at most 0.0023 in the estimate and
  0.072 in the upper limit; no stored test value needed changing.
- **#11** — done on `predev` 2026-12-08 (PR #32). `additive_hp()` takes `fixed_prop`, and
  the internal `fixed_values()` helper serves both `additive_hc()` and `additive_hp()`.

### Phase 6 — Features

- **#16 (uncertainty)** — done on `predev` 2026-12-18 (PR #43), for joint effects at
  fixed concentrations, marginal concentration intervals on prediction grids and
  hazard concentrations with one free stressor. Separate fits are paired
  independently. The restriction of `ci = TRUE` to one free stressor stands, and no band
  is computed around a co-dependence curve: ruled on #14, 2026-12-21. Limits along a curve
  come from passing a sequence of concentrations for one stressor through `fixed_conc`. The
  reasoning behind that ruling and the two choices made here is in
  `notes/uncertainty-intervals/explainer.md`.
- **#40 (grouped and joint fits)** — done on `predev` 2026-12-18 (PR #44). Each level
  of a grouped or joint fit is read as a stressor, and draws stay matched across the
  levels of one joint posterior. Every level must be an exposure that co-occurs with
  the others, which a fitted grouping factor such as plates or time points does not
  satisfy; nothing checks this. The worked examples are #42.
- **#41 (hurdle fits)** — done on `predev` 2026-12-21 (PR #53). A `bnec_hurdle()` fit is one
  stressor, read through its combined endpoint, and a `which` from the caller is refused so
  that the forward and inverse calculations measure the same endpoint. To use one part,
  supply `fit$growth` or `fit$survival`. Both effect types work on the combined curve,
  because msPAF asks toxval for `"range"`, which needs no fitted asymptote. `ci = TRUE` with
  such a stressor fixed by proportion aborted until the review of PR #53, because
  `concentration_limits()` forwarded the `which` that `toxval_draw_args()` had added; it no
  longer does.
- **#60 (joint limits under concentration addition)** — done on `predev` 2026-12-23.
  `additive_hp(model = "ca", ci = TRUE)` solves the crossing of one toxic unit within each
  draw by interpolating on one grid of 200 proportions spanning the whole range searched,
  the same grid the point estimate reads through `ca_cross()`. The grid was not narrowed to
  the scenarios: over the whole range it sits within 1.3e-05 of `uniroot()` in relative
  terms, and `hc_draws()` costs 8.3 s at 50 proportions against 16.9 s at 200 for one
  `ssddata` SSD, so most of the cost is the bootstrap rather than the number of proportions.
  A draw crossing outside the grid is held at the bound it fell outside, which on the
  measured scenarios moved the upper limit by less than 1e-6 against dropping it as
  missing. The measurements are in `notes/ca-joint-draws/`.
- **#17 (contribution)** — done on `predev` 2026-12-14 (PR #33). `additive_contribution()`
  takes `method = "proportional"` (the spreadsheet method, default) or `"log"`; the
  decision is on #17. The default is the per cent relative contribution of Warne et al.
  (2020), Eqn 3, and the column is `relative_contribution` (PR #38).

---

## Golden-value collisions

Several issues move the same stored test values. Two sessions re-baselining the same
numbers independently will produce a confusing history.

| Issue | Moves | Also moved by |
|---|---|---|
| #1 / #2 | `hp_fun()`, `additive_hp()` values | #16 (adds columns) |
| #3 | `additive_hc(fixed_conc=)` — from error to output | — |
| #4, #7 | `additive_hc()` row counts and ranges (done, PR #29) | #19 |
| #19 | `additive_hc()` row counts and ranges | — |
| #16 | adds `_lcl`/`_ucl` columns on request, preserving point estimates | #1 |
| #13 | `additive_hp()` on `bnecfit` — from error to output | — |
| #27 | `bnecfit` hazard concentrations; the lowest `additive_hc()` concentrations for an `ecx4param` stressor | #16 |
| #18 | `hp_fun()` on `bnecfit`, and so `additive_hp()` and `additive_hc(fixed_conc=)` with a `bnecfit` stressor | #16 |
| #67 | `additive_hc()` row counts, and the lowest concentrations on a co-dependence curve (done, PR #68) | #19 |

`additive_hc()`'s stored values were re-baselined under PR #29. #19 changes them again.

Note that #1 does **not** move `additive_hc()`'s default output — that path never calls
`hp_fun()`. Only the `fixed_conc` branch is affected.

---

## Branches

Corrections go to `dev` and features to `predev`, as set out in `CLAUDE.md` (the Workflow
section). The Target column of the quick-reference table gives the branch for each issue.
#19 changes the output of `additive_hc()`, so it is treated as a feature and goes to
`predev`.

On `predev`, `Remotes` in DESCRIPTION points at `open-AIMS/toxval@predev` and
`open-AIMS/bayesnec@predev`, so that an installation from GitHub gets the toxval functions
`predev` needs before they reach toxval's `main`.

The version scheme for the release was agreed on #50. toxval `predev` was set to
2.0.0.9000 on 2026-12-21 (toxval#171), because toxval `main` and `predev` both declared
2.0.0 and a version requirement could not tell them apart. msPAF `predev` was then set to
1.0.0.9000, requiring `toxval (>= 2.0.0.9000)` and `bayesnec (>= 3.0.0)`. Before `predev` is merged
into `dev`, toxval is released as `v2.1.0` and bayesnec as `v3.0.0`, and `Remotes` names
those tags rather than branches, so that the msPAF release installs the same code every
time. msPAF is released as 2.0.0, because #19 changes the rows `additive_hc()` returns.
After the release, `Remotes` on `predev` returns to the `predev` branches. #50 gives the
order of the steps.

---

## Working method

The housekeeping pass established that no calculation changed by capturing a baseline
before touching anything and re-verifying after every change. **Use the same protocol for
any issue that could move numbers.**

```r
# Capture BEFORE changing anything
suppressMessages({library(dplyr); pkgload::load_all(".")})
fits <- list(boron   = ssdtools::ssd_fit_dists(ssddata::ccme_boron),
             cadmium = ssdtools::ssd_fit_dists(ssddata::ccme_cadmium))

golden <- list(
  hp_fun           = as.data.frame(hp_fun(fits$boron, conc = c(1, 5, 10))),
  hc_fun           = as.data.frame(hc_fun(fits$boron, proportion = c(0.05, 0.1))),
  predict_fun      = as.data.frame(predict_fun(fits$boron, proportion = c(0.05, 0.1))),
  additive_predict = additive_predict(fits, proportion = c(0.05, 0.1, 0.2)),
  additive_hp      = additive_hp(fits, fixed_conc = list(boron = c(1,5), cadmium = c(0.1,0.2))),
  additive_hc      = additive_hc(fits, proportion = c(0.05, 0.1), n_prop = 50)
)
saveRDS(golden, "~/mspaf_golden.rds")

# Compare AFTER
new <- readRDS("~/mspaf_golden.rds")
for (nm in names(new)) {
  cat(sprintf("%-18s %s\n", nm,
    isTRUE(all.equal(as.data.frame(new[[nm]]),
                     as.data.frame(<recomputed>), tolerance = 1e-10))))
}
```

Then **state explicitly in the PR which outputs moved and why.** "No calculations changed"
is a claim worth being able to back up.

Two rules that follow from how this codebase fails:

- **Verify equivalences empirically before relying on them.** The housekeeping pass
  replaced `arrange_all(.vars = cols)` only after confirming that `.vars` was being
  silently ignored, and removed an `na.omit()` only after confirming it was `identical()`
  to its input. Both looked obvious and both could have been wrong.
- **State the scale at every package boundary.** Proportion-vs-percentage is the recurring
  failure mode here; it caused #1. toxval 1.0.0's `ecx()` takes `ecx_val` on `[0, 100]`,
  and toxval 2.0.0 takes `proportion` on `[0, 1]` (#27); `ssd_hp(proportion = TRUE)`
  returns `[0, 1]`; `additive_*` requires `[0, 1]`.

---

## Suggested next work

Every known defect on `dev` is fixed. On `predev`, #27, #19, #11, #17, #18, #9, #15, #16,
#40, #41, #14 and #48 are done. The order from here, decided 2026-12-14 and extended
2026-12-21:

1. toxval#153, a toxval function for the effect at supplied concentrations, on toxval
   `predev`. Done: `toxval::effect_at()`, toxval `9f7ec3a`.
2. #18, both directions of the dispatch layer through toxval for every
   concentration-response class. This adds `drc` support and replaces msPAF's own
   `bayesnec` prediction code. Done (PR #35).
3. #16, uncertainty propagation, and #40, preserving joint draws, are done (PR #43,
   PR #44).
4. #14, documenting the output for three or more stressors, once #16 has added its columns.
   Done (PR #52), with the interval question ruled on the issue. #41, hurdle fits, is also
   done (PR #53).
5. #48, Concentration Addition as a second mixture model. Equal-effect toxic units were
   ruled on 2026-12-21. Done (PR #58), and completed by #60.
6. #60, joint effect limits for `additive_hp()` under concentration addition, the one
   part of #48 that PR #58 did not deliver. Done 2026-12-23 (PR #61).
7. #50, the dependency version scheme. Steps 1 to 3 are done; steps 4 to 7 wait on the
   toxval and bayesnec releases, which were still being finalised on 2026-12-23.
8. #42, the vignettes and the pkgdown site. The four vignettes are written (PR #62 and
   PR #65), in Quarto and divided by the class of fitted object and not by mixture model:
   Getting started, Mixture models, Species sensitivity distributions and
   Concentration-response curves, the last written against `drc`. A `bnecfit` worked
   example may be added once bayesnec 3.0.0 is released, although the `drc` page already
   covers the dispatch path those fits take. The site was published on 2026-12-23, when
   `predev` was merged into `dev` (PR #66), and is live at
   https://open-aims.github.io/msPAF/dev/. The root follows at a release from `main`,
   which is when `URL:` in DESCRIPTION is pointed at the site.

The README was rewritten under #63 and merged as PR #64 on 2026-12-23. It had described
a package that has not existed since PR #35 added `drc`, `glm` and `brmsfit` support, and
pkgdown renders `README.md` as the site's front page.

toxval#40 (exact inversion in place of the evaluation grid) would remove the one remaining
`CHARACTERISATION:` test.

---

## Issue quick reference

| # | Title | Type | Blocked by | Size | Target |
|---|---|---|---|---|---|
| 1 | `hp_fun.fitdists()` returns percentages | bug | done (PR #26) | — | — |
| 2 | `additive_hp()` returns negatives | bug | done (PR #26) | — | — |
| 3 | `additive_hc(fixed_conc=)` aborts | bug | done (PR #26) | — | — |
| 4 | Dead `if()` discards HC estimates | bug | done (PR #29) | — | — |
| 5 | Commented-out `/100` | decision | closed: delete it | — | — |
| 6 | Bound `hp_fun.bnecfit()` to [0, 1], delete rounding | bug | done with #20 | — | — |
| 7 | Interpolation weights; `length(z) == 1` narrowing | bug | done (PR #29) | — | — |
| 8 | Retire CHARACTERISATION tests | tracking | done (PR #26) | — | — |
| 9 | `bnecfit` binomial branch untested | tests | done (PR #36) | — | — |
| 10 | `additive_hp()` swallows unknown args | bug | done (PR #24) | — | — |
| 11 | `fixed_prop` + mixed fixing | feature | done (PR #32) | — | — |
| 12 | `expand = FALSE` length validation | bug | done (PR #24) | — | — |
| 13 | `hp_fun.bnecfit()` single conc; `additive_hp()` fails on `bnecfit` | bug | done (PR #28) | — | — |
| 14 | >2 stressor output hard to use | docs | done (PR #52) | — | — |
| 15 | Harvest tests from `scratch/` | tracking | done (PR #37) | — | — |
| 16 | Propagate uncertainty | feature | done (PR #43) | — | — |
| 40 | Read grouped and joint fit levels as stressors | feature | done (PR #44) | — | — |
| 41 | Accept a `bnec_hurdle()` fit as one stressor | feature | done (PR #53) | — | — |
| 48 | Concentration Addition as a second mixture model | feature | done (PR #58) | — | — |
| 42 | Vignettes and a pkgdown site | docs | done (PR #62, #65, #66); the /dev/ site is live | — | — |
| 50 | Version scheme for the toxval and bayesnec dependencies | decision | the toxval and bayesnec releases, for steps 4 to 7 | S | predev |
| 60 | Joint effect limits for `additive_hp()` under concentration addition | feature | done (PR #61) | — | — |
| 63 | The README describes a package that no longer exists | docs | done (PR #64) | — | — |
| 17 | Component contribution function | feature | done (PR #33) | — | — |
| 18 | drc support; every concentration-response class through toxval | feature | done (PR #35) | — | — |
| 19 | Extend curve to axes | feature | done (PR #31) | — | — |
| 20 | `hp_fun.bnecfit()` limits reversed | bug | done | — | — |
| 21 | `additive_hc()` high p, one stressor, unnamed list | bug | done (PR #25) | — | — |
| 27 | `hc_fun.bnecfit()` fails under toxval 2.0.0; censored ECx | bug | done (PR #30) | — | — |
