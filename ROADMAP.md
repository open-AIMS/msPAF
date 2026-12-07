# msPAF development roadmap

A plan for working through the open issues, ordered by dependency and risk.

Written 2026-08-05 against commit `dba3b54`, and updated 2026-12-07 when the test-gap pull
request added the `bnecfit` tests and issues #20 and #21, and again when #1, #2, #3, #8,
#10, #12 and #21 were fixed and #27 was filed. If the issue list has moved on substantially,
trust the issues over this document.

---

## Start here

A fresh session should do these four things before touching code:

1. **Read `CLAUDE.md`** — package architecture, dev workflow, known issues, gotchas.
2. **Read `NEWS.md`** — what the 2026-08-05 housekeeping pass did and, importantly, what
   it deliberately did *not* do.
3. **Confirm the baseline still holds:**
   ```r
   devtools::test()      # expect 147 pass / 0 fail / 0 warn
   rcmdcheck::rcmdcheck(args = c("--no-manual", "--as-cran"), error_on = "never")
   # expect 0 errors, 1 warning (toxval not on CRAN - unavoidable), 0 notes
   # (a note "unable to verify current time" on some runs is an environment artefact)
   ```
   If that does not reproduce, stop and work out why before starting anything else.
4. **Read the issue you are about to work on *and its comments*.** Several issues carry
   follow-up comments with material that is not in the original body — notably #6 (the
   decision and its evidence), #9 (the `manec_example` fixture), #11 (acceptance criteria)
   and #13 (why `additive_hp()` fails on every `bnecfit` input).

---

## Current state

**What works and is trusted.** `additive_predict()` is correct — its Independent Action
maths is verified analytically, not against stored values. `hc_fun()`, `predict_fun()` and
the `fitdists` dispatch layer agree with ssdtools directly. `additive_hc()` works for the
default, `fixed_prop` and `fixed_conc` cases: its points satisfy Independent Action when
recomputed with `ssd_hp(proportion = TRUE)`, and the fixed results match the analytic
inversion. `additive_hp()` returns proportions and equals Independent Action computed directly
from `ssd_hp()`. `hc_fun.bnecfit()` and `predict_fun.bnecfit()` are tested on
`bayesnec::manec_example`, under toxval 1.0.0.

**What is broken.**

- Under toxval 2.0.0, every `bnecfit` hazard-concentration path errors (#27). The rewrite
  needs a decision on censored ECx values.
- `additive_hc()` internals: the dead `if()` (#4), and wrong interpolation weights that drop
  points (part of #7, which is active now and is not blocked by #4).
- `additive_hp()` fails for every `bnecfit` input (#13).

**What is unverified.** The binomial branch of `hp_fun.bnecfit()` (models with a trials
column), because `manec_example` is a gaussian fit (#9).

**Test suite.** 147 expectations, all passing. Two tests are named `CHARACTERISATION:`
and **deliberately assert wrong behaviour**, one for #7 and one for #13. A failing
`CHARACTERISATION:` test is a success signal. Never "fix" one by adjusting the expectation
without reading its comment block.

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
  #27 (decision on censored ECx, then rewrite hc_fun.bnecfit) -> #16, #18

additive_hc INTERNALS (all move the same golden values - do in this order)
  #4 -> #7 -> #19
                 #14 (docs, once shape is settled)
  #7's interpolation weights are active now; only its multi-crossing half waits on #4

API HYGIENE
  #11 (unblocked)

bnecfit
  #13 (additive_hp fails on every bnecfit input) - independent
  #9 binomial branch only (rest done with bayesnec::manec_example)

TEST INFRASTRUCTURE
  #15 (ongoing harvest, feeds everything)

FEATURES
  #27 -> #16 (uncertainty)
  #17 (contribution, unblocked)
  #27 -> #18 (drc)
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

#10 and #12 (PR #24) and #21 (PR #25) are done. Remaining:

- **#13** — `additive_hp()` fails for every `bnecfit` input, because it passes `hp_fun()`
  one concentration at a time. Call `hp_fun()` once per stressor with the whole vector;
  `ssd_hp()` in ssdtools 2.7.0 accepts duplicates, so the per-value loop is no longer needed.
- **#27** — rewrite `hc_fun.bnecfit()` for toxval 2.0.0 once the treatment of a censored ECx
  is decided. It targets `dev` and needs `toxval (>= 2.0.0)` in DESCRIPTION.

### Phase 3 — `additive_hc()` internals

**Issues:** #4 → #7 → #19. **Order matters, and all three move the same golden values.**

- **#4** first — a genuine control-flow bug where an `if()` result is computed and
  discarded, so the fallback branch always returns zero rows. Independent of the scale bug.
  Fixing it *adds* rows that are currently dropped.
- **#7** second. It has two parts. The interpolation weights are wrong now and drop points
  on any grid (all of them at `resolution = 20`); fixing them changes the row counts in
  `test-additive_hc.R`. The multi-crossing narrowing cannot be observed until #4 is fixed,
  because both branches currently end in zero rows.
- **#19** third — appending the exact axis intercepts. Cleanest once the acceptance logic
  is settled.
- **#14** last — documenting the >2 stressor output shape, once it has stopped moving.

### Phase 4 — Test infrastructure

- **#9** — mostly done. `bayesnec::manec_example` is a fitted model shipped with bayesnec,
  and the test suite uses it with no Stan. What remains is the binomial branch of
  `hp_fun.bnecfit()`, which needs a fitted binomial model, saved as `.rds` if small.
- **#15** is an ongoing harvest of real usage from the gitignored `scratch/` folder. Worth
  a pass early — `scratch/` is not tracked and could be deleted at any time. The highest
  value item there is the pz/MDEA observed-vs-predicted validation, which would make a
  strong vignette.

### Phase 5 — New capability

- **#18 (drc support)** — touches only the dispatch layer via new S3 methods, and `drc`
  fits are fast and deterministic, so it can be tested in the main suite. `hc_fun.drc()`
  calls `toxval::ecx()`, not `drc::ED()`, and reads its output with the code written under
  #27; it must pass `seed`, because toxval bootstraps `drc` fits. `hp_fun.drc()` bounds its
  output to [0, 1], as decided in #6.
- **#11** — `fixed_prop` and mixed fixing in `additive_hp()`. Unblocked. Extract the merge
  logic from `additive_hc()` into a shared helper rather than copying it.

### Phase 6 — Features

- **#16 (uncertainty)** — the largest item in the backlog. Blocked by #27. The key
  design constraint is in the issue: **propagate at the draw level, do not combine the
  `lcl`/`ucl` bounds.** ssdtools exposes raw bootstrap draws via
  `ssd_hc(..., samples = TRUE)`, and `hp_fun.bnecfit()` already computes posterior draws
  before discarding them. `toxval::ecx(draws = TRUE)` gives the ECx draws, with a censored
  draw as `Inf`. Start with `additive_hp()` — no grid, so it is cheapest.
- **#17 (contribution)** — unblocked. The method is already
  worked out in two spreadsheets, transcribed into the issue.

---

## Golden-value collisions

Several issues move the same stored test values. Two sessions re-baselining the same
numbers independently will produce a confusing history.

| Issue | Moves | Also moved by |
|---|---|---|
| #1 / #2 | `hp_fun()`, `additive_hp()` values | #16 (adds columns) |
| #3 | `additive_hc(fixed_conc=)` — from error to output | — |
| #4 | `additive_hc()` row counts and ranges | #7, #19 |
| #7 | `additive_hc()` row counts (interpolation weights add rows on every grid) | #4, #19 |
| #19 | `additive_hc()` row counts and ranges | #4, #7 |
| #16 | adds `se`/`lcl`/`ucl` columns to all `additive_*` output | #1 |
| #13 | `additive_hp()` on `bnecfit` — from error to output | — |
| #27 | `bnecfit` hazard concentrations; the lowest `additive_hc()` concentrations for an `ecx4param` stressor | #16 |

**`additive_hc()`'s goldens are touched by three separate issues.** Do #4 → #7 → #19 in
sequence, in that order, and re-baseline once at the end of each rather than three times.

Note that #1 does **not** move `additive_hc()`'s default output — that path never calls
`hp_fun()`. Only the `fixed_conc` branch is affected.

---

## Branches

Corrections go to `dev` and features to `predev`, as set out in `CLAUDE.md` (the Workflow
section). The Target column of the quick-reference table gives the branch for each issue.
#19 changes the output of `additive_hc()`, so it is treated as a feature and goes to
`predev`, after #4 and #7 have been merged into `dev` and `dev` into `predev`.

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
  additive_hc      = additive_hc(fits, proportion = c(0.05, 0.1), resolution = 50)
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

**#13** is the next correction: small, independent, and it makes `additive_hp()` usable on
`bnecfit` input. **#4 then #7** follow in `additive_hc()`, using the baseline protocol under
Working method. **#27** needs the maintainer's decision on censored ECx values before code.

---

## Issue quick reference

| # | Title | Type | Blocked by | Size | Target |
|---|---|---|---|---|---|
| 1 | `hp_fun.fitdists()` returns percentages | bug | done (PR #26) | — | — |
| 2 | `additive_hp()` returns negatives | bug | done (PR #26) | — | — |
| 3 | `additive_hc(fixed_conc=)` aborts | bug | done (PR #26) | — | — |
| 4 | Dead `if()` discards HC estimates | bug | — | S | dev |
| 5 | Commented-out `/100` | decision | closed: delete it | — | — |
| 6 | Bound `hp_fun.bnecfit()` to [0, 1], delete rounding | bug | done with #20 | — | — |
| 7 | Interpolation weights; `length(z) == 1` narrowing | bug + question | narrowing half: #4 | M | dev |
| 8 | Retire CHARACTERISATION tests | tracking | done (PR #26) | — | — |
| 9 | `bnecfit` binomial branch untested | tests | — | S–M | dev |
| 10 | `additive_hp()` swallows unknown args | bug | done (PR #24) | — | — |
| 11 | `fixed_prop` + mixed fixing | feature | — | M | predev |
| 12 | `expand = FALSE` length validation | bug | done (PR #24) | — | — |
| 13 | `hp_fun.bnecfit()` single conc; `additive_hp()` fails on `bnecfit` | bug | — | S | dev |
| 14 | >2 stressor output hard to use | docs | #4, #19 | S–M | dev |
| 15 | Harvest tests from `scratch/` | tracking | — | ongoing | dev |
| 16 | Propagate uncertainty | feature | #27 | **L** | predev |
| 17 | Component contribution function | feature | — | M | predev |
| 18 | drc support | feature | #27 | M | predev |
| 19 | Extend curve to axes | feature | #4 | M | predev |
| 20 | `hp_fun.bnecfit()` limits reversed | bug | done | — | — |
| 21 | `additive_hc()` high p, one stressor, unnamed list | bug | done (PR #25) | — | — |
| 27 | `hc_fun.bnecfit()` fails under toxval 2.0.0; censored ECx | bug + decision | decision | M | dev |
