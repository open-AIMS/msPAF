# msPAF development roadmap

A plan for working through issues #1–#21, ordered by dependency and risk.

Written 2026-08-05 against commit `dba3b54`, and updated 2026-12-07 when the test-gap pull
request added the `bnecfit` tests and issues #20 and #21. If the issue list has moved on
substantially, trust the issues over this document.

---

## Start here

A fresh session should do these four things before touching code:

1. **Read `CLAUDE.md`** — package architecture, dev workflow, known issues, gotchas.
2. **Read `NEWS.md`** — what the 2026-08-05 housekeeping pass did and, importantly, what
   it deliberately did *not* do.
3. **Confirm the baseline still holds:**
   ```r
   devtools::test()      # expect 121 pass / 0 fail / 0 warn
   rcmdcheck::rcmdcheck(args = c("--no-manual", "--as-cran"), error_on = "never")
   # expect 0 errors, 1 warning (toxval not on CRAN - unavoidable), 0 notes
   # (a note "unable to verify current time" on some runs is an environment artefact)
   ```
   If that does not reproduce, stop and work out why before starting anything else.
4. **Read the issue you are about to work on *and its comments*.** Several issues carry
   follow-up comments with material that is not in the original body — notably #1 (issue
   map and ordering), #3 (the working `fixed_prop` reference and the `mapply` merge fault),
   #6 (hormesis policy, now including the upper bound), #9 (the `manec_example` fixture),
   #11 (acceptance criteria) and #13 (why `additive_hp()` fails on every `bnecfit` input).

---

## Current state

**What works and is trusted.** `additive_predict()` is correct — its Independent Action
maths is verified analytically, not against stored values. `hc_fun()`, `predict_fun()` and
the `fitdists` dispatch layer agree with ssdtools directly. `additive_hc()` works for the
default and `fixed_prop` cases: its points satisfy Independent Action when recomputed with
`ssd_hp(proportion = TRUE)`, and the `fixed_prop` result matches the analytic inversion.
`hc_fun.bnecfit()` and `predict_fun.bnecfit()` are tested on `bayesnec::manec_example`.

**What is broken.**

- The scale bug: one root cause (#1) with two downstream symptoms (#2, #3).
- `additive_hc()` internals: the dead `if()` (#4), and wrong interpolation weights that drop
  points (part of #7, which is active now and is not blocked by #4).
- Inputs `additive_hc()` cannot handle: a target proportion above 0.909, one stressor, an
  unnamed list (#21).
- `hp_fun.bnecfit()` returns its confidence limits reversed (#20) and can return
  proportions above 1 (#6).
- `additive_hp()` fails for every `bnecfit` input (#13).

**What is unverified.** The binomial branch of `hp_fun.bnecfit()` (models with a trials
column), because `manec_example` is a gaussian fit (#9).

**Test suite.** 121 expectations, all passing; line coverage 97.7%. Sixteen tests are named
`CHARACTERISATION:` and **deliberately assert wrong behaviour**: six for #1, ten for #6,
#7, #10, #12, #13, #20 and #21. A failing `CHARACTERISATION:` test is a success signal.
Never "fix" one by adjusting the expectation without reading its comment block — #8 is
the checklist for retiring the six that belong to #1.

---

## Dependency map

```
DECISIONS (maintainer input, no code)
  #5  commented /100 --------------------> blocks #1
  #6  hormesis clamp and upper bound ----> blocks #17, part of #20's tests

CRITICAL PATH (the scale bug)
  #5 -> #1 -> #2, #3 -> #8

additive_hc INTERNALS (all move the same golden values - do in this order)
  #4 -> #7 -> #19
                 #14 (docs, once shape is settled)
  #7's interpolation weights are active now; only its multi-crossing half waits on #4

API HYGIENE
  #10, #12 -> #11
  #21 (additive_hc inputs) - independent

bnecfit
  #20 (reversed limits) - independent, before #16
  #13 (additive_hp fails on every bnecfit input) - independent
  #9 binomial branch only (rest done with bayesnec::manec_example)

TEST INFRASTRUCTURE
  #15 (ongoing harvest, feeds everything)

FEATURES
  #1 + #10 -> #16 (uncertainty)
  #1 + #6  -> #17 (contribution)
  #18 (drc) - fully independent, can start any time
```

---

## Phases

### Phase 0 — Two decisions that block code

**#5 and #6 need a human answer, not an investigation.** Both are judgement calls about
original intent that cannot be derived from the code. Ask early so the rest is not blocked.

- **#5** — was the commented-out `/100` in `additive_hc.R` the wrong place to fix the
  scale, or a correction disabled during the ssdtools 2.3.1 migration? **If #1 is fixed
  while that `/100` is re-enabled, the scale is corrected twice and every result is
  silently wrong by a factor of 100 with no error.** This is the single highest-risk
  interaction in the backlog.
- **#6** — is clamping negative proportions to zero the intended treatment of hormesis, or
  a stopgap? And should proportions above 1, which `hp_fun.bnecfit()` returns for a
  gaussian fit with responses below zero, be set to 1, rejected, or left? Answering it
  unblocks #17 as well.

### Phase 1 — The scale fix (critical path)

**Issues:** #1 → #2, #3 → #8. **Do as one PR**; they are one change plus its verification.

The fix itself is one line:

```r
hp_fun.fitdists <- function(x, conc, ...){
  ssd_hp(x, conc = conc, proportion = TRUE, ...)
}
```

Everything else is confirming the blast radius:

- #2 (`additive_hp()` returns negatives) should resolve with no further change.
- #3 (`additive_hc(fixed_conc = )` aborts) should start working. It has **never** worked
  under the current dependency set, so there is no golden output — sanity-check it against
  the `fixed_prop` path, which does work and is the reference. See the comment on #3.
- #8 lists the six `CHARACTERISATION:` tests to retire, plus the
  `suppress_hp_deprecation()` helper to remove.

**Expect the ssdtools deprecation warning to disappear.** That is the confirmation signal.

### Phase 2 — Quick independent wins

Small, safe, and they unblock later work. Can be done in parallel with Phase 1 by a
separate session.

- **#12** — validate equal lengths under `expand = FALSE`. Roughly fifteen minutes; the
  issue contains the check and the test.
- **#10** — `additive_hp()` silently swallows unknown arguments via `...`. Small, but do
  it **before** #11 and #16, or every new argument they add can be silently misspelled.
- **#20** — swap the `lcl`/`ucl` labels in `hp_fun.bnecfit()`. A label change; do it
  before #16, which builds on those columns.
- **#21** — cap the `additive_hc()` search grid below 1, and reject one-stressor and
  unnamed inputs with a clear message (or return the single-stressor HC). Changes no stored
  value.
- **#13** — `additive_hp()` fails for every `bnecfit` input, because it passes `hp_fun()`
  one concentration at a time. Call `hp_fun()` once per stressor with the whole vector;
  `ssd_hp()` in ssdtools 2.7.0 accepts duplicates, so the per-value loop is no longer needed.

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

- **#18 (drc support)** — **the best candidate for parallel work.** It depends on nothing,
  touches only the dispatch layer via new S3 methods, and `drc` fits are fast and
  deterministic, so it can be tested in the main suite. It would give fast
  coverage of a third input class. Note the `toxval` half (`ecx.drc`) lives in
  [open-AIMS/toxval](https://github.com/open-AIMS/toxval).
- **#11** — `fixed_prop` and mixed fixing in `additive_hp()`. The `fixed_prop` half is
  unaffected by #1 and can be built immediately; only the `fixed_conc` half is blocked.
  Extract the merge logic from `additive_hc()` into a shared helper rather than copying it.

### Phase 6 — Features

- **#16 (uncertainty)** — the largest item in the backlog. Blocked by #1, #10 and #20. The key
  design constraint is in the issue: **propagate at the draw level, do not combine the
  `lcl`/`ucl` bounds.** ssdtools exposes raw bootstrap draws via
  `ssd_hc(..., samples = TRUE)`, and `hp_fun.bnecfit()` already computes posterior draws
  before discarding them. Start with `additive_hp()` — no grid, so it is cheapest.
- **#17 (contribution)** — blocked by #1 and the #6 policy decision. The method is already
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
| #16 | adds `se`/`lcl`/`ucl` columns to all `additive_*` output | #1, #20 |
| #20 | `hp_fun.bnecfit()` `lcl`/`ucl` | #16 |
| #13 | `additive_hp()` on `bnecfit` — from error to output | — |

**`additive_hc()`'s goldens are touched by three separate issues.** Do #4 → #7 → #19 in
sequence, in that order, and re-baseline once at the end of each rather than three times.

Note that #1 does **not** move `additive_hc()`'s default output — that path never calls
`hp_fun()`. Only the `fixed_conc` branch is affected.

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
  failure mode here — it caused #1, and #18 will hit the same trap with `drc::ED()`.
  `toxval::ecx()` takes `[0, 100]`; `ssd_hp(proportion = TRUE)` returns `[0, 1]`;
  `additive_*` requires `[0, 1]`.

---

## Suggested first session

If picking this up cold and wanting a clean, self-contained unit of work:

**Best first task: #12**, then **#10**. Both are small, both are fully independent, both
have the fix written out in the issue, and together they unblock #11. They are a good way
to confirm the dev loop works before touching anything consequential.

**Best parallel track: #18 (drc).** Depends on nothing, exercises the architecture as
designed, and adds fast test coverage where there is currently none.

**Do not start with #1** unless #5 has been answered. It is the most important fix in the
backlog and the one most likely to be silently wrong if rushed.

---

## Issue quick reference

| # | Title | Type | Blocked by | Size |
|---|---|---|---|---|
| 1 | `hp_fun.fitdists()` returns percentages | bug | #5 | S code, L impact |
| 2 | `additive_hp()` returns negatives | bug | #1 | verify only |
| 3 | `additive_hc(fixed_conc=)` aborts | bug | #1 | verify + new tests |
| 4 | Dead `if()` discards HC estimates | bug | — | S |
| 5 | Commented-out `/100` | decision | — | discussion |
| 6 | Rounding, hormesis clamp, upper bound | decision | — | discussion |
| 7 | Interpolation weights; `length(z) == 1` narrowing | bug + question | narrowing half: #4 | M |
| 8 | Retire CHARACTERISATION tests | tracking | #1 | M, mechanical |
| 9 | `bnecfit` binomial branch untested | tests | — | S–M |
| 10 | `additive_hp()` swallows unknown args | bug | — | S |
| 11 | `fixed_prop` + mixed fixing | feature | #10, part #1 | M |
| 12 | `expand = FALSE` length validation | bug | — | XS |
| 13 | `hp_fun.bnecfit()` single conc; `additive_hp()` fails on `bnecfit` | bug | — | S |
| 14 | >2 stressor output hard to use | docs | #4, #19 | S–M |
| 15 | Harvest tests from `scratch/` | tracking | — | ongoing |
| 16 | Propagate uncertainty | feature | #1, #10, #20 | **L** |
| 17 | Component contribution function | feature | #1, #6 | M |
| 18 | drc support | feature | — | M |
| 19 | Extend curve to axes | feature | #4 | M |
| 20 | `hp_fun.bnecfit()` limits reversed | bug | — | XS |
| 21 | `additive_hc()` high p, one stressor, unnamed list | bug | — | S |
