## Session: repo assessment and repo-specific CLAUDE.md
Date: 2026-08-05
Model: Claude Opus 5 (claude-opus-5[1m])

### Prompts and Responses

**User:** Can you assess the current state of this repro before we start anything, and write a repro specific claude.md

**Claude:** Read the full repo (DESCRIPTION, NAMESPACE, all of `R/`, `man/`, README.Rmd,
.gitignore, .Rbuildignore, scratch/1build_package.R), checked git state, and ran the
three exported functions under `pkgload::load_all()` against `ssddata::ccme_boron` /
`ccme_cadmium` to verify behaviour rather than infer it.

Assessment findings (verified by execution unless noted):

1. `hp_fun.fitdists()` calls `ssd_hp(x, conc = conc, ...)` without `proportion = TRUE`,
   so `est` returns **percentages (0-100)**, then `mutate(est = est, proportion = TRUE)`
   adds a useless logical column. The `proportion = TRUE` was placed in `mutate()` rather
   than passed to `ssd_hp()`. Downstream, `additive_hp()` feeds these percentages into
   `1 - prod(1 - p)`, producing negative nonsense:
   ```
   additive_hp(fits, fixed_conc = list(boron = c(1,5), cadmium = c(0.1,0.2)))
     boron cadmium additive_proportions
   1     1     0.1            -4.789272
   2     5     0.1           -38.379704
   ```
   `additive_hc()` is affected via the same path when `fixed_conc` is supplied.

2. `additive_hc()` errors in a clean session: `could not find function "arrange_all"`.
   `arrange_all`, `group_split` (additive_hc) and `bind_cols` (additive_hp) are used
   unqualified but absent from NAMESPACE; they only resolve if the user has attached
   dplyr/tidyverse. `starts_with` is likewise missing for the bnecfit paths.

3. NAMESPACE imports `bayesnec`, `brms`, `tibble`, `toxval` but DESCRIPTION does not
   list them in Imports -> R CMD check ERROR (not run; static comparison).

4. All three exported functions end on an assignment, so they return **invisibly**.

5. `additive_hp()` has an `ci = FALSE` argument that is unused and undocumented ->
   R CMD check WARNING.

6. Structural gaps: no `tests/` despite testthat in Suggests + edition 3; no `vignettes/`
   despite `VignetteBuilder: knitr`; no `.github/` workflows or `_pkgdown.yml` despite the
   pkgdown URL in DESCRIPTION; no LICENSE file; no NEWS.md; `man/figures/logo.png`
   referenced by README.Rmd is missing; `R/pedict_fun.R` filename typo.

7. Git: clean tree, local `main` is 1 commit ahead of `origin/main` (91e8a50 unpushed).

Wrote `prompts/` (this file) and `CLAUDE.md` at the repo root capturing package purpose,
the two-layer architecture (generic dispatch `hc_fun`/`hp_fun`/`predict_fun` over
`fitdists` and `bnecfit`, with `additive_*` on top), the Independent Action maths, the
dev workflow, and the verified issues above as a "known issues" section.

---

**User:** it is possible there were changes in ssdtools that cause the additive_hp to
return nonsense. But before we delve into that, lets do a clean up of all the things that
won't effect the resulting calculations, just the functionality.

**Claude:** Confirmed the user's hypothesis while running the suite: every `fitdists` call
emits `ssd_hp(proportion = FALSE) was deprecated in ssdtools 2.3.1`. ssdtools changed the
return scale from percentages to proportions; msPAF was never updated. Root cause recorded
in `CLAUDE.md` section 5; not fixed in this pass.

Asked two scope questions. User chose the full DESCRIPTION tidy (ssdtools -> Imports,
ssddata -> Suggests) and asked for a full characterisation test suite documenting existing
behaviour, with undesirable behaviour flagged.

Method: captured a golden baseline of all six exported functions on `ccme_boron` /
`ccme_cadmium` BEFORE touching anything (with dplyr attached, since `additive_hc()` could
not otherwise run), then re-verified after every change. All seven baselines stayed
`all.equal()`-identical at `tolerance = 1e-10` throughout.

Two equivalences verified empirically before relying on them:
* `arrange_all(.vars = cols)` silently ignores `.vars`; it is identical to
  `arrange(across(everything()))`.
* `na.omit()` on a list of data frames is `identical()` to its input — provably dead code.

Changes: DESCRIPTION declares all imported packages (was a check ERROR) and drops
`LazyData`/`VignetteBuilder`; missing `@importFrom` tags added so `additive_hc()` runs
without dplyr attached; `arrange_all` replaced; dead `na.omit()` removed; visible returns
restored on `additive_predict`/`additive_hc`; unused `ci` argument dropped; `ssd_hc` ->
`ssd_hp` import tag corrected; `predict_fun.bnecfit` self-referential default removed;
`R/pedict_fun.R` renamed via `git mv`; `utils::globalVariables()` added for NSE columns;
Rd `\link{}` package anchors fixed; `scratch/`, `prompts/`, `CLAUDE.md` added to
`.Rbuildignore` (the tarball had been 524 MB); `NEWS.md` added; broken `logo.png` reference
removed from README.Rmd and README.md re-rendered.

Also fixed line endings: edits had introduced CRLF into an all-LF repo
(`core.autocrlf = false`), producing whole-file diffs. Normalised back to LF, reducing the
diff from ~1000 changed lines to 145 insertions / 80 deletions.

Added `tests/testthat/` with 72 tests across six files plus `helper-fits.R`. Tests named
`CHARACTERISATION:` deliberately assert the known-wrong behaviour so the fix produces a
visible failure.

Final state: `devtools::test()` 72 pass / 0 fail / 0 warn. `R CMD check --as-cran`
0 errors, 1 warning (unavoidable: `toxval` is not on CRAN), 1 note (environment artefact).

---
