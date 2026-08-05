# CLAUDE.md — msPAF

Repo-specific instructions. Inherits from `C:/Rworking/CLAUDE.md`; only differences and
project-specific detail are recorded here.

---

## 1. What this package is

**Repo type:** R package (`usethis`/`devtools` structure). Not a research compendium.

**Remote:** `git@github.com:open-AIMS/msPAF.git` (branch `main`).

`msPAF` predicts joint toxicity of two or more contaminants and/or stressors using the
**Independent Action (Response Addition)** model — appropriate when stressors do not
interact and have different modes of action (de Zwart & Posthuma 2005). It implements the
methods of Negri et al. 2020, *Environmental Science & Technology* 54(2):1102-1110
(adjusting tropical marine water quality guideline values for elevated ocean temperature).

`ms` = multi-stressor (originally multi-substance); `PAF` = Potentially Affected Fraction.

The whole package rests on one equation, applied everywhere:

```r
additive_proportions <- 1 - apply(1 - prop_vals, MARGIN = 1, prod)
```

`prop_vals` must be **proportions on [0, 1]**, one column per stressor. Any code path that
lets percentages (0-100) reach this line silently produces garbage — see §5.

---

## 2. Architecture

Two layers. Keep the separation when adding features.

**Lower layer — S3 generics that normalise different model classes.** Each dispatches on
`fitdists` (ssdtools, maximum likelihood, model-averaged SSD) and `bnecfit` (bayesnec,
Bayesian HMC concentration-response). Adding support for a new model class means adding
methods here and nothing else.

| Generic | File | Meaning | `fitdists` method | `bnecfit` method |
|---|---|---|---|---|
| `hp_fun(x, conc)` | `R/hp_fun.R` | conc -> proportion affected | `ssdtools::ssd_hp()` | `brms::posterior_epred()` on `bayesnec::bnec_newdata()` |
| `hc_fun(x, proportion)` | `R/hc_fun.R` | proportion -> hazard conc | `ssdtools::ssd_hc()` | `toxval::ecx()` |
| `predict_fun(x, proportion)` | `R/pedict_fun.R` | as `hc_fun`, over a grid | `ssdtools::predict()` | delegates to `hc_fun()` |

For an SSD, "proportion" is the fraction of the **community** affected. For a
concentration-response fit, it is the proportional effect on the **endpoint relative to
control** — analogous to the `x` in `ECx`.

**Upper layer — user-facing additive functions**, each a named list of fits in, a data
frame out (one column per stressor plus `additive_proportions`).

| Function | File | Purpose |
|---|---|---|
| `additive_predict(x, proportion)` | `R/additive_predict.R` | Full response surface over a grid of proportions. |
| `additive_hc(x, proportion, ...)` | `R/additive_hc.R` | Additive hazard concentrations at target proportions. For >1 stressor these are **co-dependence curves, not points** — the function searches a grid and interpolates the zero-crossing of `(additive_proportions - p)/p` via `modelbased::zero_crossings()`. |
| `additive_hp(x, fixed_conc, expand)` | `R/additive_hp.R` | Additive proportion affected at given concentrations. `expand = TRUE` crosses all concentrations; `FALSE` treats them as paired combinations. |

`additive_hc()` is the most intricate function in the package. `fixed_prop` / `fixed_conc`
pin one or more stressors while the rest are solved for; `resolution` trades precision for
speed; `diff_error` (percent) is the tolerance for accepting a grid point as a valid HC.

**Documentation:** all `@param` tags live centrally in `R/params.R` and are pulled in with
`@inheritParams params`. Add new parameter docs there, not inline.

---

## 3. Dependencies

Installed and working as of 2026-08-05 (Windows R 4.5.1): ssdtools 2.4.0, ssddata 1.0.0,
bayesnec 2.1.3.1, brms 2.23.0, toxval 1.0.0, modelbased 0.13.0.

`toxval` and `bayesnec` are open-AIMS packages, not on CRAN — install from GitHub. This
is why `R CMD check --as-cran` always emits one unavoidable WARNING
("Strong dependencies not in mainstream repositories: toxval"). The package cannot go to
CRAN; treat that warning as expected.

`ssdtools` is in `Imports` only, so **`library(msPAF)` does not attach it**. Call
`library(ssdtools)` yourself for `ssd_fit_dists()`, `autoplot()`, `scale_colour_ssd()`.
`ssddata` is in `Suggests` — it is only used by the README and the tests. Every package
function used in `R/` must have an explicit `@importFrom` tag; nothing is on the search
path for free any more.

The `bnecfit` paths need `cmdstanr`:
```r
require(cmdstanr); set_cmdstan_path("C:/cmdstan"); options(brms.backend = "cmdstanr")
```

---

## 4. Workflow

No `air.toml` — **do not** run `air`. Match surrounding formatting by hand.

No GitHub Actions and no `_pkgdown.yml`. Checks are run manually;
`scratch/1build_package.R` is the working scratchpad of build commands (it is gitignored
and contains stale `bayesnec` leftovers — treat as a menu, not a script).

```r
roxygen2::roxygenise()                                   # after any roxygen change
devtools::test()                                         # 72 tests, ~1 min
devtools::install(build_vignettes = FALSE, quick = TRUE) # quick reinstall
rmarkdown::render("README.Rmd")                          # after editing README.Rmd
rcmdcheck::rcmdcheck(args = c("--no-manual", "--as-cran"), error_on = "never")
```

Baseline as of 2026-08-05: **0 errors, 1 warning, 1 note**. The warning is the
unavoidable `toxval` one above; the note is "unable to verify current time", an
environment artefact. Anything else is a regression you introduced.

`error_on = "warning"` is not usable here because of the `toxval` warning — check the
output rather than relying on the exit status.

**README exception to the global no-Rmd rule:** `README.md` is generated from
`README.Rmd` (`output: github_document`) — the standard R package idiom. Edit the `.Rmd`
and re-render; never edit `README.md` by hand. Quarto still applies to all *reporting*.

`scratch/` is gitignored working material (`.RData`, `.xlsx`, exploratory `.R`). Never put
package code there and never assume its contents are reproducible.

**Testing:** `tests/testthat/`, one file per source file, 72 tests. Shared fixtures live
in `helper-fits.R`: `test_fits()` memoises the `ccme_boron` / `ccme_cadmium` fits,
`fake_bnecfit()` gives a bare object for `bnecfit` error paths that abort before touching
a model, and `suppress_hp_deprecation()` muffles the ssdtools warning discussed below.
Guard every test that needs data with `skip_if_no_ssddata()`.

Tests named **`CHARACTERISATION:`** deliberately assert behaviour we believe is WRONG, so
that fixing it produces a visible, deliberate test failure rather than silence. Each one
carries a comment saying what it should become. Do not "fix" a failing CHARACTERISATION
test by adjusting the expectation without reading that comment — the failure is the point.

`bnecfit` paths need Stan and are slow; keep any real ones in `tests/local/` (not yet
created).

---

## 5. Known issues — open

### 1. THE bug: percentages leaking into the Independent Action equation

**Root cause is upstream.** ssdtools 2.3.1 deprecated `ssd_hp(proportion = FALSE)` and
changed the return scale from percentages (0-100) to proportions (0-1). `msPAF` was never
updated. `R/hp_fun.R` calls:

```r
ssd_hp(x, conc = conc, ...) |> mutate(est = est, proportion = TRUE)
```

`proportion = TRUE` was put inside `mutate()` instead of being passed to `ssd_hp()`, so it
creates a dead logical column while `est` stays on the 0-100 scale. Running any
`fitdists` path emits the ssdtools deprecation warning — that warning is the tell.

Two confirmed downstream consequences:

* `additive_hp()` returns large negative values, because `1 - prod(1 - p)` is fed
  percentages:
  ```
  additive_hp(fits, fixed_conc = list(boron = c(1,5), cadmium = c(0.1,0.2)))
    boron cadmium additive_proportions
  1     1     0.1            -4.789272
  ```
* `additive_hc(fixed_conc = )` **errors outright** with
  `` `proportion` must have values between 0 and 1 `` — the percentages exceed
  `predict()`'s domain. That whole branch is currently unusable.

The apparent fix is `ssd_hp(x, conc = conc, proportion = TRUE, ...)`, dropping the dead
`mutate()`. Before doing that, check `R/additive_hc.R:33` — it has a commented-out `/100`
suggesting someone previously compensated for the scale somewhere else. Verify no second
correction is now double-counting.

Locked in by the `CHARACTERISATION:` tests in `test-hp_fun.R`, `test-additive_hp.R` and
`test-additive_hc.R`. Those tests are **supposed to fail** when this is fixed.

### 2. Smaller open items

* No `vignettes/`. `VignetteBuilder` was removed from DESCRIPTION to keep the check clean
  — re-add `VignetteBuilder: knitr` when vignettes are written.
* No `.github/` workflows and no `_pkgdown.yml`. `URL:` now points at the GitHub repo
  because the pkgdown site 404s; point it back at
  `https://open-aims.github.io/msPAF/` once the site is built.
* No `tests/local/` for the Stan-backed `bnecfit` paths, so those methods are only
  covered by their error branches. `hc_fun.bnecfit()`, `hp_fun.bnecfit()` and
  `predict_fun.bnecfit()` have never been exercised by an automated test.
* `man/figures/logo.png` does not exist; the `<img>` was removed from `README.Rmd`
  rather than a logo being added.

### 3. Fixed in the 2026-08-05 cleanup — do not reintroduce

NAMESPACE/DESCRIPTION mismatch (was a check ERROR); `arrange_all`/`group_split`/
`bind_cols`/`starts_with` missing from NAMESPACE (made `additive_hc()` fail without dplyr
attached); invisible returns; the unused `ci` argument; the no-op `na.omit()`; the
`R/pedict_fun.R` filename typo; the self-referential `proportion = proportion` default;
`scratch/` missing from `.Rbuildignore` (the tarball was 524 MB). See `NEWS.md`.

Note `License: GPL-2` needs **no** `LICENSE` file — R ships the standard text. Only
`GPL-2 + file LICENSE` would require one.

---

## 6. Gotchas

- **Proportions vs percentages** is the recurring failure mode in this codebase, and the
  cause of the one open bug. `toxval::ecx()` takes `ecx_val` on a **0-100** scale, so
  `hc_fun.bnecfit()` correctly multiplies by 100 on the way in and divides by 100 on the
  way out — that is the pattern to copy. Whenever you touch a boundary between packages,
  state the scale in a comment.
- Line endings are **LF** throughout, with `core.autocrlf = false` — so LF is what gets
  committed. Writing CRLF from a Windows editor produces a whole-file diff. There is no
  `.gitattributes` to enforce this.
- `ssd_hc()` historically rejected duplicate concentrations; a workaround for this is in
  the history (commit 91e8a50). Check before reintroducing deduplication.
- `x` must always be a **named** list — names become the output column names and drive the
  `fixed_prop`/`fixed_conc` matching in `additive_hc()`.
- The `bnecfit` branch of `hp_fun()` requires `length(conc) >= 2`.
