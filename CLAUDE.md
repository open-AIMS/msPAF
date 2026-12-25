# CLAUDE.md — msPAF

Repo-specific instructions. Inherits from `C:/Rworking/CLAUDE.md`; only differences and
project-specific detail are recorded here.

---

## 1. What this package is

**Repo type:** R package (`usethis`/`devtools` structure). Not a research compendium.

**Remote:** `git@github.com:open-AIMS/msPAF.git` (branch `main`).

`msPAF` predicts joint toxicity of two or more contaminants and/or stressors with either
of the two mixture models of de Zwart & Posthuma 2005, chosen by the `model` argument of
every additive function. It implements the methods of Negri et al. 2020, *Environmental
Science & Technology* 54(2):1102-1110 (adjusting tropical marine water quality guideline
values for elevated ocean temperature), which combine one contaminant with temperature and
so use Independent Action only.

`ms` = multi-stressor (originally multi-substance); `PAF` = Potentially Affected Fraction.

Independent Action, or response addition, is `model = "ia"` and the default. It applies
where the stressors do not interact and act by different modes of action:

```r
additive_proportions <- -expm1(rowSums(log1p(-prop_vals)))
```

`prop_vals` must be **proportions on [0, 1]**, one column per stressor. Any code path that
lets percentages (0-100) reach this line silently produces garbage; that was the fault
fixed under #1 (see §5). The `expm1`/`log1p` form keeps its significant figures at small
proportions, which the earlier `1 - apply(1 - prop_vals, 1, prod)` did not.

Concentration addition is `model = "ca"` and applies where the stressors share a mode of
action. It is equal-effect toxic units: at a proportion affected `p` the joint
concentrations are those satisfying `sum(C_i / HC_p,i) = 1`, each `HC_p,i` coming from that
stressor's own fit through `hc_fun()` at the `p` being solved for. It is **not** the pooled
form, which scales every concentration by one reference potency and reads the proportion
off a single distribution; that is the shared-slope special case, and a model-averaged
`fitdists` has no single slope (#48). Because every `HC_p,i` is a quantile of its own
model-averaged distribution, `additive_hp(model = "ca")` inverts
`additive_hc(model = "ca")` by construction. Do not introduce a reference potency, an HC50
scaling, or any step that reads a proportion off one stressor's distribution for another.
`sum(C_i / HC_p,i)` decreases strictly in `p`, which is what makes `stats::uniroot()` safe.
Concentration addition needs a concentration scale on which zero means absence, so it does
not apply to temperature in degrees; nothing in a fitted object reveals its units, so this
is documented rather than checked.

---

## 2. Architecture

Two layers. Keep the separation when adding features.

**Lower layer — S3 generics that normalise different model classes.** Each dispatches on
`fitdists` (ssdtools, maximum likelihood, model-averaged SSD) and on four
concentration-response classes: `bnecfit` (bayesnec, Bayesian HMC), `drc` (`drc::drm()`),
`glm` (`stats::glm()`) and `brmsfit` (brms). Adding support for a new model class means
adding methods here and nothing else.

| Generic | File | Meaning | `fitdists` method | `bnecfit`, `drc`, `glm`, `brmsfit` methods |
|---|---|---|---|---|
| `hp_fun(x, conc)` | `R/hp_fun.R` | conc -> proportion affected | `ssdtools::ssd_hp()` | `toxval::effect_at()`, through `hp_toxval()` |
| `hc_fun(x, proportion)` | `R/hc_fun.R` | proportion -> hazard conc | `ssdtools::ssd_hc()` | `toxval::ecx()`, through `hc_toxval()` |
| `predict_fun(x, proportion)` | `R/predict_fun.R` | as `hc_fun`, over a grid | `ssdtools::predict()` | delegates to `hc_fun()` |
| `hp_draws()`, `hc_draws()` | `R/draws.R` | draws by concentration or proportion | `samples = TRUE` | `draws = TRUE` in posterior or bootstrap order |

Both directions of every concentration-response class come from toxval (decided in #18), so
all four classes share toxval's definition of effect and its per-realisation controls and
spans. The methods are thin: the `bnecfit` ones call `chk_bnec_class()` first, the `drc` and
`glm` ones pass `seed = 1` unless another is given, and the `glm` and `brmsfit` ones take
`x_var` from `fitted_x_var()`. `is_toxval_fit()` names the four classes for code above the
dispatch layer.

For an SSD, "proportion" is the fraction of the **community** affected. For a
concentration-response fit, it is the proportional effect on the **endpoint relative to
control** — analogous to the `x` in `ECx`.

**Upper layer — user-facing additive functions**, each a named list of fits in, a data
frame out.

`expand_stressor_levels()` expands grouped and joint bayesnec fits before
matching fixed values. `stressor_metric()` selects unpooled toxval rows by level.
Pass `stressor_groups()` the expanded fits in the same order as the matrices
going to `pair_draws()`, which permutes the levels of one joint fit by the same
index. Separately fitted levels are permuted independently and may have
different draw counts.

| Function | File | Purpose |
|---|---|---|
| `additive_predict(x, proportion, ..., model)` | `R/additive_predict.R` | Full response surface over a grid of proportions. Under `"ca"` the joint proportion is interpolated on one grid of 200 proportions, because solving 9,801 crossed rows exactly would take hours. |
| `additive_hc(x, proportion, ..., model)` | `R/additive_hc.R` | Additive hazard concentrations at target proportions. For >1 stressor these are **co-dependence curves, not points** — under `"ia"` the function searches a grid and interpolates the zero-crossing of `(additive_proportions - p)/p` by linear interpolation, then appends each curve's exact axis points. Under `"ca"` there is no search: the fixed stressors' toxic units are subtracted from 1 and the remainder divided among the free stressors, so each axis point is one of the divisions and `n_prop` sets how many points are returned rather than the precision. |
| `additive_hp(x, fixed_conc, expand, ..., fixed_prop, model)` | `R/additive_hp.R` | Additive proportion affected with each stressor fixed by concentration or proportion. `expand = TRUE` crosses all fixed values. `FALSE` pairs them elementwise. Under `"ca"` each scenario is one `stats::uniroot()` solve and `hp_fun()` is not called. |
| `additive_contribution(x, fixed_conc, expand, ..., fixed_prop, model, method)` | `R/additive_contribution.R` | Relative (percentage) and absolute contributions to the additive proportion affected, with one row per scenario and stressor. `method` is `"proportional"` (default) or `"log"`, and is refused under `"ca"`, where each share is the stressor's toxic unit. |

With `ci = TRUE`, `additive_hp()` adds joint effect limits, `additive_predict()`
adds concentration limits, and `additive_hc()` adds concentration limits with one
free stressor. Estimated concentrations for fixed proportions also receive limits.
The suffixes are `_lcl` and `_ucl`. Contributions have no intervals. Under
`"ca"`, `additive_hp()` solves the crossing of one toxic unit within each draw on
one grid of 200 proportions spanning `ca_proportion_range`, built by
`ca_draw_grid()` and read by `ca_cross()`, which the point estimate also uses.
A draw that crosses outside the grid is held at the bound it fell outside, and a
stressor fixed by proportion contributes its own drawn concentration, so the
limits separate from the estimate even where every stressor is fixed by
proportion (#60). Do not narrow that grid to the scenarios: 200 points over the
whole range sit within 1.3e-05 of `uniroot()` in relative terms, and `hc_draws()`
costs 8.3 s at 50 proportions against 16.9 s at 200 for one `ssddata` SSD, so
narrowing buys precision nothing needs.

`additive_hc()` is the most intricate function in the package. `fixed_prop` / `fixed_conc`
pin one or more stressors while the rest are solved for; `n_prop` (the number of
proportions searched per free stressor) trades precision for speed; `diff_error` (percent) is the tolerance for accepting a grid point as a valid HC.

**Documentation:** all `@param` tags live centrally in `R/params.R` and are pulled in with
`@inheritParams`. Add new parameter docs there, not inline. Two blocks are defined there:
`params`, whose `x` is the additive functions' named list of fits, and `params_dispatch`,
whose `x` is the single fit `hp_fun()`, `hc_fun()` and `predict_fun()` take. Those three
tag `@inheritParams params_dispatch` **above** `@inheritParams params`, because roxygen2
fills a parameter from the first tag that supplies it; reversing the two lines silently
documents `x` as a named list again.

---

## 3. Dependencies

Installed and working as of 2026-12-07 (Windows R 4.5.1): ssdtools 2.7.0, ssddata 2.0.0.9000,
brms 2.23.0. The stored test values were
unchanged by the move from ssdtools 2.4.0 and ssddata 1.0.0.

msPAF requires toxval 2.0.0.9000 and bayesnec 3.0.0 on every branch, `dev` and `main`
included, since PR #66 merged `predev` into `dev`, and is developed against the
`predev` branches of both. toxval `main` and the tag `v2.0.0` are also 2.0.0 and lack
`effect_at()`, so the `.9000` suffix, set on toxval `predev` at `ba7cda8`, is what the
version requirement tests (#50). The tests were last run on 2026-12-24 against toxval
`644fb4c` (2.0.0.9000) and bayesnec `9941db3` (3.0.0), with chk 0.11.0 and drc 3.0.1:
971 passed, 0 failed, 0 skipped. These are installed
in a separate library, `mspaf-predev-lib` beside the user library under
`%LOCALAPPDATA%/R/`, which must come first on the library path: set `R_LIBS` to it in the
same shell command as `Rscript`, or call `.libPaths()` with it first in an R session.
The user library still contains toxval 1.0.0, which no longer satisfies the requirement, so
every branch is run from `mspaf-predev-lib` until toxval there is upgraded.
DESCRIPTION has `Remotes: open-AIMS/toxval@predev, open-AIMS/bayesnec@predev`,
so `pak` and `remotes` install the branches the package is developed against. Without the
`@predev`, they install toxval's default branch, `main`, which lacks functions msPAF
needs, such as `effect_at()` (toxval#153). bayesnec is listed because toxval has it
only in Suggests, so its own `Remotes` entry for bayesnec is not followed. When `predev` is
merged into `dev` or `main`, point `Remotes` at the tags `open-AIMS/toxval@v2.1.0` and
`open-AIMS/bayesnec@v3.0.0`, never at branches; the version scheme and the order of steps
are on #50. The check lists `Remotes` as an unknown field inside the same WARNING as the
toxval dependency.

`toxval` and `bayesnec` are open-AIMS packages, not on CRAN — install from GitHub. This
is why `R CMD check --as-cran` always emits one unavoidable WARNING
("Strong dependencies not in mainstream repositories: toxval"). The package cannot go to
CRAN; treat that warning as expected.

bayesnec, brms and drc are in `Suggests`. msPAF calls none of them: toxval does, for a fit
of their class, and a user holding such a fit has the package installed. The tests use
`bayesnec::manec_example` and `drc::ryegrass`. drc is installed in the user library, not in
`mspaf-predev-lib`, and is found there through the library path.

`ssdtools` is in `Imports` only, so **`library(msPAF)` does not attach it**. Call
`library(ssdtools)` yourself for `ssd_fit_dists()`, `autoplot()`, `scale_colour_ssd()`.
`ssddata` is in `Suggests` — it is only used by the README and the tests. Every package
function used in `R/` must have an explicit `@importFrom` tag; nothing is on the search
path for free any more.

Fitting a new `bnecfit` model needs `cmdstanr`. Predicting from a fitted one does not, so
the tests run without Stan. Point cmdstanr at a working CmdStan installation before fitting.
```r
cmdstanr::set_cmdstan_path()
options(brms.backend = "cmdstanr")
```

---

## 4. Workflow

No `air.toml` — **do not** run `air`. Match surrounding formatting by hand.

`.github/workflows/pkgdown.yaml` is the only GitHub Action: it builds the pkgdown site
from `_pkgdown.yml` on a push to `main` or `dev` and on a pull request into `main`, `dev`
or `predev`, and publishes from `main` to the root of the site and from `dev` to `/dev/`.
R CMD check still runs manually; `scratch/1build_package.R` is the working scratchpad of
build commands (it is gitignored and contains stale `bayesnec` leftovers — treat as a
menu, not a script).

The vignettes are Quarto documents (`VignetteBuilder: quarto`, `quarto` in Suggests), so
`R CMD build`, `R CMD check` and `pkgdown::build_site()` need the Quarto command line
installed as well as the `quarto` R package; the workflow installs it with
`quarto-dev/quarto-actions/setup@v2`. Quarto numbers figures and resolves
`@fig-label` cross-references, which neither `rmarkdown::html_vignette` nor pkgdown does,
and it is what CLAUDE.md section 12 assumes for a figure citation. Render one on its own
with `quarto render vignettes/<name>.qmd --to html`, which writes the `.html` beside the
`.qmd`; delete it afterwards. A website or vignette preview for RF goes in
`scratch/vignette_preview/` with the render date appended to the file's own name.

```r
roxygen2::roxygenise()                                   # after any roxygen change
devtools::test()                                         # allow several minutes for the fitted models
devtools::install(build_vignettes = FALSE, quick = TRUE) # quick reinstall
rmarkdown::render("README.Rmd")                          # after editing README.Rmd
rcmdcheck::rcmdcheck(args = c("--no-manual", "--as-cran"), error_on = "never")
```

Baseline as of 2026-12-22 on `predev`: **0 errors, 1 warning, 0 notes**. The warning is
the unavoidable `toxval` one above, and since #50 set the version to 1.0.0.9000 it also
lists "New submission" and "Version contains large components (1.0.0.9000)" inside the
same WARNING. Both follow from the `.9000` development suffix and neither is a defect. A
note "unable to verify current time" appears on some runs and is an environment artefact.
Anything else is a regression you introduced.

`error_on = "warning"` is not usable here because of the `toxval` warning — check the
output rather than relying on the exit status.

**Branches.** `main` holds the released package and changes only when `dev` is merged
into it at a release. `dev` is the integration branch for corrections: a pull request that
fixes a defect, adds or repairs tests, or corrects documentation targets `dev`. `predev` is
branched from `dev` and takes substantive new features, such as uncertainty propagation,
the contribution function or `drc` support; a feature pull request targets `predev`. Merge
`dev` into `predev` after each fix lands, so that features are built on corrected code, and
merge `predev` into `dev` when a set of features is ready. Branch new work from the branch
its pull request will target, after `git fetch origin dev` (or `predev`); this replaces the
global instruction to fetch `main`. A change confined to `ROADMAP.md` or to this file
records the state of the work rather than changing the package, so commit it straight to
`dev` or `predev` and push, without a pull request. Everything else goes through one,
`notes/` and `NEWS.md` included.

**README exception to the global no-Rmd rule:** `README.md` is generated from
`README.Rmd` (`output: github_document`) — the standard R package idiom. Edit the `.Rmd`
and re-render; never edit `README.md` by hand. Quarto still applies to all *reporting*.

`scratch/` is gitignored working material (`.RData`, `.xlsx`, exploratory `.R`). Never put
package code there and never assume its contents are reproducible.

`notes/` is tracked, build-ignored material for a future FAQ and vignettes: explainers of
package behaviour written during reviews, one folder per topic with the script that
produced its numbers. Add each new topic to the table in `notes/README.md`, with the
package versions it was computed with.

**Testing:** `tests/testthat/` includes separate draw and interval tests. Shared fixtures
live in `helper-fits.R`:

* `test_fits()` memoises the `ccme_boron` / `ccme_cadmium` fits; `test_fits3()` adds
  `ccme_chloride`. Guard these tests with `skip_if_no_ssddata()`.
* `aims_fits()` memoises the marine aluminium, gallium and molybdenum SSDs with
  non-default `ssd_fit_dists()` settings. These settings exclude `lnorm_lnorm` for
  aluminium and change its HC10. Guard with `skip_if_no_ssddata()`.
* `ssd_prop()` is `ssd_hp(proportion = TRUE)`, for checking results independently of
  `hp_fun()`.
* `bnec_fits()` memoises `bayesnec::manec_example` (a fitted `bayesmanecfit` shipped with
  bayesnec), its `nec4param` and `ecx4param` models from `pull_out()`, and the observed
  concentration range. Guard with `skip_if_no_bayesnec()`. Prefer the single models:
  `hc_fun()` on the model average draws at random (set a seed) and takes about 5 s a call.
  Under bayesnec 3.0.0 each equation has 2,400 draws, and `toxval::ecx()` takes about
  0.2 s per proportion on one, so `additive_hc()` tests on these fits use an `n_prop`
  of 10. To censor a hazard concentration, pass `x_range = c(x_range[1], 1.52)`: the
  `nec4param` EC10, EC20 and EC50 are about 1.50, 1.54 and 1.67.
  `toxval::effect_at()` takes about 3 s on one of the single models and about 17 s on the
  model average, so `hp_fun()` tests call the model average only where they must.
* `species_a_fits()` memoises two continuous-response fits and their observed
  concentration ranges. `data-raw/continuous_fixtures.R` fits each contaminant with
  the single equation that received at least 0.97 of the weight when `nec4param` and
  `ecx4param` were fitted together. Contaminant A uses `nec4param` and B uses `ecx4param`.
  Both use a gaussian family with left censoring at zero. Guard with
  `skip_if_no_bayesnec()`.
* `species_b_fits()` memoises two binomial survival fits in `tests/testthat/fixtures/`,
  generated by `data-raw/binomial_fixtures.R`. The simulated case studies are two species
  each exposed to contaminants A and B: `species_a_continuous.csv` (a continuous response)
  and `species_b_binomial.csv` (survival). Combine contaminants only within one species.
  For species B, contaminant A uses `ecx4param` because its `nec4param` fit has two
  threshold modes and fails to converge, and contaminant B uses a model average of
  `nec4param` and `ecx4param`. The helper also returns both single models from
  contaminant B (`nec`, `ecx`) and the observed concentration range of each contaminant. Guard with
  `skip_if_no_bayesnec()`.
* `fake_bnecfit()` gives a bare object for `bnecfit` error paths that abort before
  touching a model. `mock_effect()` builds a result in the shape `toxval::effect_at()`
  returns, for tests that mock it.
* `drc_fit()` memoises `drc::drm(rootl ~ conc, data = drc::ryegrass, fct = drc::LL.4())`
  (guard with `skip_if_no_drc()`), and `glm_fit()` a binomial `glm` of survival on an
  inline data frame. A call on either takes about 1 s with toxval's 1,000 bootstrap replicates.

Where a fix will change how many points `additive_hc()` returns, test the result against
Independent Action recomputed with `ssd_prop()` rather than against a stored row count.

Tests named **`CHARACTERISATION:`** deliberately assert behaviour we believe is WRONG, so
that fixing it produces a visible, deliberate test failure rather than silence. Each one
carries a comment saying what it should become. Do not "fix" a failing CHARACTERISATION
test by adjusting the expectation without reading that comment — the failure is the point.

The binomial fixtures exercise the `bnecfit` path through toxval, which predicts at one
trial. The binomial `glm` fixture exercises toxval's `glm` method.

---

## 5. Known issues — open

All open work is tracked as GitHub issues on
[open-AIMS/msPAF](https://github.com/open-AIMS/msPAF/issues). **`ROADMAP.md` at the repo
root sequences them by dependency and risk** — read it before starting any of them, in
particular the golden-value collision table.

### 1. Remaining toxval 2.0.0 work

`hc_fun.bnecfit()` was rewritten for toxval 2.0.0 on `predev` (#27), and PR #66 merged that
work into `dev`, so every branch now runs against toxval 2.0.0.9000. These points remain
open:

* toxval's warning about censored draws has no condition class, so
  `muffle_toxval_censoring()` matches its text, in both the `predev` and the `main`
  (`v2.0.0`) wording. Replace the match with a class check if toxval adds one.
* toxval documents that realisation `k` of `effect_at(draws = TRUE)` is realisation `k` of
  `ecx(draws = TRUE)` for the same model, prediction arguments and `seed`. Uncertainty
  propagation (#16) depends on it. `test-draws.R` checks the inverse predictions by draw.
* A `bnecfit` whose curve levels off well above zero has not been run under toxval 2.0.0.
  Both binomial fixtures fall to a lower asymptote near 0.01.
* `toxval::ecx()` finds an ECx by interpolating on a grid of `resolution` concentrations
  (500 by default) across the evaluated range. For a `nec4param` fit, a small ECx falls
  up to one grid step below the threshold, so `hp_fun()` does not return the proportion
  it came from below about 0.02 (toxval#40, which proposes exact inversion).
  `additive_hc()` inherits the error. A finer grid, passed as `resolution` through `...`,
  reduces it and takes longer. One `CHARACTERISATION:` test in `test-hp_fun.R` records the
  behaviour on the default grid.

### 2. Smaller open items

* `vignettes/` contains `getting-started.qmd`, `mixture-models.qmd` and
  `species-sensitivity-distributions.qmd`, in that order on the site, with their citations
  in `vignettes/mspaf.bib`. **The set is divided by class of fitted object, not by mixture
  model.** Getting started is an orientation page with no worked example: installation,
  the mixture models, the classes accepted and the additive functions. Mixture models is
  the concepts page and fits nothing: what each model assumes, how a mixture is assigned
  to one of them, and why neither gives the larger joint proportion in general. Species
  sensitivity distributions is the one worked page for `fitdists` objects, under both
  models, with boron and cadmium for different modes of action and the photosystem II
  herbicides for a shared one. A worked page for the concentration-response classes joins
  it when bayesnec 3.0.0 and toxval 2.1.0 are released; do not re-divide the set by model.
  Those that remain are the co-dependence curves (#14), and the two that fit `bnecfit`
  models from `bayesnec` data, which need the precompilation that bayesnec uses.
  `VignetteBuilder: quarto` is in DESCRIPTION and the check is still clean.
* `_pkgdown.yml` groups the reference as the two layers of section 2, and
  `.github/workflows/pkgdown.yaml` builds the site. GitHub Pages must be enabled on the
  repository before anything is published, which is RF's action; `URL:` still points at
  the GitHub repo and is pointed at `https://open-aims.github.io/msPAF/` once the site
  is live.
* `man/figures/logo.png` does not exist; the `<img>` was removed from `README.Rmd`
  rather than a logo being added.

### 3. Fixed — do not reintroduce

`hp_fun.fitdists()` must pass `proportion = TRUE` to `ssd_hp()`. ssdtools 2.3.1 changed the
default scale to percentages, and placing `proportion = TRUE` inside a `mutate()` instead
left `est` on 0-100, so `additive_hp()` returned negative values and
`additive_hc(fixed_conc = )` aborted (#1, #2, #3, fixed 2026-12-07). The ssdtools deprecation
warning about `proportion` was the sign of it. `fixed_prop` and `fixed_conc` are now
resolved by the shared helper `fixed_values()` in `R/fixed_values.R`, used by
`additive_hc()` and `additive_hp()`; the `mapply()` merge that #3 broke no longer exists.

Fixed in the 2026-08-05 cleanup:

NAMESPACE/DESCRIPTION mismatch (was a check ERROR); `arrange_all`/`group_split`/
`bind_cols`/`starts_with` missing from NAMESPACE (made `additive_hc()` fail without dplyr
attached); invisible returns; the unused `ci` argument; the no-op `na.omit()`; the
`R/pedict_fun.R` filename typo; the self-referential `proportion = proportion` default;
`scratch/` missing from `.Rbuildignore` (the tarball was 524 MB). See `NEWS.md`.

Note `License: GPL-2` needs **no** `LICENSE` file — R ships the standard text. Only
`GPL-2 + file LICENSE` would require one.

---

## 6. Gotchas

- `pair_draws()` permutes rows independently for each fitted object before
  truncation. SSD samples are grouped by distribution, and separately fitted
  bootstrap models can use identical random numbers under toxval's default seed
  in msPAF. Preserve row order across all predictions for a given draw.

- **Proportions vs percentages** is the recurring failure mode in this codebase (#1).
  toxval 2.0.0's `ecx()` takes `proportion` on **[0, 1]**, and `effect_at()` returns
  effects on the same scale; `hc_toxval()` and `hp_toxval()` pass both unconverted. toxval 1.0.0 took `ecx_val` on **0-100**; `ecx_val` is deprecated and
  accepts only one number. Whenever you touch a boundary between packages, state the
  scale in a comment.
- A censored concentration-response hazard concentration (above the highest concentration
  evaluated) is `Inf` in msPAF. `toxval::ecx()` returns it as that highest concentration,
  or `NA` where every draw is censored, so `hc_toxval()` reads censoring from the `draws`
  column, where a censored draw is `Inf`. Do not read toxval's `censored` column, which
  toxval `main` lacks. `additive_hc()` keeps `Inf` rows in its grid and relies on
  `crossing_points()` not to interpolate across them; dropping them would let it
  interpolate between the rows on either side of a censored row.
- `hc_fun()` and `hp_fun()` pass msPAF's `type = "relative"` to toxval as `"range"`, the
  span from the control to the lowest response over the concentrations evaluated. toxval's
  own `"relative"` is the span to the fitted asymptote. Because `"range"` needs no
  asymptote, both effect types also work on a hurdle fit's combined curve, where bayesnec
  refuses its own `type = "relative"`.
- A `bayesnechurdlefit` from `bnec_hurdle()` is one stressor in two parts, not several
  stressors, and msPAF reads only its combined endpoint. `hurdle_which()` in `R/hc_fun.R`
  adds `which = "combined"` to every toxval call on such a fit, including the range probe in
  `toxval_range()` and the draw path through `toxval_draw_args()`, and refuses a `which`
  from the caller, because the forward and inverse calculations must measure the same
  endpoint. Keep `which` in the `keep` vector of `toxval_range()` or the probe reads a
  different curve from the metric. To use one part, supply `fit$growth` or `fit$survival`,
  each an ordinary `bayesnecfit` or `bayesmanecfit` (#41). `chk_bnec_class()` still refuses
  `bayesnecgroupfit` and `bayesnecjointfit`, which hold the curves of several stressors.
- `additive_hc()`'s own grid argument is `n_prop`, so `resolution` in its `...` is passed to
  `toxval::ecx()` and `toxval::effect_at()` as in the other functions. It refuses
  `resolution` when no fit uses toxval, and warns when it is below toxval's default,
  because before the rename `resolution` meant the number of proportions.
- The additive functions refuse a list that mixes SSDs with concentration-response fits
  (`check_one_level()`). An SSD's proportion is the fraction of species affected and a
  concentration-response fit's is the effect on one species' endpoint, so Independent
  Action between them has no meaning. Tests that need two classes pair `drc_fit()` with
  `glm_fit()`, or two `bnecfit`s.
- The additive functions pass `...` to the method for every stressor. `ssdtools::ssd_hc()`,
  `ssd_hp()` and toxval's `bayesnec` methods refuse unknown arguments, so `seed` and
  `n_boot` cannot be passed in a list that mixes `bnecfit` with `drc` or `glm` fits; the
  `drc`/`glm` default seed and `fitted_x_var()` are what let such a list run.
- `toxval::effect_at()` returns `NA` both below the control concentration and above the
  highest concentration evaluated, and does not say which. `hp_toxval()` reads the range
  from a two-point `toxval::toxval_predict()` only when an `NA` appears, sets the effect
  below the control to 0 and warns about the rest.
- Line endings are **LF** throughout, with `core.autocrlf = false` — so LF is what gets
  committed. Writing CRLF from a Windows editor produces a whole-file diff. There is no
  `.gitattributes` to enforce this.
- `ssd_hc()` historically rejected duplicate concentrations; a workaround for this is in
  the history (commit 91e8a50). Check before reintroducing deduplication.
- `x` must always be a **named** list — names become the output column names and drive the
  `fixed_prop`/`fixed_conc` matching in `additive_hc()`.
- `hp_fun()` returns one row per input concentration, in input order and including
  duplicates, for every fit class (#13).
- `additive_hc()` groups grid rows into slices by prediction index, not by concentration
  value, so that distinct predictions at equal concentrations stay separate, and it does not
  interpolate across a missing or non-finite prediction (#4, #7).
- A stressor named in neither `fixed_prop` nor `fixed_conc` is *free*: `additive_hc()`
  solves for its concentration. With two or more free stressors, `additive_hc()` appends
  one axis point per free stressor and combination of fixed values, with the other free
  stressors at concentration 0, and orders each target's rows from axis to axis (#19).
  The axis points assume zero represents absence in the fitted units. Keep only positive
  concentrations in each column plotted on a log scale.
- `hp_fun()` on a concentration-response fit is bounded to [0, 1], with a warning only
  when the median effect exceeds 1 under `type = "absolute"`, which means a predicted
  response below zero (#6). Tests on the gaussian `nec4param` example stay below a
  concentration of about 1.9 unless they test that warning.
