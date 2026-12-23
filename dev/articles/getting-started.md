# Getting started

## `msPAF`

Water quality guideline values are derived for one contaminant at a
time, while the species they protect are usually exposed to several
contaminants and other stressors together, so the proportion of a
community affected in the field may be greater than the value derived
for any single contaminant suggests ([Zwart and Posthuma
2005](#ref-dezwart2005); [Negri et al. 2020](#ref-negri2020)). `msPAF`
estimates that joint proportion from species sensitivity distributions,
or from concentration–response curves, that have already been fitted,
one for each stressor. Following Negri et al. ([2020](#ref-negri2020)),
`ms` refers to multi-stressor (originally multi-substance), and `PAF` to
the potentially affected fraction (the proportion of a community
expected to be affected at a given concentration).

Here we cover installing the package, the mixture models it uses to
combine stressors, the classes of fitted object it accepts, and the
functions that return each additive quantity. The [Mixture
models](https://open-aims.github.io/msPAF/dev/articles/mixture-models.md)
vignette then gives what each model assumes and how a mixture is
assigned to one of them, and the [Species sensitivity
distributions](https://open-aims.github.io/msPAF/dev/articles/species-sensitivity-distributions.md)
vignette works through the additive functions under both models on
distributions fitted with `ssdtools`.

## Installation

`msPAF` is available from GitHub and not from CRAN, because its
dependency `toxval` is also an open-AIMS package and a CRAN submission
may not depend on one that is unavailable there. The `Remotes` field of
its `DESCRIPTION` file names the branches that `toxval` and `bayesnec`
are installed from, so `remotes` and `pak` obtain both with the package.

``` r

if (!requireNamespace("remotes")) {
  install.packages("remotes")
}
remotes::install_github("open-aims/msPAF")
```

`ssdtools` is on CRAN (`install.packages("ssdtools")`), and `msPAF`
imports it without attaching it, so
[`library(ssdtools)`](https://github.com/bcgov/ssdtools) is needed for
the `ssdtools` functions used in the other vignettes
(e.g. [`ssd_fit_dists()`](https://bcgov.github.io/ssdtools/reference/ssd_fit_dists.html),
[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
and
[`scale_colour_ssd()`](https://bcgov.github.io/ssdtools/reference/scale_colour_ssd.html)).
Fitting a new concentration–response model with `bayesnec` needs a
working CmdStan installation through the `cmdstanr` package, although
estimating from a fit that has already been made does not, so a stored
fit can be supplied to `msPAF` on a machine with no Stan installation.

## The mixture models

The additive functions combine the stressors supplied to them by a
mixture model of de Zwart and Posthuma ([2005](#ref-dezwart2005)),
selected with the `model` argument. Independent Action, or response
addition (`model = "ia"`, the default), multiplies the unaffected
fractions of the stressors, and applies where they do not interact and
act by different modes of action. Concentration addition
(`model = "ca"`) sums their toxic units (the concentration of a stressor
as a fraction of the concentration at which it would affect a given
proportion by itself), and applies where the stressors share a mode of
action.

Which model applies is a judgement about the stressors and not about the
fitted objects, and `msPAF` does not test either condition, so a call
made under the wrong model returns a joint effect with no warning. The
[Mixture
models](https://open-aims.github.io/msPAF/dev/articles/mixture-models.md)
vignette gives what each model assumes, how a mixture spanning several
modes of action is assigned to them, and why neither model gives the
larger joint proportion affected in general.

## The classes of fitted object accepted

`msPAF` combines fitted objects and fits nothing itself, so each
stressor is supplied as a fit made with the package appropriate to its
data.

| Class | Fitted by | Kind of fit |
|----|----|----|
| `fitdists` | [`ssdtools::ssd_fit_dists()`](https://bcgov.github.io/ssdtools/reference/ssd_fit_dists.html) | species sensitivity distribution |
| `bnecfit` | [`bayesnec::bnec()`](https://open-aims.github.io/bayesnec/reference/bnec.html) | concentration–response curve |
| `drc` | [`drc::drm()`](https://rdrr.io/pkg/drc/man/drm.html) | concentration–response curve |
| `glm` | [`stats::glm()`](https://rdrr.io/r/stats/glm.html) | concentration–response curve |
| `brmsfit` | [`brms::brm()`](https://paulbuerkner.com/brms/reference/brm.html) | concentration–response curve |

For a species sensitivity distribution, a proportion is the fraction of
the community expected to be affected, which is what a hazard
concentration such as an HC5 is derived from ([Thorley et al.
2025](#ref-thorley2025); [Fox et al. 2021](#ref-fox2021)). For a
concentration–response fit it is the proportional effect on the endpoint
of one species relative to the control, analogous to the `x` in an
`ECx`. Because these are different quantities, the additive functions
refuse a list that mixes a species sensitivity distribution with a
concentration–response fit, and a mixture of stressors measured on more
than one species is estimated within each species separately.

The four concentration–response classes are reached through `toxval`,
which supplies both directions of the curve
([`toxval::ecx()`](https://open-aims.github.io/toxval/reference/ecx.html)
for a concentration and
[`toxval::effect_at()`](https://open-aims.github.io/toxval/reference/effect_at.html)
for an effect), so one definition of an effect applies to all of them
and arguments passed through `...` reach each of them alike. Supporting
a new class means adding methods to the dispatch layer, whose generics
([`hp_fun()`](https://open-aims.github.io/msPAF/dev/reference/hp_fun.md),
[`hc_fun()`](https://open-aims.github.io/msPAF/dev/reference/hc_fun.md)
and
[`predict_fun()`](https://open-aims.github.io/msPAF/dev/reference/predict_fun.md))
normalise a fitted object for everything above them, and nothing else.

``` r

fits <- list(boron = boron_fit, cadmium = cadmium_fit)
```

The list supplied to an additive function must be named, as in the call
above, because the names become the stressor columns of the output and
are what `fixed_conc` and `fixed_prop` match a value to.

## The additive functions

Each additive function takes the named list of fits, applies the mixture
model given by `model`, and returns a data frame with one row for each
scenario estimated.

| Function | Returns |
|----|----|
| [`additive_hp()`](https://open-aims.github.io/msPAF/dev/reference/additive_hp.md) | the joint proportion affected, with each stressor fixed by concentration or by proportion |
| [`additive_hc()`](https://open-aims.github.io/msPAF/dev/reference/additive_hc.md) | the concentrations meeting a target joint proportion, which for two or more stressors is a co-dependence curve |
| [`additive_predict()`](https://open-aims.github.io/msPAF/dev/reference/additive_predict.md) | the joint proportion affected over a grid crossing the proportions of each stressor |
| [`additive_contribution()`](https://open-aims.github.io/msPAF/dev/reference/additive_contribution.md) | the share of the joint proportion affected contributed by each stressor |

Proportions are on \[0, 1\] throughout `msPAF`, for the `proportion`
argument and for the `additive_proportions` column alike. A
single-stressor value calculated directly from
[`ssdtools::ssd_hp()`](https://bcgov.github.io/ssdtools/reference/ssd_hp.html)
is a percentage unless `proportion = TRUE` is supplied (0–100 against
0–1), which is the scale mismatch most likely to go unnoticed when a
joint result is checked by hand.

[`additive_hp()`](https://open-aims.github.io/msPAF/dev/reference/additive_hp.md),
[`additive_hc()`](https://open-aims.github.io/msPAF/dev/reference/additive_hc.md)
and
[`additive_predict()`](https://open-aims.github.io/msPAF/dev/reference/additive_predict.md)
also accept `ci = TRUE`, which adds lower and upper limits (suffixed
`_lcl` and `_ucl`) to the quantity estimated, propagated from the
bootstrap samples or posterior draws of each fit.
[`additive_hc()`](https://open-aims.github.io/msPAF/dev/reference/additive_hc.md)
returns limits where a single stressor is free. Contributions, however,
are returned without limits.

## Further information

The [Mixture
models](https://open-aims.github.io/msPAF/dev/articles/mixture-models.md)
vignette describes what each model assumes and how a mixture is assigned
to one of them, and the [Species sensitivity
distributions](https://open-aims.github.io/msPAF/dev/articles/species-sensitivity-distributions.md)
vignette works through
[`additive_hp()`](https://open-aims.github.io/msPAF/dev/reference/additive_hp.md)
and
[`additive_hc()`](https://open-aims.github.io/msPAF/dev/reference/additive_hc.md)
under both models, on a pair of contaminants acting by different modes
of action and on three herbicides sharing one. The help page of each
function
(e.g. [`?additive_hp`](https://open-aims.github.io/msPAF/dev/reference/additive_hp.md))
gives its arguments, and the argument descriptions shared across the
functions are collected on
[`?params`](https://open-aims.github.io/msPAF/dev/reference/params.md).

This package is under development. We are keen to receive feedback on
its use, and especially a bug report that includes a self-contained
reproducible example of the unexpected behaviour, which is what allows
us to reproduce and correct it.

## References

Fox, D. R., R. A. van Dam, R. Fisher, et al. 2021. “Recent Developments
in Species Sensitivity Distribution Modeling.” *Environmental Toxicology
and Chemistry* 40 (2): 293–308. <https://doi.org/10.1002/etc.4925>.

Negri, Andrew P., Rachael A. Smith, Olivia King, Julius Frangos, Michael
St. J. Warne, and Sven Uthicke. 2020. “Adjusting Tropical Marine Water
Quality Guideline Values for Elevated Ocean Temperatures.”
*Environmental Science & Technology* 54 (2): 1102–10.
<https://doi.org/10.1021/acs.est.9b05961>.

Thorley, Joe, Rebecca Fisher, David Fox, and Carl Schwarz. 2025.
“ssdtools V2: An R Package to Fit Species Sensitivity Distributions.”
*Journal of Open Source Software* 10 (105): 7492.
<https://doi.org/10.21105/joss.07492>.

Zwart, Dick de, and Leo Posthuma. 2005. “Complex Mixture Toxicity for
Single and Multiple Species: Proposed Methodologies.” *Environmental
Toxicology and Chemistry* 24 (10): 2665–76.
<https://doi.org/10.1897/04-639R.1>.
