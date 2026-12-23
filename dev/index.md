# msPAF

Water quality guideline values are derived for one contaminant at a
time, while the species they protect are usually exposed to several
contaminants and other stressors together, so the proportion of a
community affected in the field may be greater than the value derived
for any single contaminant suggests (de Zwart & Posthuma 2005
*Environmental Toxicology and Chemistry* 24(10), 2665-2676; Negri et
al. 2020 *Environmental Science & Technology* 54(2), 1102-1110). `msPAF`
estimates that joint proportion from species sensitivity distributions,
or from concentration–response curves, that have already been fitted,
one for each stressor. It implements the methods of Negri et al. (2020),
which adjust tropical marine guideline values for elevated ocean
temperature.

While `ms` originally referred to multi-substance, we adopt the broader
interpretation of multi-stressor outlined by Negri et al. (2020),
reflecting the package’s applicability to both chemical and non-chemical
stressors. `PAF` refers to the potentially affected fraction, the
proportion of a community expected to be affected at a given
concentration.

## The mixture models

Joint toxicity is estimated with either of the two mixture models of de
Zwart and Posthuma (2005), chosen with the `model` argument of each
additive function. Independent Action, or response addition
(`model = "ia"`, the default), multiplies the unaffected fractions of
the stressors, and applies where they do not interact and act by
different modes of action. Concentration addition (`model = "ca"`) takes
the joint concentrations at a proportion affected `p` to be those whose
toxic units sum to one, each stressor’s toxic unit being its
concentration divided by its own hazard concentration at `p`, and
applies where the stressors share a mode of action.

The models differ in a second respect. Concentration addition evaluates
the same percentile of each distribution, and those percentiles describe
one species only where sensitivity is completely positively correlated
across the stressors, while the product Independent Action takes instead
assumes that the species rankings are independent. Concentration
addition also requires each stressor to be fitted on a concentration
scale on which zero means absence, because a toxic unit scales potency
from zero; temperature in degrees has no such origin, and only
Independent Action applies to it. Which model applies is a property of
the stressors and not of the fitted objects, and `msPAF` does not test
either condition.

## The fitted objects accepted

`msPAF` combines fitted objects and fits nothing itself. It accepts a
species sensitivity distribution fitted with `ssdtools` (Thorley et
al. 2025 *Journal of Open Source Software* 10(105), 7492), which uses
maximum likelihood to fit distributions such as the gamma, log-logistic,
log-normal and Weibull to censored or weighted data and returns a
model-averaged distribution. It also accepts a concentration–response
curve fitted with `bayesnec`, `drc`,
[`stats::glm()`](https://rdrr.io/r/stats/glm.html) or `brms`, each of
which is reached through `toxval`.

For a species sensitivity distribution, a proportion is the fraction of
the community affected, which is what a hazard concentration such as an
HC5 is derived from (Fox et al. 2021 *Environmental Toxicology and
Chemistry* 40(2), 293-308). For a concentration–response fit it is the
proportional effect on the endpoint of one species relative to the
control, analogous to the `x` in an `ECx`. Because these are different
quantities, the additive functions refuse a list that mixes a species
sensitivity distribution with a concentration–response fit.

## Installation

`msPAF` is available from GitHub and not from CRAN, because its
dependency `toxval` is also an open-AIMS package. The `Remotes` field of
its `DESCRIPTION` file names the versions of `toxval` and `bayesnec` to
install, so `remotes` obtains both with the package.

``` r

if (!requireNamespace("remotes")) {
  install.packages("remotes")
}
remotes::install_github("open-aims/msPAF")
```

The development version is on the `predev` branch, installed by adding
`ref = "predev"`. `ssdtools` is on CRAN
(`install.packages("ssdtools")`), and `msPAF` imports it without
attaching it, so
[`library(ssdtools)`](https://github.com/bcgov/ssdtools) is needed for
the `ssdtools` functions used below.

## Example

Boron and cadmium act by different modes of action, so Independent
Action applies to a mixture of them. Both datasets are supplied by the
`ssddata` package, and each stressor is fitted separately and passed in
a named list, whose names become the stressor columns of the output.

``` r

library(ssdtools)
library(msPAF)

fits <- list(
  boron = ssd_fit_dists(ssddata::ccme_boron),
  cadmium = ssd_fit_dists(ssddata::ccme_cadmium)
)
```

[`additive_hp()`](https://open-aims.github.io/msPAF/dev/reference/additive_hp.md)
estimates the joint proportion affected at concentrations fixed for each
stressor. Taking each contaminant at its own 5 per cent hazard
concentration gives a check on the arithmetic, because the product of
two unaffected fractions of 0.95 is known in advance.

``` r

hc5 <- lapply(fits, function(f) ssd_hc(f, proportion = 0.05)$est)

additive_hp(fits, fixed_conc = hc5)
#>      boron   cadmium additive_proportions
#> 1 1.256778 0.1475882               0.0975
```

The joint proportion affected is 0.0975, which is `1 - 0.95 * 0.95` and
almost twice the 0.05 that either contaminant would affect by itself.
Proportions are on \[0, 1\] throughout `msPAF`.

[`additive_hc()`](https://open-aims.github.io/msPAF/dev/reference/additive_hc.md)
estimates the concentrations meeting a target joint proportion. For a
single stressor that is a point, and for two stressors it is a curve,
because a reduction in one of them can be offset by an increase in the
other.

``` r

hc_curves <- additive_hc(fits, proportion = c(0.05, 0.1))
head(hc_curves)
#> # A tibble: 6 × 4
#>     boron cadmium additive_proportions proportion
#>     <dbl>   <dbl>                <dbl> <fct>     
#> 1 0         0.148               0.05   0.05      
#> 2 0.00227   0.148               0.0501 0.05      
#> 3 0.00227   0.147               0.05   0.05      
#> 4 0.0140    0.146               0.05   0.05      
#> 5 0.0160    0.146               0.05   0.05      
#> 6 0.0290    0.145               0.05   0.05
```

``` r

library(ggplot2)

ggplot(hc_curves, aes(x = boron, y = cadmium, colour = proportion)) +
  geom_path() +
  labs(x = "Boron (mg/L)", y = "Cadmium (µg/L)") +
  theme_bw()
```

![Two co-dependence curves, for joint proportions affected of 0.05 and
0.1, on axes of boron in mg per litre and cadmium in micrograms per
litre. Both curves bow towards the origin and end on an axis, where one
contaminant is absent and the other is at its own hazard
concentration.](reference/figures/README-curves-1.png)

The rows of each curve are ordered from one axis to the other, so
[`geom_path()`](https://ggplot2.tidyverse.org/reference/geom_path.html)
draws it without further sorting. Where a stressor is drawn on a log
scale, keep only the rows with a positive concentration in the column
plotted on that axis.

[`additive_predict()`](https://open-aims.github.io/msPAF/dev/reference/additive_predict.md)
estimates the joint proportion affected over a grid crossing the
proportions of each stressor, which for two stressors can be drawn as a
response surface, and
[`additive_contribution()`](https://open-aims.github.io/msPAF/dev/reference/additive_contribution.md)
divides the joint proportion among the stressors. Each of
[`additive_hp()`](https://open-aims.github.io/msPAF/dev/reference/additive_hp.md),
[`additive_hc()`](https://open-aims.github.io/msPAF/dev/reference/additive_hc.md)
and
[`additive_predict()`](https://open-aims.github.io/msPAF/dev/reference/additive_predict.md)
also accepts `ci = TRUE`, which adds lower and upper limits to the
quantity it estimates.

## Articles

Three vignettes are supplied with the package, divided by the class of
fitted object rather than by mixture model.

``` r

vignette("getting-started", package = "msPAF")
vignette("mixture-models", package = "msPAF")
vignette("species-sensitivity-distributions", package = "msPAF")
```

*Getting started* covers installation, the mixture models, the classes
of fitted object accepted and the additive functions. *Mixture models*
gives what each model assumes, how a mixture spanning several modes of
action is assigned to them, and how the interval limits differ between
them. *Species sensitivity distributions* works through the additive
functions under both models, on a pair of contaminants acting by
different modes of action and on three herbicides sharing one.

## Further information

`msPAF` is provided by the [Australian Institute of Marine
Science](https://www.aims.gov.au/) under the GPL-2 licence
([GPL-2](https://opensource.org/license/gpl-2-0)).

The package is under development. We are keen to receive feedback on its
use, and especially a [bug
report](https://github.com/open-AIMS/msPAF/issues) that includes a
self-contained reproducible example of the unexpected behaviour, which
is what allows us to reproduce and correct it.
