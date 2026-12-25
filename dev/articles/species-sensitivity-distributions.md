# Species sensitivity distributions

## Joint effects from fitted distributions

A guideline value derived from a species sensitivity distribution
protects the community against one contaminant, while the proportion of
that community affected where a second contaminant is also present is
greater than either distribution gives on its own. Here we estimate
joint effects from distributions fitted with `ssdtools`, using two
mixtures that need different mixture models: boron and cadmium, which
act by different modes of action and so take Independent Action, and
three photosystem II herbicides, which share a molecular target and so
take concentration addition. Installing the package is covered in the
[Getting
started](https://open-aims.github.io/msPAF/dev/articles/getting-started.md)
vignette, and what each model assumes, with the conditions selecting one
of them, in the [Mixture
models](https://open-aims.github.io/msPAF/dev/articles/mixture-models.md)
vignette.

## The boron and cadmium distributions

Both datasets are supplied by the `ssddata` package from the Canadian
Council of Ministers of the Environment, and both record chronic
toxicity values for freshwater fish, invertebrates, amphibians and
plants (28 species for boron and 36 for cadmium). A proportion returned
by `msPAF` refers to the community the distributions were fitted to, so
distributions fitted to data from different media (e.g. a freshwater
distribution combined with a marine one) may describe communities with
few species in common, and the joint proportion then has no single
community to refer to. Nothing in a fitted object records the media it
came from, and `msPAF` does not detect the difference.

``` r

library(ssdtools)
library(msPAF)

fits <- list(
  boron = ssd_fit_dists(ssddata::ccme_boron),
  cadmium = ssd_fit_dists(ssddata::ccme_cadmium)
)
```

[`ssd_fit_dists()`](https://bcgov.github.io/ssdtools/reference/ssd_fit_dists.html)
fits the default set of `ssdtools` distributions by maximum likelihood
and returns a model-averaged `fitdists` object ([Thorley et al.
2025](#ref-thorley2025); [Fox et al. 2021](#ref-fox2021)). `msPAF`
imports `ssdtools` without attaching it, so
[`library(ssdtools)`](https://github.com/bcgov/ssdtools) is needed for
the `ssdtools` functions used here
([`ssd_fit_dists()`](https://bcgov.github.io/ssdtools/reference/ssd_fit_dists.html),
[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
and
[`scale_colour_ssd()`](https://bcgov.github.io/ssdtools/reference/scale_colour_ssd.html)).
The names given to the list become the stressor column names in the
output of each additive function, and the names used to fix a stressor
by concentration, so the list must be named.

``` r

library(ggplot2)
library(ggpubr)

theme_set(theme_bw())

units <- c(boron = "Boron (mg/L)", cadmium = "Cadmium (µg/L)")

plots <- lapply(names(fits), function(nm) {
  autoplot(fits[[nm]]) +
    scale_colour_ssd() +
    labs(x = units[[nm]])
})
ggarrange(plotlist = plots, common.legend = TRUE, labels = c("A", "B"))
```

![](species-sensitivity-distributions_files/figure-html/fig-distributions-1.png)

Figure 1: The six distributions fitted by
[`ssd_fit_dists()`](https://bcgov.github.io/ssdtools/reference/ssd_fit_dists.html)
to the boron (A) and cadmium (B) data, with the toxicity values as
points. The axis of each panel is the percentage of species affected,
which is the `ssdtools` convention.

The six distributions agree closely where the data are dense and
separate in both tails, the lgumbel distribution most visibly (Figure
[1](#fig-distributions)A, B), and `msPAF` estimates from their weighted
average. Note that the axis of each panel is a percentage of species
affected, while `msPAF` works on \[0, 1\] throughout.

``` r

weights <- sapply(fits, function(f) ssd_gof(f, wt = TRUE)$wt)
rownames(weights) <- ssd_gof(fits$boron, wt = TRUE)$dist
round(weights, 3)
#>             boron cadmium
#> gamma       0.357   0.000
#> lgumbel     0.013   0.562
#> llogis      0.066   0.034
#> lnorm       0.177   0.002
#> lnorm_lnorm 0.030   0.402
#> weibull     0.357   0.000
```

The weight is divided between distributions in each fit, with gamma and
weibull taking 0.357 each for boron and lgumbel 0.562 with lnorm_lnorm
0.402 for cadmium, so no single distribution describes either dataset
and the estimates below come from the average. Most of the weight for
cadmium is given to lgumbel, which is also the distribution separating
furthest from the others in the upper tail (Figure
[1](#fig-distributions)B), so the joint estimates may be less well
determined at the high proportions than at the low proportions a
guideline value is derived at.

Boron is recorded in mg/L and cadmium in µg/L. Each stressor keeps the
units of its own fit, and Independent Action combines proportions
affected without comparing concentrations across stressors, so the
difference in units needs no conversion.

## The joint proportion affected

[`additive_hp()`](https://open-aims.github.io/msPAF/dev/reference/additive_hp.md)
estimates the joint proportion affected at concentrations fixed for each
stressor. Taking each contaminant at its own 5 per cent hazard
concentration gives a convenient check on the arithmetic, because the
product of two unaffected fractions of 0.95 is known in advance.

``` r

hc5 <- lapply(fits, function(f) ssd_hc(f, proportion = 0.05)$est)
hc5
#> $boron
#> [1] 1.256778
#> 
#> $cadmium
#> [1] 0.1475882

additive_hp(fits, fixed_conc = hc5)
#>      boron   cadmium additive_proportions
#> 1 1.256778 0.1475882               0.0975
```

The joint proportion affected is 0.0975, which is `1 - 0.95 * 0.95`, the
product of the unaffected fraction of boron and the unaffected fraction
of cadmium, and is almost twice the 0.05 that either contaminant would
affect by itself. Proportions are on \[0, 1\] throughout `msPAF`, for
the `proportion` argument and for the `additive_proportions` column
alike. A single-stressor value calculated directly from
[`ssdtools::ssd_hp()`](https://bcgov.github.io/ssdtools/reference/ssd_hp.html)
is a percentage unless `proportion = TRUE` is supplied (0–100 against
0–1), which is the scale mismatch most likely to go unnoticed when a
joint result is checked by hand.

More than one concentration can be fixed for a stressor, in which case
[`additive_hp()`](https://open-aims.github.io/msPAF/dev/reference/additive_hp.md)
crosses the values supplied for each of them.

``` r

additive_hp(fits, fixed_conc = list(boron = c(1.2, 2.5), cadmium = c(0.1, 0.3)))
#>   boron cadmium additive_proportions
#> 1   1.2     0.1           0.07608226
#> 2   2.5     0.1           0.13203718
#> 3   1.2     0.3           0.15092325
#> 4   2.5     0.3           0.20234561
```

Crossing is the default because the four combinations of two boron and
two cadmium concentrations are typically what an exposure scenario needs
(e.g. a low and a high value for each contaminant). Where the
concentrations are instead paired, as they are for a set of observations
from one site, `expand = FALSE` pairs them elementwise and requires the
vectors supplied to be of equal length.

## Additive hazard concentrations

For a single stressor, the concentration affecting a target proportion
of a community is a point, and
[`ssdtools::ssd_hc()`](https://bcgov.github.io/ssdtools/reference/ssd_hc.html)
estimates it. For two stressors, however, it is a set of combinations,
because a reduction in one of them can be offset by an increase in the
other, and
[`additive_hc()`](https://open-aims.github.io/msPAF/dev/reference/additive_hc.md)
returns points along that set. These co-dependence curves are the main
difference between a multi-stressor hazard concentration and the
single-stressor value a guideline is derived from.

``` r

hc_curves <- additive_hc(fits, proportion = c(0.05, 0.1))
head(hc_curves)
#> # A tibble: 6 × 4
#>         boron cadmium additive_proportions proportion
#>         <dbl>   <dbl>                <dbl> <fct>     
#> 1 0             0.148                 0.05 0.05      
#> 2 0.000000152   0.148                 0.05 0.05      
#> 3 0.000000504   0.148                 0.05 0.05      
#> 4 0.00000168    0.148                 0.05 0.05      
#> 5 0.00000559    0.148                 0.05 0.05      
#> 6 0.0000186     0.148                 0.05 0.05
```

Each row is one combination at which the joint proportion affected meets
the target given in the `proportion` column, to within the tolerance set
by `diff_error` (a percentage, 1 by default). Under Independent Action
these combinations are found by searching a grid of `n_prop` proportions
for each stressor that has not been fixed (100 by default) and
interpolating the crossing of the target, so a larger `n_prop` may give
a more precise curve and takes longer to compute.

``` r

ggplot(hc_curves, aes(x = boron, y = cadmium, colour = proportion)) +
  geom_path() +
  labs(x = "Boron (mg/L)", y = "Cadmium (µg/L)")
```

![](species-sensitivity-distributions_files/figure-html/fig-codependence-1.png)

Figure 2: Co-dependence curves for boron and cadmium at joint
proportions affected of 0.05 and 0.1, estimated under Independent
Action. Each curve ends on an axis, where one contaminant is absent and
the other is at its own hazard concentration.

The rows of each curve are ordered from one axis to the other, so
[`geom_path()`](https://ggplot2.tidyverse.org/reference/geom_path.html)
draws the curve without further sorting ([Figure 2](#fig-codependence)).
Each curve ends on an axis, where one contaminant is absent and the
other is at its own hazard concentration (1.26 mg/L of boron and 0.148
µg/L of cadmium at the 5 per cent target). An axis point assumes that a
concentration of zero means absence in the fitted units, which is true
of a chemical concentration and not of a stressor such as temperature in
degrees. Where a stressor is drawn on a log scale, keep only the rows
with a positive concentration in the column plotted on that axis
(e.g. the `boron` column for the x axis of
[Figure 2](#fig-codependence)).

A concentration of interest for one contaminant can be interpolated
along the curve to give the concentration of the other that meets the
target with it.

``` r

curve_5 <- subset(hc_curves, proportion == "0.05")
approx(curve_5$boron, curve_5$cadmium, xout = 1, ties = "ordered")$y
#> [1] 0.05296269
```

The 5 per cent curve passes closer to the origin than the 10 per cent
curve, and both bow inwards towards it ([Figure 2](#fig-codependence)).
At 1 mg/L of boron, four-fifths of the boron hazard concentration, the
cadmium concentration that meets the 5 per cent target jointly is about
a third of the 0.148 µg/L that meets it with no boron present. That
inward bow is the whole of the Independent Action adjustment, and its
size depends on the pair of fits.

## The photosystem II herbicide distributions

Diuron, ametryn and simazine inhibit photosystem II, the molecular
target they share, so concentration addition is the model that applies
to a mixture of them. Each was fitted with the default `ssdtools`
distributions from the Australian and New Zealand guideline data
supplied by the `ssddata` package (16 species for diuron, 8 for ametryn
and 20 for simazine). All three datasets record concentrations in µg/L,
which concentration addition requires, because a toxic unit compares
concentrations across stressors.

``` r

herbicides <- list(
  diuron = ssd_fit_dists(ssddata::anzg_diuron_fresh),
  ametryn = ssd_fit_dists(ssddata::anzg_ametryn_fresh),
  simazine = ssd_fit_dists(ssddata::anzg_simazine_fresh)
)
```

``` r

cdfs <- do.call(rbind, lapply(names(herbicides), function(nm) {
  data.frame(
    herbicide = nm,
    predict_fun(herbicides[[nm]], proportion = 1:99 / 100)[, c("proportion", "est")]
  )
}))

ggplot(cdfs, aes(x = est, y = proportion, colour = herbicide)) +
  geom_line() +
  scale_x_log10() +
  labs(x = "Concentration (µg/L)", y = "Proportion of species affected")
```

![](species-sensitivity-distributions_files/figure-html/fig-herbicides-1.png)

Figure 3: Model-averaged distributions fitted to the diuron, ametryn and
simazine data, estimated at 99 proportions by
[`predict_fun()`](https://open-aims.github.io/msPAF/dev/reference/predict_fun.md).

[`predict_fun()`](https://open-aims.github.io/msPAF/dev/reference/predict_fun.md)
is one of the three generics of the `msPAF` dispatch layer, and for a
`fitdists` object it calls the
[`predict()`](https://rdrr.io/r/stats/predict.html) method of
`ssdtools`. Ametryn and diuron are close together across the range, and
simazine is displaced to the right by about an order of magnitude at the
lower proportions, although all three approach a proportion of one at
similar concentrations because the simazine curve is the steepest of the
three ([Figure 3](#fig-herbicides)).

The hazard concentrations that the toxic units are measured against are
points of these curves, estimated here at the proportions a guideline
value is typically derived at (1, 5, 10 and 20 per cent).

``` r

proportions <- c(0.01, 0.05, 0.1, 0.2)

hazard <- sapply(herbicides, function(f) ssd_hc(f, proportion = proportions)$est)
data.frame(proportion = proportions, signif(hazard, 3))
#>   proportion diuron ametryn simazine
#> 1       0.01 0.0527 0.00432     2.10
#> 2       0.05 0.3520 0.06210     8.99
#> 3       0.10 0.7400 0.17000    15.50
#> 4       0.20 1.8000 0.53900    29.10
```

Ametryn is the most potent of the three herbicides at each of these
proportions and simazine the least: the 5 per cent hazard concentration
of simazine is about 145 times that of ametryn. Diuron and ametryn are
the closer pair, within a factor of six of each other, and are taken
below as the pair compared under both models.

## The joint proportion affected under each model

[`additive_hp()`](https://open-aims.github.io/msPAF/dev/reference/additive_hp.md)
was called on diuron and ametryn under both models, with each herbicide
fixed at its own 5, 20 and 50 per cent hazard concentrations and the
values crossed, giving nine combinations. Concentration addition is the
model that applies to this pair, and Independent Action is estimated
alongside it to show the consequence of the choice.

``` r

pair <- herbicides[c("diuron", "ametryn")]
scenarios <- lapply(pair, function(f) ssd_hc(f, proportion = c(0.05, 0.2, 0.5))$est)

ia <- additive_hp(pair, fixed_conc = scenarios)
ca <- additive_hp(pair, fixed_conc = scenarios, model = "ca")

comparison <- data.frame(
  diuron = signif(ia$diuron, 3),
  ametryn = signif(ia$ametryn, 3),
  ia = ia$additive_proportions,
  ca = ca$additive_proportions
)
comparison$difference <- comparison$ia - comparison$ca
comparison
#>   diuron ametryn     ia         ca difference
#> 1  0.352  0.0621 0.0975 0.08747483 0.01002517
#> 2  1.800  0.0621 0.2400 0.21466083 0.02533917
#> 3 11.700  0.0621 0.5250 0.50202667 0.02297333
#> 4  0.352  0.5390 0.2400 0.22034395 0.01965605
#> 5  1.800  0.5390 0.3600 0.29176562 0.06823438
#> 6 11.700  0.5390 0.6000 0.51655492 0.08344508
#> 7  0.352  5.0700 0.5250 0.50436159 0.02063841
#> 8  1.800  5.0700 0.6000 0.52126675 0.07873325
#> 9 11.700  5.0700 0.7500 0.60501300 0.14498700
```

Concentration addition estimates the smaller joint proportion affected
at all nine combinations. The difference between the models is about
0.01 where both herbicides are at their 5 per cent hazard concentrations
and 0.145 where both are at their 50 per cent hazard concentrations, so
the choice of model may be of little consequence at the low proportions
a guideline value is derived at, and of considerable consequence at the
higher proportions an impact assessment may need.

## The co-dependence curve under each model

[`additive_hc()`](https://open-aims.github.io/msPAF/dev/reference/additive_hc.md)
returns the combinations of concentrations at which a target proportion
is met, which for two stressors is a curve. The curve was estimated for
diuron and ametryn at a target of 0.05 under each model.

``` r

curve_ia <- additive_hc(pair, proportion = 0.05)
curve_ca <- additive_hc(pair, proportion = 0.05, n_prop = 11, model = "ca")

curves <- rbind(
  data.frame(model = "Independent Action", curve_ia[, c("diuron", "ametryn")]),
  data.frame(model = "Concentration addition", curve_ca[, c("diuron", "ametryn")])
)

ggplot(curves, aes(x = diuron, y = ametryn, colour = model)) +
  geom_path() +
  labs(x = "Diuron (µg/L)", y = "Ametryn (µg/L)")
```

![](species-sensitivity-distributions_files/figure-html/fig-models-1.png)

Figure 4: Combinations of diuron and ametryn affecting 0.05 of species,
under Independent Action and under concentration addition. The curves
meet at both ends, where one herbicide is absent.

Under concentration addition the target is met where the toxic units sum
to one, which is linear in the concentrations, so for two stressors the
curve is the straight line between the points at which each herbicide
meets the target by itself ([Figure 4](#fig-models)). There is no
search, and `n_prop` sets how many points are returned along the line
(11 in the call above) instead of the precision of the estimate. Under
Independent Action the curve bows towards the origin, and a grid of
`n_prop` proportions is searched for each stressor that has not been
fixed.

``` r

data.frame(
  diuron = signif(curve_ca$diuron, 3),
  ia = signif(approx(curve_ia$diuron, curve_ia$ametryn,
    xout = curve_ca$diuron, ties = "ordered"
  )$y, 3),
  ca = signif(curve_ca$ametryn, 3)
)
#>    diuron       ia      ca
#> 1  0.0000 0.062100 0.06210
#> 2  0.0352 0.049700 0.05590
#> 3  0.0704 0.042100 0.04970
#> 4  0.1060 0.035200 0.04350
#> 5  0.1410 0.028400 0.03730
#> 6  0.1760 0.021800 0.03110
#> 7  0.2110 0.015400 0.02480
#> 8  0.2470 0.009430 0.01860
#> 9  0.2820 0.004400 0.01240
#> 10 0.3170 0.000959 0.00621
#> 11 0.3520 0.000000 0.00000
```

Interpolating the Independent Action curve at the diuron concentrations
returned under concentration addition compares both models at identical
diuron concentrations. Concentration addition allows more ametryn at
each interior point, by a factor that rises from about 1.1 next to the
ametryn axis to about 2.8 at 0.282 µg/L of diuron, and more steeply over
the last two points, where the Independent Action curve approaches zero.
The curves meet at both ends, where one herbicide is absent and the
models coincide.

## A mixture spanning both models

Each `msPAF` call uses a single model, so a mixture whose stressors fall
into more than one toxic mode of action group is run as two steps,
following the scheme of de Zwart and Posthuma ([2005](#ref-dezwart2005))
described in the [Mixture
models](https://open-aims.github.io/msPAF/dev/articles/mixture-models.md)
vignette. Boron added to the three herbicides makes a mixture of that
kind (boron does not inhibit photosystem II). The concentrations used
below are in µg/L and are approximately the 5 per cent hazard
concentration of each contaminant.

``` r

boron <- list(boron = ssd_fit_dists(ssddata::anzg_boron_fresh))

within_group <- c(
  additive_hp(herbicides,
    fixed_conc = list(diuron = 0.35, ametryn = 0.062, simazine = 9),
    model = "ca"
  )$additive_proportions,
  additive_hp(boron, fixed_conc = list(boron = 890), model = "ca")$additive_proportions
)
within_group
#> [1] 0.13601430 0.04991563

1 - prod(1 - within_group)
#> [1] 0.1791407
```

The first step estimates a joint proportion affected within each group
under concentration addition, and the second combines those group
proportions by Independent Action, which for proportions already
estimated is the single expression `1 - prod(1 - within_group)`. A group
of one stressor gives an identical proportion under either model, so the
boron call above could equally be left at the default.

## The direction of the difference

Concentration addition estimated the smaller joint proportion affected
throughout the comparison above. That ordering should not be
generalised, because the direction depends on the spread of the fitted
distributions and not on the models. The [Mixture
models](https://open-aims.github.io/msPAF/dev/articles/mixture-models.md)
vignette derives the crossing point for a pair of identical lognormal
distributions, at a log-scale standard deviation of
`log(2) / qnorm(0.75)`, with concentration addition estimating the
larger joint proportion below that value and the smaller one above it. A
rough spread of each herbicide fit, which would equal that standard
deviation for a lognormal distribution, is
`log(HC50 / HC5) / qnorm(0.95)`.

``` r

log(2) / qnorm(0.75)
#> [1] 1.027662

sapply(herbicides, function(f) {
  hc <- ssd_hc(f, proportion = c(0.05, 0.5))$est
  log(hc[2] / hc[1]) / qnorm(0.95)
})
#>   diuron  ametryn simazine 
#> 2.128426 2.675801 1.492048
```

All three values are above the crossing point (1.028), which accounts
for the direction of the difference in the tables above. A pair of
narrower distributions would reverse it, and in a mixture of three or
more stressors the proportions themselves also affect the direction, so
the ordering seen on these fits is not a general property of either
model.

## Further functions

[`additive_predict()`](https://open-aims.github.io/msPAF/dev/reference/additive_predict.md)
estimates the joint proportion affected over a grid that crosses the
proportions of each stressor (99 proportions for each stressor by
default), which for two stressors can be drawn as a response surface,
and
[`additive_contribution()`](https://open-aims.github.io/msPAF/dev/reference/additive_contribution.md)
divides the joint proportion among the stressors and returns each one’s
relative contribution as a percentage ([Warne et al.
2020](#ref-warne2020)). The joint proportions and the concentrations
estimated above can also be returned with lower and upper limits, by
supplying `ci = TRUE`.

## References

Fox, D. R., R. A. van Dam, R. Fisher, et al. 2021. “Recent Developments
in Species Sensitivity Distribution Modeling.” *Environmental Toxicology
and Chemistry* 40 (2): 293–308. <https://doi.org/10.1002/etc.4925>.

Thorley, Joe, Rebecca Fisher, David Fox, and Carl Schwarz. 2025.
“ssdtools V2: An R Package to Fit Species Sensitivity Distributions.”
*Journal of Open Source Software* 10 (105): 7492.
<https://doi.org/10.21105/joss.07492>.

Warne, Michael St. J., Catherine Neelamraju, Jennifer Strauss, Rachael
A. Smith, Ryan D. R. Turner, and Reinier M. Mann. 2020. *Development of
a Method for Estimating the Toxicity of Pesticide Mixtures and a
Pesticide Risk Baseline for the Reef 2050 Water Quality Improvement
Plan*. Department of Environment; Science, Queensland Government.
<https://www.publications.qld.gov.au/dataset/method-development-pesticide-risk-metric-baseline-condition-of-waterways-to-gbr/resource/c65858f9-d7ba-4aef-aa4f-e148f950220f>.

Zwart, Dick de, and Leo Posthuma. 2005. “Complex Mixture Toxicity for
Single and Multiple Species: Proposed Methodologies.” *Environmental
Toxicology and Chemistry* 24 (10): 2665–76.
<https://doi.org/10.1897/04-639R.1>.
