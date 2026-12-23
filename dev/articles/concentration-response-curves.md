# Concentration-response curves

## Joint effects from fitted curves

A concentration-response curve describes the effect of one contaminant
on one endpoint of one species, while that species is seldom exposed to
a single contaminant in the field. Here we estimate the joint effect of
two herbicides on the growth of white mustard (*Sinapis alba*), from
curves fitted separately to each herbicide with `drc` ([Ritz et al.
2015](#ref-ritz2015)). Installing the package is covered in the [Getting
started](https://open-aims.github.io/msPAF/dev/articles/getting-started.md)
vignette, and what each mixture model assumes, with the conditions
selecting one of them, in the [Mixture
models](https://open-aims.github.io/msPAF/dev/articles/mixture-models.md)
vignette.

For a concentration-response fit, a proportion is the proportional
effect on the endpoint relative to the control (analogous to the `x` in
an `ECx`). This differs from the proportion returned for a species
sensitivity distribution, which is the fraction of a community affected,
and the additive functions refuse a list mixing one kind of fit with the
other, because a joint effect across them would have no meaning.

`msPAF` combines a curve fitted with `drc`,
[`stats::glm()`](https://rdrr.io/r/stats/glm.html), `bayesnec` ([Fisher
et al. 2024](#ref-fisher2024)) or `brms`, each of which is reached
through `toxval`. We use `drc` here because each fit takes about a
second and needs no Stan installation; the calls shown below apply
equally to a fit of any of these classes.

## The white mustard data

The `S.alba` data, supplied by `drc`, record the dry matter of white
mustard grown at a range of doses of two herbicides, with 36
observations for bentazone and 32 for glyphosate ([Christensen et al.
2003](#ref-christensen2003)). Dose is in g/ha and dry matter in g/pot.
Bentazone inhibits photosystem II and glyphosate inhibits EPSP synthase,
so they act by different modes of action, which is the condition
Independent Action requires.

``` r

library(drc)
library(msPAF)

herbicides <- c(bentazone = "Bentazone", glyphosate = "Glyphosate")

fits <- lapply(herbicides, function(h) {
  drm(DryMatter ~ Dose, data = subset(S.alba, Herbicide == h), fct = LL.4())
})
```

A four-parameter log-logistic curve
([`LL.4()`](https://rdrr.io/pkg/drc/man/LL.4.html)) was fitted to each
herbicide separately, which is the parameterisation the `drc`
documentation uses for these data. The names given to the list (here
`bentazone` and `glyphosate`) become the stressor column names in the
output of each additive function, and the names used to fix a stressor
by concentration, so the list passed to `msPAF` must be named.

``` r

library(ggplot2)
library(ggpubr)

plots <- lapply(names(fits), function(nm) {
  obs <- subset(S.alba, Herbicide == herbicides[[nm]])
  grid <- data.frame(Dose = seq(0, max(obs$Dose), length.out = 400))
  grid$DryMatter <- predict(fits[[nm]], newdata = grid)
  ggplot(obs, aes(x = Dose, y = DryMatter)) +
    geom_point(alpha = 0.6) +
    geom_line(data = grid) +
    scale_x_continuous(transform = "pseudo_log",
                       breaks = c(0, 10, 20, 40, 80, 160, 320, 640)) +
    labs(x = paste0(herbicides[[nm]], " (g/ha)"), y = "Dry matter (g/pot)") +
    theme_bw()
})

ggarrange(plotlist = plots, labels = c("A", "B"))
```

![](concentration-response-curves_files/figure-html/fig-curves-1.png)

Figure 1: Dry matter of white mustard against the dose of each
herbicide, with the fitted four-parameter log-logistic curve. The dose
axis is drawn on a pseudo-log scale, which keeps the zero-dose controls
on the plot. (A) Bentazone. (B) Glyphosate.

``` r

sapply(fits, function(f) coef(f)[c("d:(Intercept)", "c:(Intercept)")])
#>               bentazone glyphosate
#> d:(Intercept) 3.8062828  3.8758670
#> c:(Intercept) 0.6817517  0.8918332
```

Doses were spaced geometrically (0, 10, 20, 40 g/ha and so on), so the
dose axis is drawn on a pseudo-log scale, which spreads the low doses
where the response changes and keeps the zero-dose controls on the plot.
Dry matter falls from about 3.8 g/pot in the control of each herbicide
to a lower asymptote of 0.68 g/pot for bentazone and 0.89 g/pot for
glyphosate ([Figure 1](#fig-curves)). The bentazone curve falls to its
asymptote by about 80 g/ha, while the glyphosate curve remains a little
above its own at the highest dose applied (320 g/ha), so estimates of a
large effect from the glyphosate fit are likely to be the less well
determined. The control dry matter is similar for bentazone and
glyphosate, which is what the `drc` documentation for these data assumes
in fitting them with shared limits.

## The effect scale

[`hc_fun()`](https://open-aims.github.io/msPAF/dev/reference/hc_fun.md)
estimates the concentration producing a stated proportional effect, and
takes that proportion in one of two senses. Under `type = "absolute"`
(the default) the effect is measured as a fraction of the control
response, so a proportion of 0.5 is the dose at which dry matter falls
to half its control value. Under `type = "relative"` it is measured as a
fraction of the span from the control to the lowest response over the
doses tested, so a proportion of 0.5 is the dose halfway down the fitted
curve.

``` r

lapply(fits, hc_fun, proportion = c(0.1, 0.5))
#> $bentazone
#> # A tibble: 2 × 5
#>   proportion   est   lcl   ucl censored
#>        <dbl> <dbl> <dbl> <dbl>    <dbl>
#> 1        0.1  19.8  14.1  24.2        0
#> 2        0.5  32.0  27.8  36.6        0
#> 
#> $glyphosate
#> # A tibble: 2 × 5
#>   proportion   est   lcl   ucl censored
#>        <dbl> <dbl> <dbl> <dbl>    <dbl>
#> 1        0.1  30.4  8.45  42.6        0
#> 2        0.5  78.9 63.3  102.         0

lapply(fits, hc_fun, proportion = c(0.1, 0.5), type = "relative")
#> $bentazone
#> # A tibble: 2 × 5
#>   proportion   est   lcl   ucl censored
#>        <dbl> <dbl> <dbl> <dbl>    <dbl>
#> 1        0.1  18.9  13.0  23.4        0
#> 2        0.5  29.3  25.2  33.8        0
#> 
#> $glyphosate
#> # A tibble: 2 × 5
#>   proportion   est   lcl   ucl censored
#>        <dbl> <dbl> <dbl> <dbl>    <dbl>
#> 1        0.1  27.0  5.69  39.0        0
#> 2        0.5  60.1 44.4   75.6        0
```

The absolute and relative scales separate as a curve levels off further
above zero. For bentazone, whose lower asymptote is 0.68 g/pot, the EC50
is 32.0 g/ha on the absolute scale and 29.3 g/ha on the relative one;
for glyphosate, which levels off at 0.89 g/pot and has not quite reached
that level at the highest dose applied, the corresponding estimates are
78.9 and 60.1 g/ha. An absolute proportion is the more conservative in
each case, because the response must fall further to reach it.

[`drc::ED()`](https://rdrr.io/pkg/drc/man/ED.drc.html) measures the
effect between the fitted upper and lower asymptotes, which corresponds
to the relative scale and not to the absolute one. Its ED50 estimates
are close to the relative estimates above, and the agreement appears
closer for bentazone, whose curve falls to its lower asymptote within
the doses applied.

``` r

sapply(fits, function(f) ED(f, 50, display = FALSE)[, "Estimate"])
#>  bentazone glyphosate 
#>   29.26479   62.04807
```

Because the absolute scale measures against the control, an effect
larger than the curve can produce has no concentration at all.
[`hp_fun()`](https://open-aims.github.io/msPAF/dev/reference/hp_fun.md)
estimates the effect at a stated concentration (e.g. the highest dose
applied to each herbicide), which gives the largest absolute proportion
the experiment reached.

``` r

hp_fun(fits$bentazone, conc = 640)
#> # A tibble: 1 × 4
#>    conc   lcl   est   ucl
#>   <dbl> <dbl> <dbl> <dbl>
#> 1   640 0.774 0.820 0.871

hp_fun(fits$glyphosate, conc = 320)
#> # A tibble: 1 × 4
#>    conc   lcl   est   ucl
#>   <dbl> <dbl> <dbl> <dbl>
#> 1   320 0.648 0.747 0.837
```

An absolute proportion above 0.82 for bentazone, or above 0.75 for
glyphosate, is therefore unattainable. `msPAF` returns such a hazard
concentration as `Inf` and gives the proportion of bootstrap
realisations affected in the `censored` column, with a warning.

``` r

hc_fun(fits$glyphosate, proportion = c(0.5, 0.75, 0.9))
#> # A tibble: 3 × 5
#>   proportion   est   lcl   ucl censored
#>        <dbl> <dbl> <dbl> <dbl>    <dbl>
#> 1       0.5   78.9  63.3  102.    0    
#> 2       0.75 Inf   140.   Inf     0.523
#> 3       0.9  Inf   Inf    Inf     1
```

Half of the realisations are censored at a proportion of 0.75 and the
whole set at 0.9, so the estimate at 0.75 is `Inf` although its lower
limit is finite. A censored estimate of this kind indicates that the
experiment did not reach the effect asked for, and a wider range of
doses would usually be needed to estimate it; extending the fitted range
is not a substitute for doses that were never applied.
`type = "relative"` does not censor, because its proportion is defined
against the response observed.

## The joint proportion affected

[`additive_hp()`](https://open-aims.github.io/msPAF/dev/reference/additive_hp.md)
estimates the proportion affected by the herbicides together, with each
fixed at a concentration. Independent Action multiplies the unaffected
fractions, so the joint proportion is larger than either herbicide
produces on its own and smaller than their sum. Passing `expand = TRUE`
(the default) crosses each fixed value of one stressor with each fixed
value of the other.

``` r

additive_hp(fits, fixed_conc = list(bentazone = c(10, 20, 30),
                                    glyphosate = c(20, 40)))
#>   bentazone glyphosate additive_proportions
#> 1        10         20           0.03868428
#> 2        20         20           0.13603630
#> 3        30         20           0.45758132
#> 4        10         40           0.18758624
#> 5        20         40           0.26985902
#> 6        30         40           0.54159868
```

At 20 g/ha of bentazone with 40 g/ha of glyphosate the joint proportion
affected is 0.27, against 0.136 for the pair at 20 g/ha each. The
`ci = TRUE` argument adds limits, obtained by combining the bootstrap
realisations of each fit within each realisation, so the uncertainty of
each curve is propagated into the limits.

``` r

additive_hp(fits, fixed_conc = list(bentazone = 20, glyphosate = 40),
            ci = TRUE)
#>   bentazone glyphosate additive_proportions additive_proportions_lcl
#> 1        20         40             0.269859                0.1529721
#>   additive_proportions_ucl
#> 1                0.4313358
```

The interval runs from 0.153 to 0.431, which is wide enough that it
should be reported with the estimate for any decision taken at this pair
of doses. Most of that width appears to come from the glyphosate fit,
whose own EC10 interval spans 8.5 to 42.6 g/ha. The realisations of each
fit are paired at random before they are combined, so the limits differ
a little between runs unless a seed is set (as it is at the top of this
vignette).

## Additive hazard concentrations

[`additive_hc()`](https://open-aims.github.io/msPAF/dev/reference/additive_hc.md)
solves the reverse problem, estimating the concentrations at which the
herbicides together produce a target proportion. For two stressors there
is no single answer, because a reduction in one can be offset by an
increase in the other, and the result is a curve of co-dependent
concentrations.

``` r

hc_curves <- additive_hc(fits, proportion = c(0.1, 0.5), n_prop = 50)

subset(as.data.frame(hc_curves), bentazone == 0 | glyphosate == 0)
#>     bentazone glyphosate additive_proportions proportion
#> 1     0.00000   30.37253                  0.1        0.1
#> 92   19.77397    0.00000                  0.1        0.1
#> 93    0.00000   78.93189                  0.5        0.5
#> 184  31.99285    0.00000                  0.5        0.5
```

`n_prop` sets how many proportions are searched for each free stressor
under Independent Action, trading precision for time; the default of 100
took 37 seconds on these fits and the 50 used here took 20. Each curve
runs from one axis to the other, where one herbicide is absent and the
other is at its own hazard concentration, and those axis points
reproduce the single-fit estimates above (19.8 and 32.0 g/ha for
bentazone, 30.4 and 78.9 g/ha for glyphosate), which suggests the search
has converged.

``` r

ggplot(hc_curves, aes(x = bentazone, y = glyphosate, colour = proportion)) +
  geom_path() +
  labs(x = "Bentazone (g/ha)", y = "Glyphosate (g/ha)") +
  theme_bw()
```

![](concentration-response-curves_files/figure-html/fig-codependence-1.png)

Figure 2: Co-dependence curves for joint proportions affected of 0.1 and
0.5. Each curve ends on an axis, where one herbicide is absent and the
other is at its own hazard concentration.

Each curve stays close to the glyphosate hazard concentration over most
of its length and falls steeply only as it nears the bentazone axis
([Figure 2](#fig-codependence)). At 10 g/ha of bentazone, for example, a
joint proportion of 0.1 still needs about 29.9 g/ha of glyphosate,
against 30.4 g/ha with bentazone absent. That shape follows from the
steepness of the bentazone curve ([Figure 1](#fig-curves)): 10 g/ha of
bentazone affects about 0.003 of the endpoint on its own, so under
Independent Action it removes almost none of the glyphosate dose needed.
A mixture of these herbicides is therefore closer to the more toxic of
the two acting alone than to a sum of their effects, which is a property
of this pair of curves and not of Independent Action in general.

The rows of each curve are ordered from one axis to the other, so
[`geom_path()`](https://ggplot2.tidyverse.org/reference/geom_path.html)
draws it without further sorting; where a herbicide is drawn on a log
scale, keep only the rows with a positive concentration in the column
plotted on that axis.

## The contribution of each herbicide

[`additive_contribution()`](https://open-aims.github.io/msPAF/dev/reference/additive_contribution.md)
divides the joint proportion among the stressors, returning one row per
scenario and herbicide. The absolute contribution is the part of the
joint proportion attributable to that herbicide, and the relative
contribution expresses that part as a percentage of the joint
proportion.

``` r

additive_contribution(fits, fixed_conc = list(bentazone = c(10, 30),
                                              glyphosate = 40))
#>   scenario   stressor conc  proportion additive_proportions
#> 1        1  bentazone   10 0.003463798            0.1875862
#> 2        1 glyphosate   40 0.184762425            0.1875862
#> 3        2  bentazone   30 0.437708300            0.5415987
#> 4        2 glyphosate   40 0.184762425            0.5415987
#>   relative_contribution absolute_contribution
#> 1              1.840231           0.003452021
#> 2             98.159769           0.184134222
#> 3             70.317893           0.380840780
#> 4             29.682107           0.160757898
```

With bentazone at 10 g/ha, glyphosate accounts for 98 per cent of the
joint proportion affected; raising bentazone to 30 g/ha reverses the
ranking, with bentazone accounting for 70 per cent. A share of this kind
is not a property of the herbicide by itself, since it depends on the
doses of both, which is why a contribution is reported for a stated
scenario and not for a mixture in general. Contributions are returned
without interval limits.

## Other classes of fitted curve

A curve fitted with [`stats::glm()`](https://rdrr.io/r/stats/glm.html),
`bayesnec` or `brms` is passed as above, and the additive functions
dispatch on its class. The arguments differ between classes, however,
because they are passed to `toxval` unchanged: a `drc` or `glm` fit
takes bootstrap controls such as `seed` and `n_boot`, while a `bayesnec`
or `brms` fit draws from its posterior and takes `resolution` instead. A
list mixing classes can therefore be passed only those arguments that
the methods for each of its fits accept.

Either mixture model may be used with any of these classes, chosen with
the `model` argument. Concentration addition applies where the stressors
share a mode of action, which bentazone and glyphosate do not, so it is
not demonstrated here; the [Species sensitivity
distributions](https://open-aims.github.io/msPAF/dev/articles/species-sensitivity-distributions.md)
vignette works through both models on mixtures meeting each condition.
Concentration addition also requires a concentration scale on which zero
means absence, which rules out a stressor such as temperature in
degrees.

The estimates above apply to the dry matter of white mustard under the
conditions of this experiment ([Christensen et al.
2003](#ref-christensen2003)), and they describe the effect on one
species. A proportion obtained from concentration-response fits does not
estimate the proportion of species affected in a community, which is
what a species sensitivity distribution estimates.

## References

Christensen, M. G., H. B. Teicher, and J. C. Streibig. 2003. “Linking
Fluorescence Induction Curve and Biomass in Herbicide Screening.” *Pest
Management Science* 59 (12): 1303–10. <https://doi.org/10.1002/ps.763>.

Fisher, Rebecca, Diego R. Barneche, Gerard F. Ricardo, and David R. Fox.
2024. “bayesnec: An R Package for Concentration-Response Modeling and
Estimation of Toxicity Metrics.” *Journal of Statistical Software* 110
(5): 1–41. <https://doi.org/10.18637/jss.v110.i05>.

Ritz, Christian, Florent Baty, Jens C. Streibig, and Daniel Gerhard.
2015. “Dose-Response Analysis Using R.” *PLoS ONE* 10 (12): e0146021.
<https://doi.org/10.1371/journal.pone.0146021>.
