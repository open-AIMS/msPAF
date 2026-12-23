# Mixture models

## The mixture models

The additive functions of `msPAF` combine the stressors supplied to them
by a mixture model of de Zwart and Posthuma ([2005](#ref-dezwart2005)),
selected with the `model` argument. Independent Action, or response
addition (`model = "ia"`, the default), multiplies the unaffected
fractions of the stressors. Concentration addition (`model = "ca"`) sums
their toxic units. Which of them applies is a property of the stressors
and not of the fitted objects, and `msPAF` tests none of the conditions
given below, so a call made under the wrong model returns a joint effect
with no warning.

Here we give what each model assumes, how a mixture is assigned to one
of them, and why the direction of the difference between them cannot be
anticipated. The conditions apply to any fitted object `msPAF` accepts,
so this vignette uses none, and the [Species sensitivity
distributions](https://open-aims.github.io/msPAF/dev/articles/species-sensitivity-distributions.md)
vignette estimates under both models from fitted distributions. For the
additive functions themselves, see the [Getting
started](https://open-aims.github.io/msPAF/dev/articles/getting-started.md)
vignette.

## Independent Action

Independent Action estimates the joint proportion affected from the
proportion affected by each stressor on its own, as `1 - prod(1 - p_i)`
(the complement of the product of the unaffected fractions). A stressor
appears in that product only as the proportion it affects, so the
stressors need not be measured on comparable concentration scales, or in
units of one kind (e.g. a contaminant in µg/L combined with a
temperature in degrees).

Two conditions are needed for that product to be the joint proportion
affected ([Zwart and Posthuma 2005](#ref-dezwart2005)). The stressors
must act by different modes of action, so that exposure to one of them
does not alter the sensitivity of a species to another. The rankings of
species sensitivity must also be independent across the stressors, so
that a species in the affected fraction for one stressor is no more
likely than any other species to be in the affected fraction for the
next. The second condition is the harder of them to satisfy for a
species sensitivity distribution, because sensitivity to two
contaminants may be positively correlated across species through a
shared trait (e.g. body size or respiration rate), and a positive
correlation would make the product an overestimate of the joint
proportion affected. The size of that overestimate cannot be assessed
from fitted distributions, which record no information about which
species are sensitive to a second contaminant.

## Concentration addition

Concentration addition treats each stressor as a dilution of the others.
At a proportion affected `p`, the joint concentrations are those
satisfying `sum(C_i / HC_p,i) = 1`, where `HC_p,i` is stressor `i`’s own
hazard concentration at `p`. Each term of that sum is a toxic unit (the
concentration of a stressor as a fraction of the concentration at which
it would affect the proportion `p` by itself). The joint proportion
affected is the `p` at which the toxic units sum to one, which
`additive_hp(model = "ca")` finds with
[`stats::uniroot()`](https://rdrr.io/r/stats/uniroot.html) (one solve
for each scenario). `additive_hc(model = "ca")` returns the
concentrations instead, by dividing the toxic units among the stressors
that have not been fixed, so one function inverts the other by
construction.

Each `HC_p,i` is estimated from that stressor’s own fitted object at the
proportion being solved for. This is the equal-effect form of
concentration addition, and not the pooled form (in which the
concentrations are scaled by one reference potency and the proportion
affected is estimated from a single distribution). The pooled form is
the special case in which the distributions share a slope, and a
model-averaged `fitdists` object has no single slope ([Thorley et al.
2025](#ref-thorley2025)).

Concentration addition needs one assumption that Independent Action does
not. Solving `sum(C_i / HC_p,i) = 1` evaluates the `p`-th percentile of
the distribution of each stressor, and those percentiles describe one
species only where sensitivity is completely positively correlated
across the stressors ([Zwart and Posthuma 2005](#ref-dezwart2005)).
Independent Action and concentration addition therefore assume opposite
extremes of a correlation that is typically unknown, which is a second
reason, next to the mode of action, for treating the choice between them
as a judgement about the stressors. For a concentration–response fit
there is a single species and no such assumption arises, so
`model = "ca"` is then Loewe additivity as ordinarily defined.

## Stressors without a toxic unit

A toxic unit presumes that a concentration of zero means absence of the
stressor, and that potency scales from zero. Temperature in degrees has
neither property: 0 °C is not the absence of temperature, and an
exposure at 28 °C is not twice an exposure at 14 °C. Concentration
addition therefore does not apply to temperature as a stressor, and the
case of Negri et al. ([2020](#ref-negri2020)), which combined one
contaminant with elevated sea temperature to adjust tropical marine
guideline values, uses Independent Action for that reason. Nothing in a
fitted object records the units of its predictor, so `msPAF` cannot
check this, and the requirement is on the caller.

## The mode of action condition

Assigning a mixture to one of the models starts from the mode of action
of each stressor. Where the stressors share one, `model = "ca"` applies
and a single call is enough; where each has a different mode of action,
`model = "ia"` applies and is the default.

A mixture whose stressors fall into more than one mode of action group
fails the condition of each model taken as a whole, and de Zwart and
Posthuma ([2005](#ref-dezwart2005)) propose a two-step mixed model for
it: the stressors are first assigned to toxic mode of action groups
(stressors acting on one molecular target, e.g. the photosystem II
herbicides), concentration addition is applied within each group, and
Independent Action then combines the groups. Warne et al.
([2020](#ref-warne2020)) apply that scheme to pesticides in deriving the
Pesticide Risk Baseline for Great Barrier Reef catchments, grouping the
pesticides monitored there by mode of action before combining the
groups. Each `msPAF` call uses a single model, however, so a mixture of
this kind is run as two calls; the [Species sensitivity
distributions](https://open-aims.github.io/msPAF/dev/articles/species-sensitivity-distributions.md)
vignette works one through.

## The direction of the difference

Neither model gives the larger joint proportion affected in general, and
the direction depends on the spread of the fitted distributions. Take
two identical lognormal distributions with log-scale standard deviation
`sigma`, and put each stressor at its own 50 per cent hazard
concentration. Independent Action gives `1 - 0.5 * 0.5 = 0.75` whatever
`sigma` is, while concentration addition requires the toxic units to sum
to one with both concentrations at the median, which rearranges to a
joint proportion affected of `pnorm(log(2) / sigma)`. The expressions
cross where `sigma` is `log(2) / qnorm(0.75)`.

``` r

log(2) / qnorm(0.75)
#> [1] 1.027662
```

Concentration addition estimates the larger joint proportion below that
value and the smaller one above it. A rough spread of a fitted
distribution, which would equal `sigma` for a lognormal distribution, is
`log(HC50 / HC5) / qnorm(0.95)`, and comparing it with 1.028 indicates
which way the difference runs for the fits in hand; the [Species
sensitivity
distributions](https://open-aims.github.io/msPAF/dev/articles/species-sensitivity-distributions.md)
vignette does this for three herbicide distributions. In a mixture of
three or more stressors the proportions themselves also affect the
direction, so the comparison is a guide and not a rule.

## Further information

[`additive_contribution()`](https://open-aims.github.io/msPAF/dev/reference/additive_contribution.md)
divides the joint proportion affected among the stressors under either
model. Its `method` argument chooses how the division is made under
Independent Action (`"proportional"`, the default, or `"log"`), and is
refused under concentration addition, where the share of a stressor is
its toxic unit.

`additive_hp(ci = TRUE)` obtains its limits differently under each
model. Under Independent Action the drawn proportions are combined
within each draw, so a scenario in which each stressor is fixed by
proportion has no uncertainty to propagate and its limits meet the
estimate. Under concentration addition the proportion at which the toxic
units sum to one is solved within each draw, on a grid of 200
proportions, and a stressor fixed by a proportion contributes its own
drawn concentration at that proportion, so the limits separate from the
estimate even then. A draw whose crossing falls outside the grid is held
at the bound it fell outside, which `msPAF` warns about.

## References

Negri, Andrew P., Rachael A. Smith, Olivia King, Julius Frangos, Michael
St. J. Warne, and Sven Uthicke. 2020. “Adjusting Tropical Marine Water
Quality Guideline Values for Elevated Ocean Temperatures.”
*Environmental Science & Technology* 54 (2): 1102–10.
<https://doi.org/10.1021/acs.est.9b05961>.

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
