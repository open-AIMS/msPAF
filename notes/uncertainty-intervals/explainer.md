# Intervals for the joint proportion affected

Three questions came up while intervals were added to the additive functions, and the
answers are not visible from the code. The first is why an interval for the joint
proportion affected is computed from each stressor's draws rather than from each
stressor's interval. The second is why the uncertainty of a stressor fixed by
concentration is propagated into the interval for a free stressor, rather than that
stressor being held at its point estimate. The third is why `additive_hc()` computes
intervals only when every stressor but one is fixed, when draws could be paired across
the fits of two free stressors as readily as across one.

## The method in use

Each fitting package gives a set of plausible values for a stressor, a bootstrap sample
for a species sensitivity distribution (SSD) and a posterior draw for a `bayesnec` fit.
Either is called a draw here. The draws of each separately fitted object are permuted
independently, paired one to one across stressors, and the Independent Action equation
`1 - prod(1 - p)` is applied to every pair. The interval limits are the 2.5% and 97.5%
quantiles of the resulting joint proportions. The point estimate is unchanged: it remains
Independent Action applied to each stressor's point estimate, as `ssdtools` also does.

Where several stressors are levels of one joint `bayesnec` fit (#40), their draws share
one permutation, so each pair keeps the levels of the same posterior draw together. This
preserves any dependence present in the supplied posterior, including that expected from
the shared curve parameters planned in open-AIMS/bayesnec#675. Dependence lost upstream,
for example through model averaging each level separately, cannot be recovered in msPAF
(open-AIMS/bayesnec#617).

## Combining each stressor's limits

Independent Action is increasing in every stressor's proportion. Applying it to the lower
limits of all stressors, and again to the upper limits, therefore returns the smallest and
the largest joint proportion anywhere in the rectangle that the stressors' marginal
intervals define. That is the range of the function over a box, which is interval
arithmetic rather than inference, and it is not a confidence interval for the joint
proportion at any level. It is the interval that would be correct only if every stressor
reached its own extreme in the same draw. Its coverage therefore exceeds the level asked
for, by a greater margin as stressors are added, and no stated level describes it.

The distinction matters because the calculation is easy to perform on published values: a
reader with two hazard concentrations and their confidence limits can combine the limits
without any draws, and the result looks like an interval. For boron at 2 mg/L and cadmium
at 0.5 µg/L, the two SSDs affect 0.083 and 0.170 of species, for a joint proportion of
0.238. Pairing 999 draws gives 0.119 to 0.351. Combining the limits gives 0.084 to 0.394,
which is about 37% wider. The width is the symptom and not the fault.

## Uncertainty of a stressor fixed by concentration

`additive_hc()` solves for the concentration of one free stressor with every other
stressor fixed. Two methods are available for its interval, and both are defensible. The
uncertainty of each fixed stressor can be propagated, so that the proportion the free
stressor must contribute differs from draw to draw; or each fixed stressor can be held at
its point estimate, so that the interval reflects the free stressor's own uncertainty
alone.

The first method is used, and the difference is not small. With cadmium fixed at
0.12 µg/L, which alone affects 3.8% of species, and a target joint proportion of 0.1,
the boron concentration is 1.58 mg/L. Propagating cadmium's uncertainty gives 0 to
4.21 mg/L. Holding cadmium at its point estimate gives 0.51 to 4.12 mg/L.

The lower limit of zero is not a defect. In 2.7% of the paired draws, cadmium alone
affects 10% or more of species, so no boron at all is needed to reach the target, and the
free stressor's concentration in those draws is zero. A lower limit of zero is the correct
statement that the target may already be exceeded by the fixed stressors alone. Holding
cadmium at its point estimate conceals that, because a single value of cadmium's
proportion can only ever require one value of boron.

## Intervals for a co-dependence curve

`additive_hc(ci = TRUE)` stops unless every stressor but one is fixed. The restriction
does not come from the pairing, which is the same calculation however many stressors are
free. It comes from there being no single quantity for the limits to describe once two
stressors are free.

With one free stressor, each returned row is one concentration, conditional on fixed
values that are the same in every draw. Pairing therefore gives one concentration per
draw, and the limits are quantiles of those concentrations.

With two or more free stressors, the result at each target proportion is a co-dependence
curve rather than a point, so each paired draw gives a whole curve. Quantiles of a set of
curves are defined only once a direction of variation is chosen, and two obstacles follow
from that. The rows of a returned curve are the grid crossings found for the point
estimate, together with the axis points appended to each curve, and the curve of each draw
crosses at different concentrations; the row in one draw that corresponds to a given
returned row is therefore undefined, and nothing attaches a limit to that row. Reducing
the curves to one number is also a choice the user must state rather than one the function
can make. Taking quantiles of one stressor's concentration at a stated concentration of
the other is the calculation already performed when that stressor is fixed, while a band
around the curve in two dimensions requires both a parameterisation, such as rays from the
origin, and a ruling on whether the stated coverage applies at each point of the
curve or to the curve as a whole.

The conditional interval is available. Passing a sequence of concentrations for one
stressor through `fixed_conc` returns points of the same co-dependence curve with limits
on the free stressor at each of them, so the band is read one axis at a time:

```r
additive_hc(list(boron = fit_b, cadmium = fit_c), proportion = 0.1,
            fixed_conc = list(cadmium = seq(0.01, 0.12, length.out = 20)),
            ci = TRUE)
```

A band around a curve with two or more free stressors therefore waits on #14, which
decides the shape of the output for more than two stressors, and on a ruling on the
parameterisation and the coverage described above.

## Possible use

A frequently asked question on why a joint interval cannot be obtained from two published
intervals, a second on why intervals stop at one free stressor and how to obtain the
conditional interval instead, and a vignette section on reading the interval of a free
stressor when the fixed stressors are themselves uncertain.

## Provenance

`demo.R` reproduces every number above. It was run from the package root on Windows with
R 4.5.1, ssdtools 2.7.0, ssddata 2.0.0.9000, toxval 2.0.0 (`predev`) and bayesnec 3.0.0,
at `set.seed(16)` with 1,000 bootstrap replicates for each SSD. The draw counts differ
slightly between stressors, because `ssd_hp()` returned 1,000 samples for boron and 997
for cadmium, and pairing truncates to the smaller count.
