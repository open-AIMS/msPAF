# Uncertainty in the additive functions

msPAF will report confidence intervals for the joint proportion affected and for the
concentrations its additive functions estimate (issue #16). This plan is for collaborators.
A separate specification, written for Claude to implement from, contains the algorithms
and test lists; it is not needed for this review.

## Purpose

msPAF will report a confidence interval alongside each estimate that the additive
functions return, when a user asks for one. The joint proportion affected is the proportion
affected by all stressors together, from the Independent Action equation. At present every
additive function keeps only the point estimate of each stressor and discards its
uncertainty, although each fitting package already computes it. ssdtools bootstraps a
species sensitivity distribution (SSD) on request, and toxval returns the
posterior draws of a `bayesnec` fit and the bootstrap replicates of a `drc` or `glm` fit. A
joint proportion affected of 0.24 reads very differently if its interval is 0.12 to 0.35
than if it is 0.23 to 0.25, and at present a user cannot tell which.

The maintainer approved the three recommendations below on #16 on 2026-12-17.

## Combining the uncertainty of several stressors

The interval for a joint proportion is computed from the individual bootstrap samples or
posterior draws of each stressor, not from each stressor's interval. Each fitting package
gives a set of plausible values for each stressor; we call one such value a draw, whether
it comes from a bootstrap sample or a posterior draw. msPAF will put each stressor's draws
in random order, pair them one to one across stressors, apply the Independent Action
equation `1 - (1 - p1)(1 - p2)` to every pair, and take the 2.5% and 97.5% quantiles of the
results.

A shorter calculation, applying the equation to the two lower limits and again to the two
upper limits, assumes that both stressors are at their lower limit together, and at their
upper limit together. That is unlikely when the fits are independent, so the shorter
calculation gives intervals that are too wide.
We measured the difference on the boron and cadmium SSDs from `ssddata` (1,000 bootstrap
samples each, one seed), at 2 mg/L boron and 0.5 µg/L cadmium. The joint proportion
affected is 0.238. Pairing the draws gives an interval of 0.119 to 0.351; applying the
equation to the limits gives 0.084 to 0.394, about 37% wider.

The point estimate does not change. It stays the joint proportion computed from each
stressor's point estimate, as now, so a call without intervals returns exactly what it
returns today. ssdtools follows the same convention: its estimate comes from the fitted
model, and only its limits come from the bootstrap. The median of the paired draws, 0.230
in the example above, is not used, because it would make the estimate depend on the random
seed and differ between a call with intervals and one without.

## Independence of the fits

msPAF will treat the fits for different stressors as independent, and pair their draws at
random. This is correct when each stressor was fitted to its own data, as for two SSDs
built from separate toxicity databases, or two concentration-response experiments. It is
not correct when two fits share data, for example two contaminants tested on one species
in a single experiment with a common control group. There, a draw in which the control
response happens to be high affects both fits at once, and random pairing ignores that
link. With positive dependence from a shared control, independent pairing is expected
to give too narrow an interval for the joint proportion. This follows from the sign
of the dependence and has not been measured. msPAF cannot detect shared data.
For a joint fit supplied once, msPAF keeps the levels of each posterior draw
together (#40). This preserves any dependence in the supplied draws, including
that expected from shared curve parameters planned in open-AIMS/bayesnec#675.
Dependence lost upstream through separate model averaging by level cannot be
recovered here (open-AIMS/bayesnec#617).

The first decision needed is whether msPAF may assume that the fits are independent, and
say so in the documentation. The alternative is to offer intervals only where independence can be checked,
which in practice is nowhere. We recommend assuming independence and stating the
assumption, with the shared-control example, in the help page of each additive function.

## Intervals in each function

Each additive function answers a different question, so the interval is placed on a
different quantity in each. A stressor is fixed by concentration when it is given in
`fixed_conc`, fixed by proportion when it is given in `fixed_prop`, and free when it is
given in neither, so that `additive_hc()` solves for its concentration.

| Function | Interval reported on |
|---|---|
| `additive_hp()` | the joint proportion affected; also the concentration of any stressor fixed by proportion |
| `additive_predict()` | the concentration of each stressor; the joint proportion has no uncertainty |
| `additive_hc()` | the concentration of the one stressor left free, when all others are fixed |
| `additive_contribution()` | none in this work |

`additive_hp()` takes concentrations and returns the joint proportion affected, so the
interval is on that proportion. A stressor fixed by proportion (with `fixed_prop`)
contributes exactly the proportion given, so it adds no uncertainty to the joint
proportion. Its estimated concentration does have an interval, taken from that stressor's
own fit.

`additive_predict()` works the other way round. It takes a grid of proportions, finds each
stressor's concentration at each proportion, and combines the proportions. The joint
proportion is computed from the proportions the user supplied, so it is exact and has no
interval. The uncertainty is in the concentrations, and each concentration's interval
comes from its own fit, as `hc_fun()` already returns it. Issue #16 proposed combining
draws across the whole grid here; that would add nothing, because no estimated quantity
depends on more than one fit. A user who wants the uncertainty of the joint proportion at
the estimated concentrations can pass those concentrations to `additive_hp()`.

The second decision needed is whether `additive_predict()` should report intervals on the
concentrations only. We recommend it, because its joint proportion is exact.

`additive_hc()` returns the concentrations at which the joint proportion equals a target,
and with two or more free stressors these form a curve. However, with one free stressor, and every
other stressor fixed by concentration or by proportion, the answer is a single
concentration, and its interval follows from the draws. For each draw, the proportion the
free stressor must contribute is found from the fixed stressors' proportions in that draw,
and the free stressor's concentration is then found on its own curve in that draw.

We tried this on the same SSDs, with cadmium fixed at 0.12 µg/L (which alone affects 3.8%
of species) and a target of 0.1. The boron concentration is 1.58 mg/L, with an interval of
0 to 4.21 mg/L. The lower limit is zero because in 2.7% of the draws cadmium alone affects
10% of species or more, so no boron is needed to reach the target. Holding cadmium at its
point estimate and using only boron's uncertainty gives 0.51 to 4.12 mg/L, so the
uncertainty of the fixed stressor matters.

With two or more free stressors, however, an interval for a curve needs a further choice:
the direction along which it is measured. Holding one stressor at each point of the curve and finding
the interval of the other is one option; measuring along lines from the origin is another.
Neither is obviously right, and #14, which documents the shape of the curve output, has
not yet been done.

The third decision needed is whether `additive_hc()` should offer intervals only when one
stressor is left free, and refuse a request for intervals otherwise. We recommend it, and
returning to curves with two or more free stressors after #14.

`additive_contribution()` is left out of this work. An interval on a share of the joint
proportion raises its own questions, such as whether the shares in one draw should still
sum to 100%, and no user has asked for it. Until it is added, the function will refuse a
request for intervals rather than ignore it.

## Arguments and output

Intervals are requested with `ci = TRUE`, are off by default, and leave the output
unchanged when they are off. Three arguments are added to `additive_hp()`,
`additive_predict()` and `additive_hc()`, with the names and defaults ssdtools uses:

- `ci`, whether to compute intervals (default `FALSE`);
- `level`, the confidence level (default 0.95);
- `nboot`, the number of draws used for each stressor (default 1,000).

For an SSD, `nboot` is the number of bootstrap samples. For a `bayesnec` fit, `nboot`
posterior draws are chosen at random from those the fit contains, usually 2,000 or more.
For a `drc` or `glm` fit, it is the number of bootstrap replicates toxval draws. Each interval
column is named after the column it qualifies, with `_lcl` or `_ucl` added. For example,

```r
additive_hp(fits, fixed_conc = list(boron = 2, cadmium = 0.5), ci = TRUE)
#>   boron cadmium additive_proportions additive_proportions_lcl additive_proportions_ucl
#> 1     2     0.5                0.238                    0.119                    0.351
```

and, with cadmium fixed by proportion instead,

```r
additive_hp(fits, fixed_conc = list(boron = 2), fixed_prop = list(cadmium = 0.05),
            ci = TRUE)
```

adds `cadmium_lcl` and `cadmium_ucl` for the cadmium concentration that affects 5% of
species, and an interval on the joint proportion that reflects boron's uncertainty only.

Bootstrapping makes a call slower. For boron and cadmium at one concentration each,
bootstrapping both SSDs 1,000 times took 12 s on a desktop computer. A `bayesnec` fit needs no new fitting,
because its draws already exist; evaluating them takes about 3 s for a single model and
about 17 s for a model average. Results with intervals vary slightly from run to run
unless the user sets a seed with `set.seed()`.

## Order of the work

The work is organised into three steps in one pull request to `predev`.

1. `additive_hp()` with intervals. This adds the internal functions that obtain aligned
   draws from each fit class, which the later steps reuse, and the three arguments. It is
   first because it needs no search over a grid, so it is the simplest place to establish
   the draw-level method. It also makes `additive_contribution()` refuse `ci`. It is done
   when a test reproduces the interval from the draws computed independently, when a call
   without intervals returns the same values as before, and when a scenario with every
   stressor fixed by proportion returns an interval of zero width.
2. `additive_predict()` with intervals on the concentrations. Its purpose is to add each
   stressor's own interval to the grid. It is done when each concentration's limits
   equal those `hc_fun()` returns for that stressor and proportion.
3. `additive_hc()` with one free stressor. Its purpose is an interval for the concentration
   of a single free stressor, with every other stressor fixed. It is done when a test
   reproduces, from draws computed by hand, the interval for boron with cadmium fixed at
   0.12 µg/L, and a request with two free stressors gives a clear error.

Documentation of the new columns in the help pages and NEWS goes with each step. #14 then
documents the output for three or more stressors, including these columns.

## Provenance

The numbers in this document come from `planning/uncertainty-demo.R`, run on Windows with
R 4.5.1, ssdtools 2.7.0 and toxval 2.0.0 (`predev`).
