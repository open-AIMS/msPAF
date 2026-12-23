# Solving the joint proportion affected in every draw

Under concentration addition the joint proportion affected is the `p` at which a
scenario's concentrations are one toxic unit in total, so it is found by solving
`sum(C_i / HC_p,i) = 1` rather than by combining each stressor's own proportion.
`additive_hp(model = "ca")` solves that for the point estimate with
`stats::uniroot()`. Until #60 it refused `ci = TRUE`, because an interval needs the
same solve in every draw, and `hc_draws()` returns every draw at once for a given
proportion: a root find per draw would call it once per iteration per draw.

The implementation instead evaluates `hc_draws()` on one grid of proportions and
interpolates each draw's crossing on that grid, as `additive_predict(model = "ca")`
already does for the point estimate. This note records the measurements that chose
the grid, because the issue left three questions open and the measurements answered
all three.

## The fits and scenarios

Two `ssddata` species sensitivity distributions were fitted with
`ssdtools::ssd_fit_dists()`, boron and cadmium from `ccme_boron` and `ccme_cadmium`.
Five scenarios of fixed concentrations were chosen to span the proportion axis, from
a joint estimate of 0.025 to one of 0.990. Hazard concentrations were drawn at 1,000
bootstrap replicates, paired once across the two fits with `pair_draws()`, and each
draw's crossing of one toxic unit was interpolated on the grid. `measurements.R`
reproduces all of it. The numbers below were computed on `feature/60-ca-hp-intervals`
with ssdtools 2.7.0, ssddata 2.0.0.9000, toxval 2.0.0.9000 and R 4.5.1, on
2026-12-23.

A caution on what this covers: both fits are species sensitivity distributions, so
no draw was censored, and the run times are ssdtools bootstrap times rather than the
posterior draws of a `bayesnec` fit. A concentration-response fit was not
measured here.

## The width of the grid

The grid spans the whole of `ca_proportion_range`, from 1e-10 to 1 - 1e-10, rather
than being narrowed around the point estimate. Over 200 points that is a spacing of
0.064 on the normal quantile scale, and the interpolated proportion departed from
the `uniroot()` estimate by at most 1.3e-05 in relative terms across the five
scenarios. Narrowing the grid to four normal quantiles either side of the estimates
changed that to 1.3e-05, and to two quantiles either side, 1.2e-06.

Narrowing therefore buys about an order of magnitude of precision that no use of a
proportion affected needs, and it removes the property that makes the wide grid easy
to reason about: on the full range, a draw is unbracketed only where its own
crossing is outside the proportions the point estimate itself searches.

Run time does not argue for narrowing either, because most of it is the bootstrap
rather than the number of proportions. One `hc_draws()` call on one of these
distributions at 1,000 replicates took 8.3 s at 50 grid proportions, 11.0 s at 100
and 16.9 s at 200.

## A draw that crosses outside the grid

The remaining question was what a draw contributes when its crossing falls outside
the grid. Two treatments were compared: holding the draw at the bound it fell
outside, as the point estimate is held, or dropping it as missing and reporting the
share through `warn_missing()`.

In the most extreme of the five scenarios, with a joint estimate of 0.990, 1 of 999
draws never fell to one toxic unit within the grid (Figure A, the red curve). The
upper limit was 0.999991216 when that draw was held at the bound and 0.999991082
when it was dropped, and the lower limit was 0.94353285 either way (Figure B, where
the two marks coincide). In the other four scenarios every draw was bracketed, so
the two treatments were identical.

![Figure A](grid-end-A.png)

![Figure B](grid-end-B.png)

That the two agree to six figures is a property of the bounds rather than of these
fits. A draw held at the upper bound is reported at 1 - 1e-10, and a draw dropped
can only lift the quantile of the draws that remain towards the same place, so the
two treatments cannot differ by more than 1e-5 in the proportion affected at the
upper end. At the lower end both are below 1e-10. The choice was made for
consistency: the draws are held at the bound, because that is what the point
estimate does, and one warning gives the share of draws affected.

## The spread of the draw-wise crossings

The spread of the draw-wise crossings is narrow on the normal quantile scale, which
is why the wide grid is not wasteful in practice. Measured as the largest distance
from the estimate to any draw's crossing, it was 1.53, 0.75, 0.72 and 1.27 normal
quantiles for the four scenarios whose draws were all bracketed, and 3.41 for the
scenario at 0.990. A grid of two quantiles either side of the estimate would have
missed draws in two of the five scenarios, and three quantiles in one of them, which
is the second reason the grid was not narrowed: the width that would be safe is not
knowable before the draws are taken.

## A stressor fixed by proportion

Under Independent Action a fixed proportion is an exact input, so where every
stressor is fixed by proportion both joint limits equal the estimate. Under
concentration addition the same scenario still has an interval, because the
toxic-unit sum needs a concentration, and for a fixed proportion that concentration
is a hazard concentration of the stressor's own fit. `ca_hp_intervals()` draws it
alongside the grid, so the numerator and the denominator of that stressor's toxic
unit come from one draw. `ca_intervals()`, which
serves `additive_hc()`, already treated a proportion-fixed stressor this way.

With boron and cadmium each fixed at a proportion of 0.05, the joint estimate is
0.106, above the 0.05 either was fixed at because together they are two toxic units
at that proportion, and the limits are 0.084 and 0.145.
