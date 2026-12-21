# The co-dependence surface returned by `additive_hc()`

A stressor that `additive_hc()` solves for, rather than holding at a value given in
`fixed_prop` or `fixed_conc`, is free. With two free stressors the target proportion is
met along a co-dependence curve, and the rows of the result are ordered so that
`ggplot2::geom_path()` draws it from one axis to the other. Where a third stressor is
also free the target is met on a surface instead, called here the co-dependence surface.
This note records what `additive_hc()` returns for such a surface, and why the plotting
recipe for the curve does not apply to it.

## The shape of the result

The set of concentrations at which the joint effect equals the target has one dimension
fewer than the number of free stressors. Two free stressors give a curve in the plane of
the two concentrations, three give a two-dimensional surface in the three concentrations,
and `k` give a surface of `k - 1` dimensions.

`additive_hc()` samples that set rather than describing it. It solves for each free
stressor in turn over a grid of the others, keeps the grid intervals in which the joint
effect crosses the target, and appends one axis point per free stressor, at which every
other free stressor is at concentration 0.

## The row order

The rows of each target are sorted by the fixed concentrations, then by the axis position,
then by the first free stressor ascending and the remaining free stressors descending.
With two free stressors that order is a path from one axis to the other, because the curve
is monotone in both concentrations. With three it is a sort and not a path, because no
single sequence visits the points of a surface in order.

Two and three CCME SSDs were run at targets of 0.01, 0.05, 0.1 and 0.2 with `n_prop = 30`,
and the step from each row to the next was counted as a reversal where it changed sign in
a concentration column. A path has no reversals.

| Target | Rows, two free | Rows, three free | Reversals, boron | Reversals, cadmium | Reversals, chloride |
|---|---|---|---|---|---|
| 0.01 | 56 | 1137 | 0 | 390 | 441 |
| 0.05 | 56 | 1137 | 0 | 418 | 419 |
| 0.10 | 56 | 1185 | 0 | 420 | 449 |
| 0.20 | 56 | 1224 | 0 | 438 | 457 |

The reversal counts are for the three-stressor runs. Neither concentration reverses in the
two-stressor runs. The first free stressor never reverses in either, because the rows are
sorted by it; the other two reverse between 390 and 457 times per target, so a path drawn
through the rows doubles back across the surface between almost every consecutive pair of
points.

## Points returned per target

The proportions at which each free stressor is evaluated are drawn afresh for each target,
from near zero to a little above it, so each target searches its own concentrations. The
two-stressor search covers 30 slices in each of two sweeps, 60 in all, of which 54
returned a point at each of the four targets, the remaining two rows being the axis points.
The three-stressor search covers 900 slices in each of three sweeps, 2700 in all, of which
between 1134 and 1221 returned a point, with three axis points. The number of rows
therefore varies with the target, by 8% across the four targets measured.

## The counts recorded when the issue was opened

Issue #14 recorded 1029 rows at a target of 0.05 against 357 at 0.10, from three CCME SSDs
at `resolution = 30`, the argument since renamed `n_prop`. A returned row was then a grid
point whose joint effect fell within `diff_error` of the target, so the count depended on
how many grid points happened to land near it, and the grid is rescaled per target. Since
#7 each row is a linear interpolation of the crossing within a grid interval, so the count
follows the number of intervals in which the joint effect crosses the target. The swing by
a factor of three between the two targets is not reproduced.

## Accuracy of the returned concentrations

The concentrations of every returned row were put back through
`ssdtools::ssd_hp(proportion = TRUE)` and combined by Independent Action, which avoids
`hp_fun()`. The largest relative departure from the target was 0.52% for two free
stressors and 0.91% for three, both inside the 1% default `diff_error`.

## Provenance

`demo.R` reproduces every number above. It was run once on 2026-12-21 against the `predev`
branch at `bbbb00e`, with ssdtools 2.7.0, ssddata 2.0.0.9000 and R 4.5.1 on Windows, with
`set.seed(1)` set before fitting. The fits are `ccme_boron`, `ccme_cadmium` and
`ccme_chloride` from ssddata, fitted with the `ssd_fit_dists()` defaults. All three are
SSDs, so toxval was not exercised and the counts for concentration-response fits were not
measured. No target above 0.2, and no value of `n_prop` other than 30, was run.
