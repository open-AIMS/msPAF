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
stressor in turn over a grid of the others, returns rows where the joint effect crosses the
target along that stressor or falls within `diff_error` of it, and appends one axis point
per free stressor, at which every other free stressor is at concentration 0.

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

## The kinds of returned row

The grid is divided into slices, one for each combination of the values of the stressors
other than the one being solved for, and the joint effect is read along that stressor's
concentrations within each slice. The slices for one free stressor are a sweep, and there is
one sweep per free stressor. A slice returns rows of three kinds, only one of which is an
interpolation.

The first kind is a grid row whose joint effect equals the target exactly. The second is a
linear interpolation between two adjacent grid rows whose joint effects fall on either side
of the target, one row for each such interval, so a slice that crosses the target more than
once returns more than one row. The third applies only to a slice with neither: the grid row
whose joint effect is closest to the target, returned where that effect is within
`diff_error` of the target, and no row otherwise.

A row of the third kind is a point of the grid rather than a crossing, and it is returned
where the joint effect approaches the target without crossing it. Such a row was returned at
three of the four targets measured below. A slice can also stop short of a crossing where a
concentration-response fit's hazard concentrations are censored, because the search does not
interpolate across a censored grid row; all three fits here are SSDs, so that case was not
measured.

## Points returned per target

The proportions at which each free stressor is evaluated are drawn afresh for each target,
from near zero to a little above it, so each target searches its own concentrations. The
two-stressor search covers 30 slices in each of two sweeps, 60 in all, of which 54 returned
a row at each of the four targets. Every one of those rows is an interpolated crossing, and
the two remaining rows of the 56 are the axis points. The three-stressor search covers 900
slices in each of three sweeps, 2700 in all, of which between 1134 and 1221 returned a row,
and three axis points are appended to each target.

| Target | Slices returning a row | Interpolated crossings | Closest grid points | Rows returned |
|---|---|---|---|---|
| 0.01 | 1134 | 1053 | 81 | 1137 |
| 0.05 | 1134 | 1134 | 0 | 1137 |
| 0.10 | 1182 | 1140 | 42 | 1185 |
| 0.20 | 1221 | 1194 | 27 | 1224 |

The counts are for the three-stressor runs, and the rows returned are the slices returning a
row plus the three axis points. No joint effect equalled a target exactly in either the
two-stressor or the three-stressor runs, and no slice returned more than one row, so each
row here came from its own slice; a slice with two crossings would make the rows outnumber
the slices that produced them. The joint effect computed on the grid at a closest grid point
departed from its target by at most 0.91%, inside the 1% default `diff_error`. The number of
rows varies with the target, by 8% across the four targets measured.

## The counts recorded when the issue was opened

Issue #14 recorded 1029 rows at a target of 0.05 against 357 at 0.10, from three CCME SSDs
at `resolution = 30`, the argument since renamed `n_prop`. The number of slices in which the
joint effect crossed the target was almost the same at the two targets. The code of
2026-08-05 was run on the same three fits for this note, and a single crossing was found in
378 of the 900 slices of each sweep at 0.05, and in 380 at 0.10.

What differed between the two targets is how many of those crossings the `diff_error` filter
kept. The interpolation weights then in use placed each point between two thirds and three
quarters of the way to the second grid row of the interval, wherever in the interval the
crossing fell, so each point was displaced from its crossing by a fraction of the interval
width. The filter then dropped the point where that displacement took its joint effect more
than 1% from the target. Of the 378 crossings the filter kept 343 at 0.05, and 119 of the 380
at 0.10, which are the issue's 1029 and 357 rows once the three sweeps are added. The same
run reproduces the issue's two-stressor counts, 42 rows at 0.05 and 30 at 0.10. The grid is
rescaled per target, so the interval widths differ between targets, and with them the
proportion of points the filter keeps.

Since #7 the point is placed at the crossing, so its joint effect is within rounding of the
target and the filter drops none. The count now follows the number of slices that return a
row, which is the number of crossings plus the slices whose closest grid point is within
`diff_error`, and it varies by 8% across the four targets measured rather than by a factor
of three.

## Accuracy of the returned concentrations

The concentrations of every returned row were put back through
`ssdtools::ssd_hp(proportion = TRUE)` and combined by Independent Action, which avoids
`hp_fun()`. The largest relative departure from the target was 0.52% for two free
stressors and 0.91% for three, both inside the 1% default `diff_error`.

## Provenance

`demo.R` reproduces every number above except the counts the issue recorded, which
`superseded_counts.R` reproduces. Both were run on 2026-12-21 on Windows, with ssdtools
2.7.0, ssddata 2.0.0.9000 and R 4.5.1, and `set.seed(1)` set before fitting. The fits are
`ccme_boron`, `ccme_cadmium` and `ccme_chloride` from ssddata, fitted with the
`ssd_fit_dists()` defaults. All three are SSDs, so toxval was not exercised and the counts
for concentration-response fits were not measured. No target above 0.2, and no value of
`n_prop` other than 30, was run.

`demo.R` runs `additive_hc()` on the `predev` branch at `bbbb00e`. The returned data frame
records neither the slice a row came from nor how the row was found, so to count those the
script replaces the internal `crossing_points()` with a wrapper that records each call and
then calls the original, leaving the returned rows the package's own.
`superseded_counts.R` runs the function of commit `dba3b54` of 2026-08-05, the code the
issue's counts came from, written out of git history rather than copied. It needs modelbased,
a dependency removed from msPAF in PR #29.
