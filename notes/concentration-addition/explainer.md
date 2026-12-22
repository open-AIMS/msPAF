# Independent Action and concentration addition on herbicide distributions

The `model` argument of the additive functions chooses between Independent Action, where
the unaffected fractions of the stressors are multiplied, and concentration addition, where
the toxic units of the stressors are summed. This note records how far the two answers
differ on three photosystem II inhibiting herbicides, and the quantity that decides which
of them is the larger.

The herbicides were chosen because they share a mode of action, so concentration addition
is the model that applies to them. Diuron, ametryn and simazine were fitted from
`ssddata::anzg_diuron_fresh`, `anzg_ametryn_fresh` and `anzg_simazine_fresh` with the
default `ssdtools::ssd_fit_dists()` distributions on 16, 8 and 20 species respectively.
All concentrations below are micrograms per litre.

## The definitions

Independent Action gives the joint proportion affected directly from each stressor's own
proportion affected, `1 - prod(1 - p)`. Concentration addition gives it only as the
solution of an equation: the joint concentrations that affect a proportion `p` are those
satisfying `sum(C_i / HC_p,i) = 1`, where `HC_p,i` is stressor `i`'s own hazard
concentration at `p`. Each `HC_p,i` comes from that stressor's fitted object at the
proportion being solved for, so every quantity in the sum is a quantile of its own
model-averaged distribution and `additive_hp(model = "ca")` inverts
`additive_hc(model = "ca")` by construction.

The single-stressor hazard concentrations that the toxic units are measured against are
these.

| Proportion affected | Diuron | Ametryn | Simazine |
|---|---|---|---|
| 0.01 | 0.0527 | 0.00432 | 2.10 |
| 0.05 | 0.352 | 0.0621 | 8.99 |
| 0.10 | 0.740 | 0.170 | 15.5 |
| 0.20 | 1.80 | 0.539 | 29.1 |

## The co-dependence curve for diuron and ametryn

`additive_hc()` was called on diuron and ametryn at a target of 0.05, with `n_prop = 200`
under Independent Action and `n_prop = 11` under concentration addition. The Independent
Action search returned 368 rows and the concentration addition solution returned 11, one
for each division of the toxic units.

Under concentration addition the curve is the straight line between the two axis points,
because the toxic units are linear in the concentrations. Its ends are the single-stressor
hazard concentrations exactly, 0.352 of diuron with no ametryn and 0.0621 of ametryn with
no diuron. The largest departure of the toxic-unit sum from 1 across the returned points
was 1.1e-16, which is the floating-point representation of the value and not a search
tolerance.

The two curves were compared at six diuron concentrations spanning the range they share,
with the Independent Action curve interpolated at those concentrations.

| Diuron | Ametryn, Independent Action | Ametryn, concentration addition | Ratio |
|---|---|---|---|
| 0 | 0.0621 | 0.0621 | 1.00 |
| 0.0704 | 0.0421 | 0.0497 | 1.18 |
| 0.141 | 0.0284 | 0.0373 | 1.31 |
| 0.211 | 0.0154 | 0.0249 | 1.62 |
| 0.282 | 0.00440 | 0.0124 | 2.82 |
| 0.352 | 0 | 0 | — |

Concentration addition leaves room for more ametryn at every interior point, by a factor
rising from 1.18 to 2.82 as the diuron concentration approaches its own hazard
concentration. The curves meet at both axes, where only one stressor is present and the
two models coincide.

## The joint proportion affected at the same concentrations

`additive_predict()` was called on the same pair at proportions 0.01, 0.05, 0.2 and 0.5,
which crosses to 16 combinations of concentrations. The joint proportion affected was read
under both models at each of them.

| Diuron | Ametryn | Independent Action | Concentration addition | Difference |
|---|---|---|---|---|
| 0.0527 | 0.00432 | 0.0199 | 0.0154 | -0.0045 |
| 0.352 | 0.00432 | 0.0595 | 0.0533 | -0.0062 |
| 1.80 | 0.00432 | 0.208 | 0.201 | -0.0069 |
| 11.7 | 0.00432 | 0.505 | 0.500 | -0.0049 |
| 0.0527 | 0.0621 | 0.0595 | 0.0554 | -0.0042 |
| 0.352 | 0.0621 | 0.0975 | 0.0875 | -0.0100 |
| 1.80 | 0.0621 | 0.240 | 0.215 | -0.0253 |
| 11.7 | 0.0621 | 0.525 | 0.502 | -0.0230 |
| 0.0527 | 0.539 | 0.208 | 0.203 | -0.0049 |
| 0.352 | 0.539 | 0.240 | 0.220 | -0.0197 |
| 1.80 | 0.539 | 0.360 | 0.292 | -0.0682 |
| 11.7 | 0.539 | 0.600 | 0.517 | -0.0834 |
| 0.0527 | 5.07 | 0.505 | 0.501 | -0.0043 |
| 0.352 | 5.07 | 0.525 | 0.504 | -0.0206 |
| 1.80 | 5.07 | 0.600 | 0.521 | -0.0787 |
| 11.7 | 5.07 | 0.750 | 0.605 | -0.145 |

Concentration addition gives the smaller joint proportion at all 16 combinations, by up to
0.145. The two agree closely where one stressor dominates, in the rows whose other
concentration is at its own 1 per cent hazard concentration, and depart most where both
stressors are at their 50 per cent hazard concentrations.

## The direction of the difference

The direction of that difference is a property of the fits rather than of the models. Take
two identical lognormal distributions with log-scale standard deviation `sigma`, and put
each stressor at its own HC50. Independent Action gives `1 - 0.5 * 0.5 = 0.75` whatever
`sigma` is. Concentration addition requires `sum(C_i / HC_p,i) = 1` with both
concentrations equal to `exp(mu)`, which rearranges to `exp(sigma * z_p) = 2`, so the joint
proportion affected is `pnorm(log(2) / sigma)`.

| `sigma` | Independent Action | Concentration addition |
|---|---|---|
| 0.5 | 0.75 | 0.917 |
| 1.0 | 0.75 | 0.756 |
| 1.028 | 0.75 | 0.750 |
| 2.0 | 0.75 | 0.636 |

The two cross at `sigma = log(2) / qnorm(0.75) = 1.028`. Concentration addition gives the
larger joint proportion for a narrow distribution and the smaller one for a wide
distribution. A rough spread of each herbicide fit was taken as
`log(HC50 / HC5) / qnorm(0.95)`, which would equal `sigma` for a lognormal: 2.13 for
diuron, 2.68 for ametryn and 1.49 for simazine. All three are above 1.028, which is why
concentration addition gives the smaller joint proportion throughout the table above.
A test asserting a direction between the two models would therefore be measuring the
spread of the fixtures, and none is written.

## The precision of the interpolated root in `additive_predict()`

`additive_hp()` solves `sum(C_i / HC_p,i) = 1` for each scenario with `stats::uniroot()`,
which takes one hazard concentration per stressor per iteration. `additive_predict()`
cannot afford that, because its default `proportion` of `1:99/100` crosses to 9,801
scenarios for two stressors, and `ssdtools::ssd_hc()` takes about 7 ms for each further
proportion on these fits. It instead evaluates each stressor on one grid of 200
proportions, spaced evenly on the normal quantile scale, and interpolates the crossing of
the toxic-unit sum through three consecutive grid points.

The 16 combinations above were solved both ways. The largest relative departure of the
interpolated value from the `uniroot()` root was 3.0e-5. On the CCME boron and cadmium
fits used by the test suite it was 6.7e-7, the difference between the two pairs following
from the greater spread of the herbicide fits. Crossing the default grid under Independent
Action took 1.7 s and under concentration addition 7.2 s, the second including the 200
grid proportions for each of the two fits.

## The contribution split

`additive_contribution()` divides the joint proportion affected among the stressors. Under
Independent Action the weight of a stressor is its own proportion affected, or the log of
its unaffected fraction; under concentration addition it is its toxic unit, and the weights
sum to 1 without normalisation because the joint proportion is the one at which they do.
With diuron at 0.2 and ametryn at 0.5, the relative contributions were 13.2 and 86.8 per
cent under Independent Action and 10.8 and 89.2 per cent under concentration addition.
Ametryn takes the larger share under both, and the two splits differ by 2.4 percentage
points.

## Simazine added as a free stressor

With a third free stressor the target is met on a plane instead of a curve.
`additive_hc()` was called on all three herbicides at a target of 0.05 with `n_prop = 5`,
and returned 15 points: the divisions of the toxic units into fifths across the three
stressors, including each stressor's own axis point. The largest departure of the
toxic-unit sum from 1 across them was 1.1e-16. The row order sorts the points and is not a
path across the plane, as it is not under Independent Action.

## Provenance

`demo.R` reproduces every number in this page. It was run on 2026-12-21 against the
`feature/48-concentration-addition` branch with ssdtools 2.7.0, ssddata 2.0.0.9000,
toxval 2.0.0.9000 and R 4.5.1 on Windows.
