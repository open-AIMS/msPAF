# Package index

## Additive functions

The user-facing functions. Each takes a named list of fitted objects,
one for each stressor, and returns a data frame. The mixture model is
chosen with the `model` argument.

- [`additive_hp()`](https://open-aims.github.io/msPAF/dev/reference/additive_hp.md)
  : Additive proportion affected by fixed stressors
- [`additive_hc()`](https://open-aims.github.io/msPAF/dev/reference/additive_hc.md)
  : Additive hazard concentrations at target proportions affected
- [`additive_predict()`](https://open-aims.github.io/msPAF/dev/reference/additive_predict.md)
  : Additive hazard concentrations across a range of proportions
  affected
- [`additive_contribution()`](https://open-aims.github.io/msPAF/dev/reference/additive_contribution.md)
  : Contributions of each stressor to the joint proportion affected

## Dispatch layer

S3 generics that normalise the model classes msPAF accepts. Each takes
one fitted object and has methods for `fitdists` (ssdtools) and for the
concentration-response classes `bnecfit`, `drc`, `glm` and `brmsfit`.
Supporting a new model class means adding methods here.

- [`hp_fun()`](https://open-aims.github.io/msPAF/dev/reference/hp_fun.md)
  : Proportion affected at a given concentration
- [`hc_fun()`](https://open-aims.github.io/msPAF/dev/reference/hc_fun.md)
  : Hazard concentration at a given proportion affected
- [`predict_fun()`](https://open-aims.github.io/msPAF/dev/reference/predict_fun.md)
  : Hazard concentrations over a grid of proportions affected

## Shared argument descriptions

Argument documentation included by the pages above through
`@inheritParams`.

- [`params`](https://open-aims.github.io/msPAF/dev/reference/params.md)
  : Parameter Descriptions for msPAF Functions
- [`params_dispatch`](https://open-aims.github.io/msPAF/dev/reference/params_dispatch.md)
  : Parameter Descriptions for the msPAF Dispatch Layer
