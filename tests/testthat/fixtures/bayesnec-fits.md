# Grouped, joint and hurdle test fits

These five files are unchanged synthetic test fixtures from
[open-AIMS/toxval at 9f7ec3a](https://github.com/open-AIMS/toxval/tree/9f7ec3a5e7d14a352079fa09e11fc8644a4f822b/tests/testthat/fixtures).
Copyright Australian Institute of Marine Science and Poisson Consulting Ltd.
The source package uses GPL version 2 or later.

The generating scripts are in the same revision's
[data-raw directory](https://github.com/open-AIMS/toxval/tree/9f7ec3a5e7d14a352079fa09e11fc8644a4f822b/data-raw).

| Fixture | Generating script | Purpose |
|---|---|---|
| `bayesnec_group_unequal.rda` | `bayesnec_group_unequal.R` | Separate fits with different controls and 40 and 32 posterior draws |
| `bayesnec_joint_shifted.rda` | `bayesnec_joint_shifted.R` | Joint refit with 40 matched posterior draws |
| `bayesnec_group_plates.rda` | `bayesnec_observed_log_zip.R` | Nested plate curves outside the one-curve-per-stressor design |
| `bayesnec_hurdle_log.rda` | `bayesnec_observed_log_zip.R` | A hurdle fit, read as one stressor through its combined endpoint |
| `bayesnec_joint_hurdle_gamma.rda` | `bayesnec_joint_hurdle_gamma.R` | A joint refit of a hurdle pair, which is a `bayesnecfit` |

The tests use the two synthetic levels as stand-ins for toxicants and need no Stan compilation.
The hurdle fits stand in for one toxicant measured as growth and survival; a test that pairs
one with another fixture tests the mechanism, not a real pair of co-occurring exposures.
