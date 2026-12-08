## Session: PR #30 censoring implications
Date: 2026-12-08
Model: Claude Opus 5.5 (claude-opus-5-5)

### Prompts and Responses

**User:** can you help me understand the implications made on this? https://github.com/open-AIMS/msPAF/pull/30 I might need some diagrams. What does it mean in terms of trying to use msPAF with some (slightly) censored fits?

**Claude:** Read the PR body, the R diff, and the decision on #27. Ran the PR branch
(`feature/toxval2-censored-ecx`, `7c6fc4a`, worktree `C:/Rworking/msPAF-issue-27`) with the
separate library holding toxval 2.0.0 (`predev`, `2e4c057`) and bayesnec 3.0.0, on the
`nec4param` and `ecx4param` equations of `bayesnec::manec_example` (resolution 10), inducing
censoring with `x_range = c(0.032, 1.6)`. Published an explainer page with diagrams
(artifact "Censored ECx in msPAF").

Results:

- `hc_fun(nec, x_range = c(min, 1.6))`: share of draws censored 0.03 at p = 0.2, 0.30 at
  0.3, 0.59 at 0.35, 1 at 0.55. `ucl` is `Inf` from 0.2 (share > 2.5%), `est` from 0.35
  (> 50%), `lcl` from 0.5 (> 97.5%). Estimates below 0.35 equal the full-range ones.
  `hp_fun(nec, conc = 1.6)` median 0.333, consistent with the switch.
- `additive_hc(list(nec, ecx), proportion = 0.4, resolution = 40)`: 72 points over the full
  range, 56 with the range cut at 1.6. Shared points agree to within 0.002. The cut curve
  ends at nec 1.597, ecx 1.05; the lost end spans ecx 1.05 to 0.037 but only 0.03 in nec.
- `additive_hc(..., proportion = 0.5, fixed_conc = list(nec = 1.62), x_range = c(min, 1.6))`
  returned zero rows: the fixed concentration is converted with `hp_fun()` (about 0.37) and
  back with `predict_fun()`, which is censored.
- ssdtools 2.7.0 `predict()` and `ssd_hp()` stop with "`...` must be unused" when given
  `x_range`, so `x_range`/`extrapolate` cannot be passed through `...` to a list that mixes
  a `fitdists` with a `bnecfit`.

Implications given for slightly censored fits: targets below the censoring proportion are
unchanged (censored limits are silent in the additive functions); targets between
p_c / 1.1 and p_c warn with little or no loss, because the search grid extends to 1.1 times
the target; for targets above p_c, `additive_hc()` does not return the end of the
co-dependence curve near the censored stressor's axis, and the single-stressor HC is dropped; `additive_predict()` output needs
filtering on `censored` before plotting.

Review points proposed for PR #30:

1. Accept per-stressor toxval options (a named list) instead of passing `...` to every fit,
   so `x_range` and `extrapolate` work alongside an SSD.
2. For a stressor in `fixed_conc`, use the fixed concentration directly and its `hp_fun()`
   proportion only in the Independent Action sum, avoiding the censored round trip.
3. In `additive_hc()`, warn only for stressors with an `Inf` at a grid proportion at or
   below the target.
4. Censored limits are silent in the additive functions; the planned uncertainty
   propagation will need its own rule for them.
5. Document in `additive_hc()` that the estimate becomes `Inf` once more than half of the
   draws are censored, so a curve may end early.

---
