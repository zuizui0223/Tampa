# v634 diagnostic: diet–mechanics coupling and body-size uncertainty

**Review branch only.** Baseline: v633, commit 5175924f8ed1b9c0d567cc30a4327993a82ab84f. Manuscript, SI, existing figures and main are unchanged. These are conditional sensitivity analyses, not additional field observations.

## A. Diet-pair reassignment

Replay v495 repeated-exposure retention (12 saved v492 shards, 178 common templates, region-balanced, 36 equally weighted mechanical alternatives). Compare half vs twice reference EI. Reassign intact pairs of observed epiphyte and live-tissue feeding rates among the same 11 fixed species mechanical profiles, maintaining marginal rates, diet co-occurrence and equal initial abundance. Normalize each role to its own initial total. Use 50,000 seeded random permutations (descriptive, not an ecological null test) and exact extrema via the rearrangement inequality. Let G_i be the flexible-minus-stiff index in percentage points; E and T are normalized nonnegative feeding weights. Role contrast is sum_i (E_i-T_i) G_i. Common amplification is guaranteed when every G_i is positive. Role selectivity depends on how mechanical gains covary with relative feeding weights: diet does not enter the mechanics.

* Full panel, 1.5x waves + 0.04 m/s current: reproduced +6.46284 vs +6.41578 pp. All species gain (+4.11 to +7.24 pp). Every possible intact diet reassignment therefore yields positive gains for both roles at the scenario-averaged mechanical profile. Exact difference range [-1.123, 1.303] pp. Permutation central 95% range [-0.821, 1.001] pp; 97.32% within +/-1 pp (arbitrary descriptive threshold, not biological equivalence). Observed difference +0.047 pp is near the center, only 6.16% of random assignments as close to zero. There is no test of evolved decoupling here.
* Sorting signed diet weight contrast along body length gives differences -1.021 and +1.241 pp; both roles remain positive. Randomized length-role difference and gain difference correlate r=0.610 (descriptive conditional on the selected pool). Same lengths need not have identical mechanics.
* Averaging over assumptions masks conditional selectivity. Across individual mechanical settings in the strong scenario the exact attainable difference spans -9.91 to +7.07 pp; 34/36 allow an absolute contrast >2 pp under some assignment; 5/36 have randomly sampled assignments with opposite role-gain signs, although the observed assignment has positive gains for both under all 36. Setting [length exponent 1, force normalization 0.1 mN, support index 1] has all species positive but a wide gain spread (+0.68 to +23.07 pp). Thus amplitude heterogeneity may permit bias even when both roles gain. In the clean (81 templates, SD/WA only) strong panel the mean difference range is [-1.536,1.774] pp and all species positive, while ranges across individual settings are wider [-21.55,15.46] pp. This is scenario dependence, not a calibrated distribution.
* Boundary case: Oregon (8 transects), 1.5x waves without added current: actual role gains -0.175, +0.298 pp; 25.638% of permuted assignments yield opposite signs, with size-sorted assignments changing role contrast. Bodega Bay in the same forcing has all 11 species negative and both roles negative for every assignment. Regional effects are conditional model outputs, especially sparse Oregon.
* The gains are fractions relative to each food's own baseline and measure neither absolute removal nor net host fitness. Species traits include imputed morphologies; no inference of empirical independence of diet and mechanics. A real transition from facilitation to antagonism requires comparable realized fluxes/fitness and field validation.

## B. Size-dependent gain uncertainty

Replay v632 cumulative opportunity under the two paired forcing scenarios using all 16 saved v632 size shards and the source-locked assay CSV. Original 664 complete records in 38 Plant_ID prefixes; retain all 56 negative control-corrected observations. Fixed target length quartiles; adjusted quadratic regression on centered length, length squared, log initial algal mass, and source-prefix fixed effects (independent dummy OLS replay). Resample prefixes as blocks and sites within region (19 labels: BB 6, OR 3, SD 5, WA 5); equal region mean, paired flexible/stiff within site. 4,000 independent joint bootstrap draws, fixed equal mechanical scenario weights. Prefix is a grouping proxy, not independently confirmed biological replication. Intervals are percentiles conditional on the assay, modeled geometry and assumption ensemble; not uncertainty about the force model itself.

| Subset / forcing | Q1 gain | Q4 gain | Q4/Q1 | Joint percentile interval for ratio |
|---|---:|---:|---:|---:|
| 178, nominal/no current | .01010 | .01790 | 1.77 | [1.28, 2.19] |
| 178, strong/current | .03649 | .06171 | 1.69 | [1.39, 2.07] |
| 81 clean, nominal/no current | .000772 | .000018 | .023 | [.005, .040] |
| 81 clean, strong/current | .03619 | .06447 | 1.78 | [1.46, 2.19] |

Strong full panel: Q4-Q1 = .02522, joint interval [.01363,.03849]; feeding-only ratio [1.40,2.05], spatial-only [1.58,1.81]; linear feeding model joint [1.38,2.08]. All 4000 joint draws have strictly positive Q1 and Q4, Q4>Q1 (conditional on the fixed assumption ensemble); not a posterior probability. Across 36 settings, both quartile gains positive in 34/36 and Q4>Q1 in 32/36; clean strong 22/36 for both criteria. Separate assumption sensitivity from the cluster resampling intervals. Ratios within individual settings are unstable near zero; prefer absolute gain and difference. Quadratic intake slope at mean length .04839, cluster bootstrap interval [.01007,.08979] mg/day/mm. Linear slope .04831, cluster bootstrap [.00708,.09120]. The assay food is red algae; this intake-weighted opportunity is not direct Zostera consumption, an epiphyte-specific rate, or fitness.

## C. Editorial consequence

The defensible new result is conditional robustness of shared opportunity at strong regional-mean forcing, and a mechanism/condition for unequal gains when role-weighted mechanical profiles diverge. Do not present near-equality as a surprising empirical discovery or universality. The lower-force clean result and the sign-changing boundary conditions are informative. The size result is robust within the model ensemble under stronger exposure but not generally across forcing or assumptions. The field consumption × holding standardised interaction coefficient (−0.548 with site/date centring to −0.033 with additional tidal-zone centring; not a correlation, as clarified from v481) still limits causal claims; no new field causal test was performed. Before submission, report that contrast numerically and revise framing. No main integration pending user review.

## Reproducibility

- `analysis/diet_selectivity634.py`; `analysis/size_uncertainty634.py`
- Inputs: run 52884644452 (12 shard492 artifacts); run 53249074351 (16 size632 artifacts and combined632); exact extracted-input hashes in `input_sha256.txt`.
- `diet_summary634.json`: all scenario/subset pooled diagnostics; `diet_settings634.csv`: per-setting results; `species634.csv`: strong full-pool species gains and normalized role weights.
- `size_uncertainty634.json`: point estimates, bootstrap intervals and settings sensitivity.
- Diagnostic figures `diet_selectivity634.svg`, `size_uncertainty634.svg`. They are NOT final submission figures.
