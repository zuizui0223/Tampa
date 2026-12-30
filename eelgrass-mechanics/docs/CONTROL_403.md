# Fixed-mean wave tests after the v402 merge

[Main baseline](https://github.com/zuizui0223/Tampa/pull/172) · [Baseline replay](https://github.com/zuizui0223/Tampa/actions/runs/52704549937) · [403 controls](https://github.com/zuizui0223/Tampa/actions/runs/52705416265) · [Full errors](../results/control403.json)

![Matched scenario gains](pair403.svg)

## Scope and design

Start at merge 5bedb1952bd1e7e1f6cad052fb29ecafad02801b. Repeat the 395 reference check on the original 178 records. Preserve the 402 species panel, hourly exposure counts, site and regional weighting, covariates, training fold definition, and 36 grip scenarios. Refit coefficients separately for each counterfactual. Exclude within-wave recapture and immigration throughout the new comparisons, consistent with the noCapture ablation. Controls operate on **estimated within-canopy velocity amplitudes**, conditional on attenuation and before the bending calculation. A stationary state uses each survey's arithmetic mean of valid hourly amplitudes and arithmetic mean period, which differs from feeding mean wave height and period into a nonlinear attenuation model.

Compute G as the geometric fit fraction and H as the fraction also meeting force and torque thresholds. Accumulate (H/G) raised to the effective hours in each state, then multiply across states. Convert this product to an area contrast as in 402. These are model-based indices, not measured mortality. State weights can represent fractional hours. Verify all scenario means numerically. Compare mean squared errors with ordinary blade area and with the repeated constant control. Actual animals cannot be assigned to hypothetical sea states. Prediction differences test the utility of model features, not causal changes in population size.

## Spread

For valid hourly mean m, SD s, upper-state frequency q and multiplier a, use speeds m − a s sqrt(q/(1−q)) and m + a s sqrt((1−q)/q). The period is fixed. Constant, half and full use a = 0, 0.5 and 1, with q = 0.10 for both variable cases. Rare and frequent retain the full variance at q = 0.05 and 0.25. Changing q also changes tail intensity and skewness. Synthetic values can exceed observed maxima.

## Pairing

Compress speeds and periods separately into their lower 75% and upper 25% conditional means. Split threshold records fractionally. Tie ordering follows the input time order. Use the observed overlap of upper groups, independent overlap 1/16, maximum overlap 1/4 or zero overlap. Long and short refer to assigning the high speed to long or short periods respectively. All four have identical two-point marginal distributions. Speed and period controls vary only one margin. Near and far select the period group closer to or farther from the first small-deflection submerged cantilever period on a log scale, assuming neutral buoyancy, added mass, median blade thickness and rigidity. Neither represents a measured resonance. Coarse grouping cannot determine the response peak.

## Coverage and results

Moderate scales the variable-state SD multipliers by 0.5. The primary comparisons below use only transects passing every solve in each family. Where one region is missing this is a three-region analysis. Do not compare gains across different samples as if matched. The supplementary all-record analysis applies identical repeated v395 forcing to all treatments on a failed transect, so treatment differences there arise from the other records. The reported improvements below are percentages of MSE relative to the repeated constant state. Positive means lower error.

### spread

Complete transects by region  
SD 75, WA 33, BB 5

| State | Occurrence | Share | WA occurrence | WA share |
|---|---:|---:|---:|---:|
| constant | 0 | 0 | 0 | 0 |
| half | 0.585 | -1.1 | 2.164 | -1.94 |
| full | -1.115 | -1.458 | -0.202 | -2.382 |
| frequent | -0.561 | -4.316 | -0.581 | -11.705 |
| rare | -0.512 | -0.251 | 2.572 | 4.824 |

### moderate

Complete transects by region  
SD 75, WA 49, BB 15, OR 1

| State | Occurrence | Share | WA occurrence | WA share |
|---|---:|---:|---:|---:|
| constant | 0 | 0 | 0 | 0 |
| half | 3.457 | 4.978 | 1.219 | 1.704 |
| full | 5.141 | 10.055 | 3.485 | 3.792 |
| frequent | 2.131 | 7.73 | 2.079 | 2.675 |
| rare | 5.871 | 12.94 | 4.313 | 4.959 |

### pair

Complete transects by region  
SD 75, WA 50, BB 17, OR 3

| State | Occurrence | Share | WA occurrence | WA share |
|---|---:|---:|---:|---:|
| constant | 0 | 0 | 0 | 0 |
| speed | 2.853 | 7.054 | 3.533 | 3.462 |
| period | -0.002 | 0.032 | 0.018 | 0.086 |
| paired | 2.934 | 7.186 | 3.656 | 3.536 |
| independent | 2.948 | 7.148 | 3.555 | 3.483 |
| long | 3.084 | 6.782 | 3.096 | 3.166 |
| short | 2.876 | 7.231 | 3.644 | 3.571 |
| near | 3.084 | 6.754 | 3.108 | 3.186 |
| far | 2.876 | 7.26 | 3.633 | 3.553 |

## Interpretation

On 145 complete pairing records, allowing speed variation supplies nearly all the gain over constant forcing. Removing Oregon from the regional score without refitting leaves +2.08% for occurrence and +2.70% for share for the paired scenario. The actual grouped overlap barely differs in predictive performance from independent overlap. Near and far do not give a consistent joint advantage. Proximity here is relative and both periods may be far from the first mode.

The all-178 fallback contrast for paired is −0.34% / +2.23%. Fitted coefficients change when fallback observations enter training. The occurrence result is sensitive to coverage. In the complete pairing panel, changing the assumed grip exponent from 1 to 2 moves the paired contrast from −5.75% to +3.55% for occurrence and −1.41% to +1.95% for share. These sensitivity results do not estimate the true grip exponent.

Moderate includes just one Oregon record. Omitting Oregon from the score reduces its full contrast to +2.78% / +5.16%. Spread loses Oregon entirely. Stronger forcing disproportionately fails the beam validity screen. Cross-panel differences cannot establish an optimum or general effect of extreme events. A first attempt reused an outcome label for a predictor and stopped on a failed reference check. The final workflow rejects duplicate columns and reproduces all archived raw and static errors within 1e−7. Only the corrected run is summarized.
