# 349 | Amphipod composition across four spatial scales

The leading trait changes descriptively. Evidence for a systematic change is weak (joint permutation P = 0.2564). These are within-panel associations, not causal filters or effects on total abundance.

## Panel and measurements

2019–2021, AK, BB, BC, OR, SD, WA. The stage 348 paired sample contains 962 quadrats on 481 transects across 32 meadows. Nine species with at least 20 individuals in the initial matched survey contribute 19,820 individuals in the final panel. See [code and pinned survey sources](../analysis/349_scales.py) and [inputs, coverage and results](../results/scales349.json). Records absent from a region are included as zeros, which can reflect range limits or sampling.

Approximate graphical readings from Best & Stachowicz (2013), [PLoS ONE](https://doi.org/10.1371/journal.pone.0057550), [Fig S1 A–G](https://doi.org/10.1371/journal.pone.0057550.s001) and tube classification from Figs 3 and 5B (CC BY). Log dry mass and eggs per brooding female, negative survival time lost at 25 C relative to controls (nonsignificant differences coded zero, not known physiological zeros), log1p intake of Ulva, eelgrass, detritus and epiphytes, and binary tube building. The assays proxy species traits across the survey. There are no population-specific thermal curves or direct field observations of nest construction here.

## Estimand and checks

Divide log2(count + 0.5) by each species' SD. Within year and tidal stratum, recursively average children with equal weights. Contrast each quadrat with its transect, each transect with its meadow, each meadow with its region and each region with the stratum mean. Remove the across-species mean contrast in each row. Each scale has its own sum of squares denominator.

Predict species profiles with ridge regression (penalty 8, standardized predictors, each kernel divided by predictor count). Shapley contributions over 32 subsets, in percentage points of in-sample variance explained, rounded independently.

|Contrast|Mass|Eggs|Heat|Diet|Tube|Total|Leave-species-out skill|
|---|---:|---:|---:|---:|---:|---:|---:|
|Quadrat|5.75|7.77|8.23|8.04|11.12|40.91|−0.104|
|Transect|5.10|7.22|6.91|7.85|9.81|36.88|−0.160|
|Meadow|4.06|9.62|15.55|11.54|4.36|45.14|−0.029|
|Region|4.17|5.98|7.74|13.00|2.57|33.45|−0.229|

All 362,880 species label permutations keep the five traits together and use one assignment across scales. The omnibus statistic sums squared deviations from each trait's four-scale mean. Heat has the largest range across scales (P = 0.0659, max-range adjusted P = 0.3906). Null mean total fit is 38.79% at each scale. No full fit beats its null at P < 0.05. Exchangeability ignores phylogeny. PRESS skill is 1 minus error relative to an intercept-only fit with fixed panel scaling. All skills are negative.

Presence, common years pooled and each tidal stratum preserve the four leaders. Five of six region omissions preserve them. Removing Bodega Bay changes quadrat and meadow leaders to eggs. Removing Ampithoe makes diet lead throughout. Without species SD scaling the leaders are diet, diet, eggs, diet. Restricting to species detected in at least four regions leaves only Ampithoe lacertosa, Caprella californica and Pontogeneia rostrata, with eggs, eggs, tube, tube leading. This restriction changes sample size and trait contrasts together. Broader species coverage is needed before making a general claim.
