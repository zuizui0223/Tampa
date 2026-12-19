# 340 | Does macroalgal biomass modify the Aoroides response to eelgrass blade area?

[Analysis](../analysis/340_interaction.py) · [Numerical results](../results/interaction340.json) · [GitHub Actions](https://github.com/zuizui0223/Tampa/actions/runs/50555749326) · [Two-region analysis](DRIVERS_339.md)

## Result

Across six regions the common interaction is +0.076 (95% meadow bootstrap interval −0.025 to +0.208, two-sided sign-flip score p = 0.105). An increase from 0 to 3 g of macroalgae per quadrat corresponds to an estimated +0.152 change in the blade slope [−0.050, +0.417]. Leave-one-meadow-out RMSE for within-band deviations changes from 0.91445 to 0.91504. The interaction does not improve prediction. Neither consistent strengthening nor substitution is established.

| Region | Transects | Aoroides individuals | Interaction | 95% interval | Score p |
|---|---:|---:|---:|---:|---:|
| Alaska | 72 | 513 | +0.268 | −0.506 to 0.582 | 0.063 |
| Bodega Bay | 100 | 1085 | +0.172 | 0.004 to 0.824 | 0.250 |
| British Columbia | 87 | 124 | −0.027 | −0.279 to 0.113 | 0.563 |
| Oregon | 73 | 17 | −0.049 | −0.212 to 0.149 | 0.500 |
| San Diego | 82 | 46 | approximately 0 | −0.150 to 0.898 | 1.000 |
| Washington | 84 | 1746 | +0.127 | −0.745 to 0.453 | 0.563 |

Only 5–6 meadows per region. Regional percentile intervals and null score tests use different procedures. Bodega Bay's lower bound is barely positive, the sign-flip test is inconclusive, and six regional comparisons are exploratory. San Diego has little macroalgal variation and Oregon few animals.

## Design

Use the [quadrat records](https://github.com/kskoehler10/Epifauna-group/tree/feaa0d661a244987dc9a890685e6508856e17a7b) and [transect survey](https://github.com/lillian-aoki/EelgrassEpifaunaDisease/tree/3bed8c8ac81ed2ab6a13e1ddab45b3c5c682f517/data/input) as in 339. Keep the same geometry screen. Use the first record per quadrat ID, average available macroalgal wet mass and sum all Aoroides labels. Primary analysis retains 498 transects, 32 meadows, 168 meadow × year × tidal bands, and 3,531 individuals. Three duplicate IDs and missing macroalgal masses are addressed by a stricter subset.

Use log2((count + 0.5)/quadrats) as response. Fit band intercepts, region-specific main slopes for log2 mean blade area L, log2 shoot density X, and M = log2(1 + mean macroalgal wet mass in grams per quadrat). The common L × M slope is obtained by partial regression, verified against a full design matrix. Multiply before demeaning. Positive values mean the blade slope becomes more positive with more algae. Negative values may suggest substitution where the blade slope starts positive. This is observational, with co-sampled animals and algae and differing species and sorting protocols.

Resample whole meadows within each region 9,999 times. Use the 2.5th and 97.5th percentiles. Score tests flip the sign of meadow sums of products of residualized interaction and null-model residuals, assuming approximate independent sign symmetry. Enumerate regional signs and sample 49,999 pooled flips. Prediction uses within-band contrasts and refits all slopes excluding a meadow.

## Checks

* Omitting each region gives +0.035 to +0.119. The two regions selected in 339 give +0.200 [0.015, 0.630]. The other four give −0.013 [−0.126, 0.095]. Their contrast is +0.214 [−0.012, 0.649]. The initial pair was selected for the genus ratio, so this is exploratory.
* Complete two-quadrat transects without duplicate IDs or missing algal mass give +0.066 [−0.042, 0.184] across 477 transects. Controlling eelgrass wet mass gives +0.062 [−0.023, 0.184].
* Conditional Poisson with a quadrat offset gives +0.172 [−0.140, 0.484] in natural log units using a meadow-clustered sandwich interval. Conditioning on band totals leaves 97 informative bands (288 transects). Occurrence gives +0.018 [−0.010, 0.047].
* Allowing region-specific interactions between band means and local deviations isolates a within-band product of deviations. Its coefficient is −0.169 [−0.780, 0.471], weakly identified with two or three transects per band. Algal presence alone and the alternative canopy proxy also fail to establish a direction.
