# 328 | Does canopy height add predictive information beyond shoot density?

[Source survey](https://www.bco-dmo.org/dataset/712069) · [Code](../analysis/328_height_density.py) · [Results](../results/height328.json) · [Replay](https://github.com/zuizui0223/Tampa/actions/runs/49936777012)

![Regional and paired eelgrass comparisons](../results/height328.svg)

## Independent architecture check

The 2014 ZEN survey contains 50 meadows in 25 Site_Code pairs. The length variable is the mean of longest leaf lengths. It provides a structural comparison, with no test of bait loss. The fitted slope relates log shoot density to log leaf length. Between regions, regress regional log means with an intercept. Within regions, regress paired log differences through zero, equivalent to a regional fixed effect. Resample whole pairs 19,999 times.

The regional slope was −0.846 (percentile interval −1.363 to −0.432, rank correlation −0.57). The within-pair slope was −0.687 (−1.313 to 0.291). The difference between slopes was 0.159 (−0.607 to 1.284), leaving scale dependence uncertain. Only 13 of 25 pairs had lower shoot density at the longer-leaf meadow. Pair distances ranged up to 174.5 km. In the exploratory subset within 25 km, 7/17 pairs had this direction and the within slope was −0.132 (−0.987 to 0.856). Restricting those pairs to dates within 14 days yielded 6/15. Ocean-specific differences were sensitive to distance restrictions. The regional association alone cannot establish a local allocation trade-off.

## BiteMap incremental prediction

Reuse [326](BITEMAP_CONTEXT_326.md) matched records. Compare nested ordinary least squares fits on the same 55 days averaged within 20 source regions. The outcome is the 24-hour percentage of bait missing in grass minus bare habitat. One unit of height is one ordinal class. The unadjusted slope on this panel was −8.48 points. After accounting for density the estimate was −7.12 (region bootstrap interval −16.25 to +1.72). Density and height rank correlation was −0.28.

Adding height to density reduced leave-one-region-out RMSE from 20.38 to 19.96 points. Only 9/20 predictions improved. Repeating the entire validation after deleting one region at a time gave gains from −2.48% to +8.47%. Holding out source country labels together increased RMSE from 21.32 to 22.14. Country-level gains also remained negative with additional cover, absolute latitude or temperature controls. Do not claim transferable independent protection. These are exploratory checks following predictor selection in 326.

Run python analysis/328_height_density.py from the repository root. Run python analysis/plot328.py with matplotlib to regenerate the archived figure. Bootstrap intervals are descriptive and omit unidentified resampled coefficients. No observations from 2014 were attached to the 2015 thinning experiments.
