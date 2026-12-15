# 325 | BiteMap video scoring and regional bait contrasts

Source: [Whalen et al., Dryad](https://doi.org/10.5061/dryad.8cz8w9gnm). [Pinned data](https://github.com/mawhal/Bitemap_Whalen/tree/2c1a72275ff781613067b3a27457b0ca5156ea60/Data/raw), [analysis](../analysis/325_bitemap_video.py), [results](../results/video325.json), [replay](https://github.com/zuizui0223/Tampa/actions/runs/49458827619). Run from the repository root with Python 3.11, pandas 2.2.3 and numpy 2.2.6. All analyses exploratory.

## What the video scores establish

The 1,984 rows are annotations. Explicit Squidpop labels (case and spacing normalized) retain 221 rows, excluding generic Bait, Squid, GoPro, bags and missing types. 217 have genus entries. 163 include both strike and removal scores. 101 indicate at least one strike (including >1), seven have explicit removal. These records can contain multiple strikes per row. The table lacks a complete list of observable deployments with exposure times. No attack probability, success per strike or consumer arrival rate is estimated.

Exact field label, site name and date yielded 11 days in five regions with both habitats represented, eight days with at least one scored row each side, and just one with strikes on both sides. Italy's Mortola S1 and U1 have different names and were kept separate. Four exact pairs overlap 324. Norway's three dates have zero recorded strikes but missing camera end times. Wales on 2016-09-02 has five seagrass strike-positive annotations and one removal by Scyliorhinus canicula. The bare side has no scored strikes above zero and one unusable view. No inference of habitat-specific success. The Chilean removal attributed to Romaleon polyodon also cautions against assigning all consumption to fish.

## Wider paired bait experiment

Unique deployments per regional label, date and habitat, paired across habitats within 1 km. No seine or video inclusion requirement. Grass minus bare percent missing by deployed (1 h) or recovered (24 h) stakes, averaged over days within field label then equally across labels. Percentile intervals resample regional means 19,999 times.

99 pairs across 35 labels. At 1 h +0.76 percentage points [−4.80, 6.83]. At 24 h +4.99 [−6.26, 16.18], with 13 lower, 16 higher, six tied. The 250 m and full recovery checks also span zero. Among 21 labels outside 324 the 24 h difference is −1.63 [−15.33, 9.87]. No uniform protective shift established. Bait disappearance does not directly measure survival.

## Exploratory repeatability

Hold out each day in regional labels with at least two days. Predict the contrast from that region's remaining days or the unweighted mean of all other regional means. Regional labels can cover several sites. This is internal cross-validation, not prospective forecasting. At 24 h, 20/30 labels have smaller mean squared error using local days. RMSE drops from 45.80 to 43.84 points (94 pairs). A conditional bootstrap of realized regional MSE gains includes zero. Outside 324, only 7/17 improve and RMSE rises from 47.89 to 55.29. The complete recovery subset gives a much larger benefit but drops five labels, including Panama where the sign reverses from +100 to −76 points. Keeping those same 25 labels with all dates attenuates the improvement. Day shuffling tests against exchangeable days, a different question from absolute predictive improvement. No general transfer claim.
