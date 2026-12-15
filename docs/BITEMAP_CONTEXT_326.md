# 326 | Can habitat context predict the regional bait-loss contrast?

[Whalen et al. data description](https://doi.org/10.5061/dryad.8cz8w9gnm) • [Code](../analysis/326_bitemap_context.py) • [Predictions and matched rows](../results/context326.json) • [Replay](https://github.com/zuizui0223/Tampa/actions/runs/49460630325). Run from the repository root with Python 3.11, pandas 2.2.3 and numpy 2.2.6. The script checks four public inputs from the pinned author archive and reads results/video325.json.

## Design

Start with the 99 regional date pairs in 325. Outcome is percentage of bait missing in seagrass minus that in paired unvegetated habitat after 24 hours. The one-hour contrast is secondary. A negative value means lower loss in grass. A negative slope means this signed contrast declines with the predictor.

Match by field region and coordinates (500 m primary, 250 and 1000 m checks). Vegetation classes are static field descriptions, some estimated. Use ordinal ranks of class lower bounds and discard conflicting classes within a match. For temperature and seine data require the same survey date and both habitats. Average temperatures across the two habitats. For activity, take grass minus bare fraction of distinct named fish species classed active among active or ambush taxa. Require at least 70% activity coverage among eligible names per habitat and day. This is a seine-based assemblage proxy with no verification of individual bait consumers.

Average matched days by field label. Compare each held-out regional mean to predictions trained on all remaining labels. Baseline is the training mean on identical support. Gain = 100 × (1 − model RMSE / baseline RMSE). Single predictors use linear regression. Multi-predictor ridge uses training-only scaling and penalty equal to the number of training regions on summed squared loss. No tuning. Also hold out national labels together. Small panels under ten regions are tabulated without fitting. The five-way intersection had nine regions.

## Results and limits

| Predictor | Regions | RMSE gain (%) | Leaving countries out (%) |
|---|---:|---:|---:|
| Height | 22 | 3.06 | 1.19 |
| Density | 20 | 1.00 | −3.90 |
| Cover | 21 | −5.29 | −6.50 |
| Temperature | 26 | −4.01 | −3.80 |
| Active share contrast | 17 | 1.96 | −0.10 |
| Three vegetation variables | 20 | 3.54 | 1.70 |

Support differs. On the same 20 regions height alone gained 2.66%. On 17 regions and 37 days with all three vegetation measures and temperature, height alone lost 1.10%, vegetation lost 0.16%, and adding temperature yielded −0.91% relative to the baseline. This change can result from sample selection. It does not establish temperature mediation.

Height matched 59 days across 22 regions. RMSE fell from 29.94 to 29.03 points, improving 7/22 regional predictions. Deleting any one region and rerunning validation gave +0.83 to +4.55%. Permuting regional outcomes 9,999 times gave nominal one-sided p = 0.0498 for gain. Seven candidate models were inspected, so this is exploratory and fails a Bonferroni correction. Regional exchangeability is an assumption. One-hour prediction did not improve.

A follow-up decomposition uses equal regional weights. Per ordinal height step, the slope was −22.25 points in seagrass and −12.38 in paired bare habitat. The paired difference was −9.87 points (19,999 regional bootstrap percentile interval −19.53 to −1.30). On the 17-region common panel this became −5.18 [−14.07, 2.05]. These intervals do not adjust for model selection. The contrast may reflect regional environmental covariation or sampling. Bait removal does not measure live prey survival. Prioritize a matched test of canopy height variation within regions while holding season, depth and sampling protocol comparable.
