# 373 | Spatial insurance at equal sampled abundance

## Design

Use the paired epifaunal counts from the v358–372 pipeline. Surveyed lines each combine two quadrats. Retain at least three transect codes common to both years in a meadow. No route or plant data are required, so SD.C is eligible. Annual intervals cover 2019→2020 and 2020→2021. Alaska has a two-year gap and is reported separately. This is a comparison of sample counts. Whole-population sizes, survival and individual movement are unobserved.

* Meadow endpoint asks whether a species with at least two individuals in year one is still detected anywhere on the matched lines the following year.
* Persistence endpoint asks whether a positive focal transect stays positive. Gain asks whether a zero becomes positive. Both require at least two prior individuals across the other lines. Neither test contrasts supply with no supply. The return subset of gain requires a 2019 detection and 2020 zero.
* Dispersion is the fraction of unordered pairs of sampled conspecifics on different lines. It equals 1 − Σ nᵢ(nᵢ−1)/[N(N−1)]. For the two local endpoints, omit the focal line from N and from the dispersion statistic. This measures evenness across lines, independent of physical distances between them. At N=2, values of zero and one distinguish same-line and split pairs exactly.
* Match on the exact number of surveyed lines, prior focal count and prior total on the remaining lines. For the meadow analysis match on effort and total. Only strata with varying dispersion contribute. Weight each contributing meadow × species × interval equally. The linear probability slope is reported per unit of dispersion. The within-species check adds species identity to the exact strata. The adjusted check adds region × species × interval fixed effects and tidal band to the exact model. Sparse common support limits interpretation. Reference probabilities use 9,999 random signs on meadow-level null contributions. They are exploratory and uncorrected across outcomes. The general model includes region × species × interval effects, effort, tidal band and quadratic log-count terms in place of matching.
* Forecasts fit 2019→2020 on other meadows and score 2020→2021 at the omitted meadow. The ridge logistic reference includes species, region, effort, tidal band and quadratic log(1 + count) terms for focal and remaining counts. Compare addition of dispersion or occupied-line count, with fixed penalty 10. Scores are meadow-averaged Brier losses. Lower is better. The interval resamples meadow loss differences 4,999 times conditional on fitted folds. These predictions condition on which lines were resampled. No future counts enter the predictors.

## Findings

No consistent benefit of greater dispersion at fixed observed counts. The annual panel covers BB, BC, OR, SD and WA. Across all 169 eligible meadow × species intervals, 133 were detected again. This includes 25 meadows and 19 taxa. The exact comparison uses smaller subsets.

| Endpoint | Exact rows | Sites | Taxa | Slope per 0.1 dispersion | Sign reference p | Forecast base → dispersion |
|---|---:|---:|---:|---:|---:|---:|
| Meadow detection | 75 | 23 | 17 | −1.38 pp | .453 | .1857 → .2027 |
| Local persistence | 69 | 17 | 14 | −0.10 pp | .951 | .1967 → .1927 |
| Local gain | 174 | 22 | 17 | +0.29 pp | .809 | .2077 → .2102 |

For six sampled lines and exactly two individuals, 3/5 concentrated versus 8/11 dispersed populations were detected again at meadow level. At previously empty targets, detection was 7/25 versus 11/44, respectively. Local rows can share the same population. Exact within-species overlap drops to 13 meadow, 13 persistence and 28 gain rows. Only 25 true-return gain rows contribute to exact matching and 6 return. The positive estimate in this subset is reversed by the general model.

The exact meadow slope changes direction between annual panels (+0.667 then −0.365 per unit on 16 and 36 rows with different support). The follow-up after a wave-window extreme has a negative estimate on only 14 matched meadow rows across six sites. With sparse comparisons, many exploratory subsets and shared wave histories, these do not demonstrate a wave-specific effect. No force, dispersal or demographic rates are measured.

See [Actions run](https://github.com/zuizui0223/Tampa/actions/runs/52653175148) for panel373.csv and spread373.json. In results/spread373.json, match arrays list row count, block count, sites, species, strata, positives, slope per unit and reference probability. Sensitivities give row count, positives, exact comparison and general slope. The true_return subset is meaningful only for gain. Low-total arrays list eligible rows then positives. Missing estimates reflect inadequate variation.
