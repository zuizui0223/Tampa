# 344 | Do macroalgae substitute for epiphytes in the habitat association of Aoroides?

The six-region data do not resolve substitution or synergy. The conditional macroalgal contrast is positive at both low and high epiphyte loads. A high–high versus low–low difference alone can arise from one positive main effect. No diets or consumption rates were measured.

[Reproduction script](../analysis/344_resources.py) · [All estimates, omissions and cell counts](../results/resources344.json) · [GitHub Actions](https://github.com/zuizui0223/Tampa/actions/runs/52224491725)

## Data and estimand

Starting from the Stage 342 survey, remove 15 OR 2020 transects with missing EpiphytePerAreaMean. Retain 483 transects, 952 quadrats, 32 meadows, 163 meadow × year × tidal-height blocks and 3,531 Aoroides. All six regions have unsplit genus counts, including BB. [Aoki et al.](https://doi.org/10.1002/ecy.4532) measured epiphyte load by drying material scraped from leaves. Use [transect data](https://github.com/lillian-aoki/EelgrassEpifaunaDisease/blob/3bed8c8ac81ed2ab6a13e1ddab45b3c5c682f517/data/input/combined_transect_survey_metrics.csv) and [quadrats](https://github.com/kskoehler10/Epifauna-group/blob/feaa0d661a244987dc9a890685e6508856e17a7b/20230824_allepifauna_wide_macrophyte.csv). Epiphyte dry mass per blade area proxies standing load. Availability, palatability, grazing depletion and habitat structure remain entangled.

E = log(1 + epiphyte load / median positive load), with median 0.00103593 in source units. M = log2(1 + mean macroalgal wet g per quadrat). Standardize both and logged mean blade area and shoot density within region. Fit log2((count + 0.5) / quadrats) with block fixed effects, region-specific main slopes for all four predictors, log2 quadrat effort and a common EM product computed before block demeaning. Negative EM is predicted by substitution and positive EM by synergy on this scale. Use delete-one-meadow jackknife with t intervals, keeping transformations and contrast values fixed.

**EM = +0.064 (95% CI −0.143 to +0.272, p = 0.531).** The coefficient ranges from −0.049 without AK to +0.107 without WA. Separate fits yield AK +0.228, BB −0.091, BC −0.025, OR +0.095, SD −0.194 and WA −0.222. All six intervals include zero. Only five or six meadows inform each separate fit.

## Interpreting high and low combinations

For each predictor, use regional mean standardized values below or at versus above the regional median. Evaluate continuous model predictions at these representative values holding other variables fixed. Average log contrasts equally across regions and exponentiate base 2. Ratios represent geometric means of the corrected abundance index. Four-cell observations are sparse in some regions, especially SD with only three high–high transects. Raw counts and quadrat denominators are in cell_E_M with the epiphyte indicator first.

| Model comparison | Ratio | 95% CI | Nominal p | BH across five |
|---|---:|---:|---:|---:|
| Higher M at low E | 1.53 | 1.09–2.16 | 0.016 | 0.056 |
| Higher M at high E | 1.69 | 1.00–2.85 | 0.048 | 0.081 |
| Higher E at low M | 1.08 | 0.75–1.57 | 0.663 | 0.663 |
| Higher E at high M | 1.19 | 0.85–1.68 | 0.297 | 0.372 |
| Both high versus both low | 1.83 | 1.10–3.06 | 0.022 | 0.056 |

The ratio of the two M ratios is 1.10 (0.80–1.52). The equally weighted mean M contrast is 1.61 (1.07–2.43, nominal p = 0.024). Removing BB and WA together, which account for 2,831 animals, reduces this to 1.31 (p = 0.339). These secondary comparisons are exploratory.

## Checks

A conditional Poisson fit with log quadrat offset, regional main slopes and the same continuous EM product yields +0.004 on the natural-log scale (−0.614 to +0.622, p = 0.989). Conditioning on block totals leaves 97 informative blocks, 288 transects and 29 meadows. The model for occurrence also has an uncertain interaction (+0.024, p = 0.425).

Adding blade area interactions, Stage 342 predator candidates and their interactions with E and M gives +0.091 (p = 0.499). The structure model evaluates contrasts at regional mean standardized blade area and predator abundance. Dichotomizing both predictors reverses the sign (−0.368, p = 0.360). Additional checks cover regional ranks, untransformed load, dry mass, curvature, positive values, stricter data quality, asinh abundance and products of within-block deviations. No interaction establishes a feeding mechanism.
