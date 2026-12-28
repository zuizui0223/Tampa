# 343 | Does predator-associated habitat use differ between amphipod size fractions?

The predicted stronger positive response in small amphipods was unsupported. Aoroides alone is unresolved. The direction of its size contrast can reverse under allocations consistent with observed counts.

[Code](../analysis/343_size.py) · [Results and regional counts](../results/size343.json) · [Workflow run](https://github.com/zuizui0223/Tampa/actions/runs/52206073886) · [Stage 342 guild rationale](PREDATORS_342.md)

## What can be compared

[Study methods](https://doi.org/10.1002/ecy.4532) describe 0.5 or 1.0 mm field screening, subsequent nested sieves and exclusion of the two finest fractions (0.5 and 0.71 mm) in the published analysis. Bodega Bay was unsorted. The 199 BB quadrats with equal all and large totals therefore do not measure absence of small animals. From the [quadrat matrix](https://github.com/kskoehler10/Epifauna-group/blob/feaa0d661a244987dc9a890685e6508856e17a7b/20230824_allepifauna_wide_macrophyte.csv), small is operationally all minus large, large is the reported large count. Neither is an age classification.

Field mesh follows [Appendix S1 Table S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC11754935.1/ECY-106-e4532-s001.pdf) (SHA256 2693f86795a85c25b7e83f7249489f06a6abe4d9fe90f4b60f48636ff69332a1). The primary 0.5 mm subset is AK 2019 and 2021, BC 2019, OR 2019–21 and SD 2019–20. WA throughout, BC 2020–21 and SD 2021 used 1.0 mm. The latter may underretain smaller animals. The pooled five-region fit is a sensitivity analysis. Actions uses the transcribed region-year rule and pinned biological files.

## Estimand and results

Stage 342 block fixed effects, regional slopes, shoot density, blade area L, macroalgal mass M and candidate abundance P are retained. Fit log2((count + 0.5)/quadrats) separately to each fraction with identical predictors. The third coefficient is small minus large for L × M × P, equivalent to fitting the log2 count ratio with the same correction. Each meadow deletion keeps both responses paired. Intervals use a delete-one-meadow jackknife and t with number of meadows minus one degrees of freedom.

| Panel | Meadows | Transects | Small / large counts | Small slope | Large slope | Difference (95% CI) | p for difference |
|---|---:|---:|---:|---:|---:|---:|---:|
| 0.5 mm | 21 | 228 | 14,152 / 14,953 | −0.130 | −0.020 | −0.111 (−0.305 to 0.083) | 0.247 |
| All sorted | 26 | 398 | 17,168 / 27,435 | −0.135 | −0.031 | −0.104 (−0.239 to 0.031) | 0.126 |
| 1.0 mm | 15 | 170 | 3,016 / 12,482 | −0.170 | 0.051 | −0.221 (−0.512 to 0.071) | 0.127 |

All four single-region omissions in the primary panel retained a negative difference. SD supplied 11,356 of 14,152 small animals. Removing SD gave −0.111. Differences concern modification of joint habitat association and cannot establish reduced survival. The pooled small-only p of 0.008 does not test the size difference.

Among 220 paired transects on the fine screen, using predators in the focal quadrat gave a size difference of +0.039 versus −0.112 using its partner. The difference of differences was +0.151 (nominal p = 0.019). The minimum Benjamini–Hochberg adjusted p across 13 size contrasts and this spatial comparison was 0.206. These are exploratory checks. Shared capture, local habitat selection, and sampling noise remain possible. Other checks use transformed outcomes, epiphyte adjustment, different guilds, removal of duplicate or incomplete transects and frozen OR 2020 samples, and separate ampithoid and remaining amphipod totals.

## Aoroides identification limits

For each quadrat, remove measured ampithoid counts from the two amphipod fractions. If S and G are remaining small and large capacities and A is total Aoroides, feasible small Aoroides counts range from max(0,A−G) to min(A,S). Sum these endpoints within transects. With the habitat and predator design fixed, the size contrast is linear in the log ratios. Select the appropriate endpoint for each sign of the residualized triple-product weight to minimize or maximize the coefficient. These are feasible ranges conditional on margins, without sampling uncertainty.

The fine subset permits 115–396 small individuals among 616 Aoroides and coefficients from −0.278 to +0.244. Across all sorted samples, 118–1,101 of 2,446 are feasible and coefficients range from −0.206 to +0.187. Resolving the sign requires genus-by-sieve counts or additional assumptions. No point imputation was used.
