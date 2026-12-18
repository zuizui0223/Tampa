# 335 | Size classes in Pacific eelgrass

[Analysis](../analysis/335_sieve.py) · [Numerical results and matched counts](../results/sieve335.json) · [CI](https://github.com/zuizui0223/Tampa/actions/runs/50244834622)

The 2014 nine-sieve table remains unavailable. A separate 2019–2021 survey provides actual counts in two groups. Across the retained northeastern Pacific meadows, the prediction of a positive association between shoot gaps and the share of larger animals is unsupported. The intervals still allow ecologically meaningful differences.

## Sources and reconciliation

* [Koehler quadrat counts](https://github.com/kskoehler10/Epifauna-group/blob/feaa0d661a244987dc9a890685e6508856e17a7b/20230824_allepifauna_wide_macrophyte.csv), [Aoki transect data](https://github.com/lillian-aoki/EelgrassEpifaunaDisease/tree/3bed8c8ac81ed2ab6a13e1ddab45b3c5c682f517/data/input) and [methods](https://doi.org/10.1002/ecy.4532). File hashes are pinned. Mean quadrat counts per gram of combined macrophyte wet mass reproduced the all and large fields for every one of 509 joined transects before deduplication (absolute tolerance 1e-7).
* Large is the source field. Small is total minus large. We interpret this as the approximately 1 mm sieve split based on the paper's exclusion of 0.5 and 0.71 mm fractions. This differs from the 2 mm hypothesis in 334. Sieve retention measures neither exact body length nor size within species.
* Initial meshes differed by meadow and year. Bodega Bay lacked sorting. Remove 19 entire meadow-years with no detected small animals (114 transects including all BB). This outcome-based screen cannot eliminate partial loss of small animals. One zero-total transect and three without usable surface estimates leave 391 transects within 132 meadow-year-tidal strata, 26 meadows and five regions. Remove three repeated quadrat IDs in the source after checking count agreement. Matched totals are 770 quadrats, 56,357 large and 37,368 small.
* S = log2(mean blade area × shoot density). G = log2(1000 / sqrt(shoots per square metre) minus blade width in mm). Both are proxies, share a density term and do not resolve blade counts or actual gaps.

## Estimation

Compare transects within the same meadow, year and tidal band by demeaning. Weight transects equally. Resample whole meadows 9,999 times, retaining all years and bands. Percentile intervals are descriptive. Use log2((large + 0.5)/(small + 0.5)) to estimate the size interaction. Its slopes equal the large minus small coefficients for corrected log counts per quadrat.

| Outcome per doubling | S coefficient [95% interval] | G coefficient [95% interval] |
|---|---:|---:|
| Large share, percentage points | −1.04 [−4.90, 2.95] | −3.72 [−12.24, 4.83] |
| Log2 large/small | −0.069 [−0.422, 0.262] | −0.330 [−1.139, 0.442] |

The ratio result remains uncertain after wet-mass adjustment, restricting to two quadrats, or requiring small animals on every transect in a meadow-year. In the last sensitivity (263 transects), S and G slopes were +0.007 and −0.258. Sampling bias could persist.

## Exploratory comparisons

Isopod minus amphipod log-ratio slopes on 192 shared transects were +0.734 for S and +1.485 for G (intervals 0.054 to 1.750 and 0.265 to 3.314). Omitting Alaska reduces them to +0.005 and +0.209. Replacing blade area with length times width gives intervals spanning zero. These post hoc contrasts are unadjusted for multiple testing. Neither group alone shows a clear slope.

The [Duffy ZEN plot table](https://github.com/mawhal/ZEN_geography/blob/9a6b6ee7ce3b3fd8c9243ae65271b2057556f5e4/data/input/Duffy_et_al_2022_main_data.csv) supports a complementary check of log2 biomass per animal within 49 sites (908 plots, 25 paired regions as bootstrap clusters). Controlling aboveground eelgrass mass and a length × sheath width × density proxy, the gap coefficient was +0.289 [−0.033, 0.676]. Mean mass and sieve fractions answer different questions. Do not pool them.
