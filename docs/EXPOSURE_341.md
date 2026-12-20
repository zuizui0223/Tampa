# 341 | Does hydrodynamic exposure strengthen the joint habitat association of Aoroides?

The six-region survey does not resolve positive moderation. Exposure is a later spatial proxy. Neither refuge use nor physical shelter was measured.

## Survey and exposure

Stage 340 definitions and pinned biological inputs yield 498 transects in 168 meadow × year × tidal-height blocks, 32 meadows over 2019–21, 3,531 Aoroides and 209 occupied transects. AK, BB, BC, OR, SD and WA contribute 72, 100, 87, 73, 82 and 84 transects respectively. OR has only 17 individuals and SD has 46.

[Marine snapshot](../results/marine341.csv) uses median transect start coordinates per meadow from the [Aoki metadata](https://github.com/lillian-aoki/EelgrassEpifaunaDisease/blob/3bed8c8ac81ed2ab6a13e1ddab45b3c5c682f517/data/input/combined_site_metadata.csv). Each model series covers 1,464 hourly values during June and July 2026 UTC. Attribution to [Open-Meteo Marine API](https://open-meteo.com/en/docs/marine-weather-api) and marine model providers including Météo-France and Copernicus Marine. Data adapted by spatial matching and aggregation under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Wave height uses automatic selection in m. Current speed uses meteofrance_currents in km/h. Returned grid centres are a median 3.42 and 2.94 km away, respectively, with maxima 10.04 and 23.74 km. Nearby bays and channels may be unresolved. No claim of matching survey dates, near-bed flow or persistent site ranks is warranted.

## Test

Within each region subtract the meadow mean across sites from each exposure and divide by the pooled SD of centred values across 32 sites. The composite is the restandardized sum of standardized wave and speed, with correlation 0.404 between components. This is a gradient of overall exposure, not a wave-by-speed synergy test.

Regress log2((count + 0.5) / quadrat count) on block fixed effects and regional slopes for L = log2(mean blade area), M = log2(1 + mean quadrat macroalgal wet g), X = log2(shoot density) and LM. Add exposure interactions with L, M, X and LM. Form products before block demeaning. Site exposure itself is absorbed. Positive LM × exposure indicates a stronger joint association per SD. Approximate 95% intervals and two-sided p use delete-one-grid jackknife SE and t with clusters minus one df. For the composite, cluster connected sites sharing either grid. This does not cover all spatial dependence or exposure error.

| Exposure | Clusters | Estimate | 95% CI | p |
|---|---:|---:|---:|---:|
| Wave | 24 | −0.041 | −0.206 to 0.124 | 0.611 |
| Speed | 25 | 0.029 | −0.111 to 0.169 | 0.675 |
| Composite | 23 | −0.019 | −0.129 to 0.090 | 0.717 |
| Composite within 5 km of both cells | 18 | −0.013 | −0.205 to 0.180 | 0.890 |

All six one-region omissions yield negative wave and composite estimates. Speed reverses when SD is omitted. Simultaneous adjustment yields −0.046 and +0.038 respectively. Replacing means with 90th percentiles gives −0.040 and +0.031. Products formed from within-block deviations alone have very wide intervals. See [all estimates](../results/exposure341.json) including alternative outcomes, complete mass records without duplicate quadrats and curvature checks.

A separate geometric check uses full-resolution GSHHS land polygons, 72 equally weighted directions in 50 m increments up to 20 km and a maximum 500 m shift to mapped water. The shoreline misses narrow embayments. This leaves 22 sites in five regions, excluding BB entirely. Mean fetch moderation is −0.212 (−0.583 to 0.160) with meadow jackknife. This check measures potential wave development distance only.

## Reproduction

[Actions run](https://github.com/zuizui0223/Tampa/actions/runs/50591763165) uses the frozen CSV and reprocesses the biological inputs with [341_exposure.py](../analysis/341_exposure.py). It checks each JSON field. [341_marine.py](../analysis/341_marine.py) separately regenerates the snapshot in a clean working directory with results/ present. API revisions can change it. For direct mechanism testing, pair within-canopy and outside-canopy velocities with simultaneous animal sampling across crossed blade area and macroalgal cover treatments.
