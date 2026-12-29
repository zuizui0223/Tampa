# 370 | Can nearby eelgrass buffer annual changes after high waves?

The strongest exploratory pattern is a phase shift for swimmers. Evidence for immigration as its cause is weak. Neither grip-dependent physical retention nor an isolated-patch recovery advantage is established.

## Scope and inputs

* From the v349–369 NE Pacific surveys, screen 491 transect occasions at 32 meadows across six regions, 2019–21. Rejoin species and event dates without requiring complete mechanical measurements. Use NDBC windows in data/368/events.csv as defined in EVENT_368.md. Here event means no qualifying extreme in the prior survey's 14-day window and a sustained local-background 98th percentile exceedance in the current survey's window. Follow means the converse. Quiet means neither window contains an exceedance. Other days of the year are unclassified. No-event windows are not proof of absence of disturbance over a year.
* [PMEP](https://www.pacificfishhabitat.org/data/data/west-coast-usa-eelgrass-habitat/) maximum recorded Zostera footprint, [BCMCA](https://services7.arcgis.com/yHbO69mL1QTGCPQG/arcgis/rest/services/VascPlants_Eelgrass_Polygons/FeatureServer/0), [AK polygon inventory](https://services9.arcgis.com/ayzk2J4kDK5FpHqs/arcgis/rest/services/Eelgrass_Polygons/FeatureServer/4). Alaska queries returned no polygons. BC coverage was sparse. Neither enters the water-path model. Empty queries are missing habitat information. Maximum extent combines surveys and can overconnect historical habitat.
* For the contiguous US, rasterize [TIGER 2020 area water](https://www2.census.gov/geo/tiger/TIGER2020/AREAWATER/) and grass at 25 m. Require mapped grass and water within 250 m. Exclude WA.A, WA.C and SD.C for mismatches. 18 pass spatial criteria, 17 have consecutive survey years with wave data. Dijkstra paths on water use eight directions, with diagonal travel blocked at land corners. Count grass cells at least 250 m radially from the target within 2 km by water. Local habitat is the inner 250 m disk. Separate habitat excludes the nearest reachable four-connected grass component. Raster gaps can split one bed. None of these areas measures actual donor abundance.
* [Open-Meteo Marine](https://open-meteo.com/en/docs/marine-weather-api), June–August 2026, 2,208 hours per site, 25 unique model grid cells. Offset from survey locations among spatially eligible sites ranges from 1.87 to 15.27 km. Normalize mean east/north velocity by mean speed. Each source cell gets weight 1 plus the dot product of that vector with the unit bearing toward the target. Reverse changes the plus to minus. Bearing ignores bends along water routes. This is a coarse spatial sensitivity only. There is no event-year tidal transport estimate. See [direction convention](https://github.com/open-meteo/open-meteo/blob/cb8253f6b00bbf22edcbca460421ab85a434cae3/Sources/App/Helper/Meteorology.swift).
* For independent experimental context see [Virnstein & Curran 1986](https://doi.org/10.3354/meps029279), tables 3–4. Florida artificial seagrass had the highest four-day means at 15 m for all three transcribed amphipods among taxa reported with significant differences. These are selected rankings, with no estimate of a general dispersal curve. Counts at 15 m pool days 1 and 4 with different sampling effort between sediment and artificial collectors.

## Test

For each region use species detected somewhere in that regional survey with complete v369 proxy coding. Clinging documented versus undocumented, swimmer versus crawler, builder versus free, and ordinal maximum fecundity enter jointly. Clingers here are two Caprella species. Grip force, swimming speed and reproductive output after a storm are unobserved.

Use log(1 + mean count per matched transect) in the later survey with the earlier log count as covariate, meadow × transition and species × region × transition fixed effects, and four trait interactions with log2(1 + accessible ha). Regional meadow-label permutations preserve each meadow's time series. They assume exchangeable locations and cannot remove unmeasured spatial gradients. The full panel contains 188 species-transition rows across four regions and ten species, including one repeated-exposure meadow transition. For the event phase there are 12 meadows, 49 matched lines and nine species in BB, OR and WA, sampled 72–195 h after a buoy exceedance. Event-phase clinging coefficient −0.522, two-sided permutation p = 0.261. Restricting to previously detected species loses joint identifiability.

## Common three-year comparison

Four Bodega-area and four Oregon meadows, 31 common transect codes, nine species and 44 meadow–species combinations. Refit both phases on identical lines and use all 576 within-region permutations with the same assignment in both phases. The difference is the following-year coefficient minus the event-year coefficient. maxT uses the largest absolute null-SD-scaled contrast across the four traits. Alternative spatial definitions remain exploratory.

| Trait | Event | Following year | Difference | Raw p | maxT p |
|---|---:|---:|---:|---:|---:|
| Clinging documented | −0.580 | 0.408 | 0.987 | .450 | .939 |
| Swimmer | −0.340 | 0.448 | 0.788 | .014 | .099 |
| Builder | −0.454 | −0.012 | 0.442 | .326 | .892 |
| Fecundity | 0.067 | −0.066 | −0.133 | .641 | .986 |

Removing any one meadow leaves the swimmer contrast positive (0.491–1.240). Removing BB or Pontogeneia rostrata prevents joint identification. The OR species pool alone cannot separate the four traits. The swimmer contrast is 0.755 under summer flow weighting and 0.798 with flow reversed. It becomes −0.416 for separate components. Local and surrounding log areas correlate at 0.876. Adding local area × trait terms gives a swimmer contrast of 0.373 and a following-year coefficient of −0.066. These correlated adjustments are unstable.

Only 12 of 44 combinations declined in the event year and seven of those rose the next year. Among event-year zeros, one of seven swimmer and three of seven crawler records were positive the next year. Only one combination went positive → zero → positive (Grandidierella japonica, BB.E). Annual observations do not identify survivors, recruits, emigration, imperfect detection or immediate mechanical loss. Treat local abundance change separately from new detection.

## Reproduction

The optional live extraction script analysis/370_map.py uses requests, pandas, numpy, scipy, shapely 2.2, rasterio, affine and pyshp 3.2 and caches spatial downloads under v370. The network snapshot records polygon and hourly table SHA-256 values. The queries overlap and should not be counted as unique polygons. Actions uses this frozen snapshot, re-runs analysis/370_connect.py and analysis/370_return.py and compares both JSON outputs to results/. The coefficient order in return370.json is clinging, swimming, building and fecundity. The panel and matched tables are included in the run artifact.

[Verified workflow](https://github.com/zuizui0223/Tampa/actions/runs/52548472630)
