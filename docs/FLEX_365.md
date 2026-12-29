# 365 | Blade geometry, claw shape and waves

**Direct test unavailable.** No sampled species-event has force, measured aperture, local blade EI and synchronous in-canopy velocity and wave data together. direct_events=0 is an evidence audit flag. It does not estimate biological absence.

## Data and quality checks

* [Aoki metadata](https://github.com/lillian-aoki/EelgrassEpifaunaDisease/blob/3bed8c8ac81ed2ab6a13e1ddab45b3c5c682f517/data/input/combined_site_metadata.csv) keyed as Region.SiteCode.TidalHeightTransect.Year in key.csv. Date is SampleCollectionDate. Exclude Alaska 2019 for different sampling cycles. Two 2021 Oregon longitudes have a conflicting sign and are flagged with a same-site median in dates365.csv. Neither enters the fitted dated model.
* 92 NE Pacific and 42 ZEN site-dates screened. See analysis/365_stations.py for the NOAA CO-OPS deployment screen. Inventory coverage is incomplete and nearest straight-line distances ignore barriers. No local velocity match established. The archive collector checks nearest candidate wave stations within 35 km plus regional references 46088, 46013, 46015, 46204. See [NDBC files](https://www.ndbc.noaa.gov/data/historical/stdmet/). Mean WVHT in m for the nominal UTC date, without local time correction. Missing years including 46204 in 2019–21 stay unavailable. NA distance denotes a regional reference. 45 NEP and three ZEN records with data, including 13 San Diego and ten Washington NEP site-dates. The 2014 ZEN observations are excluded from the dated regression. Offshore wave height is a poor measure of drag in sheltered beds.
* [Plate references and scales](FIT_364.md). Eleven posterior claws including Phtisica marina, Pariambus typicus and Paracaprella tenuis, one illustration each. Pseudoprotella obscured. Render a 320 px square at zoom in claws.csv centered on dist_x,dist_y in data/364/landmarks.csv (shift +46,-6 source pixels for P. tenuis). Three-point circumcircle through base, middle and tip gives projected curvature. Gap is the projected tip to a marked palm point in that posture. Closed posture unreliable. Independent uniform ±2 crop pixels per coordinate, 2000 draws, gives descriptive 2.5–97.5 percentiles excluding scale, posture, age and individual uncertainty. No maximum gape or force measurement.
* [Flow trials](https://doi.org/10.1080/08927014.2022.2138754) and [tables](https://idus.us.es/server/api/core/bitstreams/26896091-942f-43dd-942b-be09e333c539/content#page=97) describe retention on fouled mesh. experiments.csv keeps logit coefficients and SE separate from plant summaries (reported SD where available). No conversion to newtons or site-level assignment. [Beaufort](https://doi.org/10.3389/fmars.2019.00376) leaf and sheath values retained in reported units given dimensional ambiguity. [Turtle grass](https://doi.org/10.1029/2007JF000951) base and tip values kept separate.

## Dated model

analysis/365_flex.py uses the estimator from 364_fit.py. A regional fixed pool retains zeros for documented nonbuilding clingers with traced geometry. SD has C. californica, C. laeviuscula, C. penantis and WA has the first two. Only Caprella enters this dated comparison. Separate spatial_only results using 2026 grids include other genera in ZEN and do not address survey-date exposure.

For each transect take the slope across species against log2 curvature of detection (0/1) or share among all builder-classified individuals. Exclude empty denominators from share only. Estimate the slope's response to x times region-standardized daily wave height. x is log2(width × length³), the geometric part of bending susceptibility under fixed EI, speed and drag coefficient. This is not a measured deformation. Within estimates absorb site × year × tide blocks sampled on one date. Between estimates use site means with region effects. Wave variation comes from different sampling dates and stations, including a common station in WA. It cannot establish chronic exposure differences between meadows.

| Endpoint | Within | Between | Within minus between |
|---|---:|---:|---:|
| Detection (126 transects) | 0.035 [-0.003, 0.074] | -0.049 [-0.135, 0.037] | 0.084 [0.007, 0.161] |
| Share (121 transects) | -0.009 [-0.068, 0.050] | -0.032 [-0.159, 0.094] | 0.023 [-0.100, 0.146] |

Minimal models, 10 meadows. Nominal 95% site jackknife intervals conditional on pools and standardization, no multiplicity correction. The detection difference does not exclude zero with width alone. Omitting one region can change the within sign. site_omission recomputes pools and standardization, giving number estimable, min and max. Adding density, epiphytes, macroalgae and shrimp presence where variable gives within +0.041 and −0.014, with insufficient residual information for a full between fit. The difference is exploratory. No common positive effect on both endpoints established.

[Archive extraction](https://github.com/zuizui0223/Tampa/actions/runs/52522118536) • [Reproduction](https://github.com/zuizui0223/Tampa/actions/runs/52522449373) • [Model output](../results/flex365.json) • [Digitized geometry](../results/geometry365.csv)

## Independent EI check

[Rødsand data](https://doi.org/10.5281/zenodo.3755315), spring days 0–2. Group positive mechanical records by day, plant and blade label, average EI within key before logging, and require a single morphology row. No pairing by row order or summer imputation. 86 keys over 25 plants. Width and thickness in mm, EI in N m². For log EI, out-of-plant R² is 0.087 with log width, 0.015 with log thickness and 0.053 jointly. Holding out entire days instead (replace plant by day for fold membership) gives 0.072, 0.040 and 0.084 respectively. These results apply only to key averages. No transfer of predicted EI to North America.

[Segment audit](https://github.com/zuizui0223/Tampa/actions/runs/52522970809) found 129 records (63 bottom, 55 top, 11 whole). 44 keys have one record, 41 two and one three. Even whole and bottom can share a label. Physical identity is not independently verified. The 86 keys are neither 86 whole-blade tests nor independent replicates. Plant IDs do not overlap across the three days.
