# Supporting information | When does bending protect an eelgrass blade more than its inhabitants?

## S1. Blade mechanics and experimental benchmarks

Let θ = 2πt/T, KC = UT/b and Re = Ub/ν with ν = 10⁻⁶ m² s⁻¹. U denotes the nominal orbital amplitude before perturbation. M0 uses blade Cd = 2. M1 uses max[1.95, 10 max(1.7, KC)^(−1/3)] following the KC scaling used in flexible-blade modeling (Luhar & Nepf 2016), with a low-KC cap. M2 multiplies this by [min(10, max(0.1, Re/1000))]^(−0.12). This exponent is an assumed sensitivity. The simulations cannot identify its field value. No corresponding change was made to body drag coefficients.

The horizontal oscillatory velocity is U [sin θ − a cos(2θ)] [1 + s(2z/L − 1)] / √(1 + a²). M0–2 have a = s = 0. M3 uses (0.2, 0), M4 (0, 0.2) and M5 (0.2, 0.2). The time derivative at fixed elevation supplies fluid acceleration. The beam samples local elevation as it moves. Only the waveform factor preserves RMS speed. Shear changes the amplitude experienced by a bent blade. The second harmonic tests crest–trough velocity skewness. It does not span all forms of wave asymmetry. Reference Ca excludes Cd. Neither the effective forcing nor the wet period of each altered stiffness is held invariant. See [implementation](../analysis/physics465.py) and [matched design](../analysis/matched429.py).

We compared tip travel and phase against four cases in [Jacobsen et al. (2019)](https://doi.org/10.1017/jfm.2019.739). Phase is the time of the water maximum minus that of maximum tip displacement, expressed in degrees of a cycle. Tip excursions are graphical readings. Drag was reconstructed from published force and inertia fields for two synthetic stems. These approximate values provide a check on scale. Table S2 gives the separate force sensor comparison.

**Table S1.** Graphical estimate / M0 / M5, using ten modes for predictions.

|Case|Tip range (mm)|Phase (degrees)|Horizontal drag (mN)|
|---|---:|---:|---:|
|a|102.5 / 87.3 / 88.8|-9.0 / 19.7 / 9.2|14.7 / 5.9 / 11.8|
|b|182.7 / 273.5 / 284.1|7.0 / 20.9 / 17.1|—|
|c|35.0 / 15.7 / 30.3|79.0 / 76.1 / 53.4|26.8 / 13.5 / 30.0|
|d|143.5 / 83.6 / 102.3|29.0 / 66.8 / 53.9|—|

In the [scaled meadow experiment](https://doi.org/10.5281/zenodo.14712025), 309 of 324 observations could be matched across specifications. We represented each four-blade mimic by one effective blade, adding the 10 mm dowel to its mean vertical projection. The signed height error changed from +2.44 mm under M0 to −0.55 mm under M5. This benchmark evaluates reconfiguration within a single experimental design.

Two of five leaf records from [Zhang & Nepf (2024)](https://doi.org/10.5194/essd-16-1047-2024) had matching velocity profiles. We interpolated the mean and first three harmonics over 21 elevations. The model excludes support drag and underestimates both sensor peaks even with measured profiles. This limits inference about absolute loads.

**Table S2.** Peak horizontal force (mN). The last column uses measured profiles with the M5 coefficient.

|Case|Sensor|M0|M5|Profile|
|---|---:|---:|---:|---:|
|h45_f05_W1|1.412|0.367|0.446|0.513|
|h45_f05_W5|9.346|3.608|2.994|3.444|

## S2. Load reversals and field prediction

**Table S3.** Each cell reports counts at Ca 426 / 500. The first failed check terminates a pair. Contact counts therefore cover only cases reaching that check. All other excluded cases failed a sign check. Repeated geometries cannot be counted as independent trials.

|Model|Mean passes|All six|Contact exclusion|Sign exclusion|
|---|---:|---:|---:|---:|
|M0|16 / 34|13 / 29|0 / 2|162 / 142|
|M1|14 / 34|13 / 29|0 / 2|164 / 142|
|M2|17 / 34|14 / 28|0 / 2|161 / 142|
|M3|3 / 8|0 / 3|9 / 25|166 / 145|
|M4|1 / 10|0 / 9|0 / 0|177 / 168|
|M5|0 / 6|0 / 4|0 / 3|178 / 169|

The contact intervention allowed below-bed motion in 264 of 353 unconstrained comparisons. We therefore interpret these runs as a diagnostic of sensitivity to the boundary condition.

The six survey taxa were Ampithoe lacertosa, A. valida, Aoroides columbiae, Grandidierella japonica, Ischyrocerus anguipes and Podocerus fulanus. Genus-only records were not reassigned. See [survey provenance](../docs/FIELD_392_393.md), [holding model](../docs/LARGE_DEFLECTION_405_409.md) and [hourly load definitions](../docs/REPEATED_457.md). We averaged separate predictions over 36 grip and support assumptions for the holding adjustment. The term is the log difference between effective area and geometrically feasible area, added alongside ordinary log area. Weekly holding compounds the simulated probability of remaining attached under repeated redistribution. For each posture the required holding force is the larger of drag and twice the absolute moment divided by support spacing. We integrated passing positions relative to geometrically feasible positions and multiplied the bin fractions raised to their hour counts (70, 56, 12, 2). The adjustment uses log(1 + area) in both terms. This repeated-redistribution index assumes independent opportunities to occupy feasible positions. No measured survival or grip data enter the response. The ridge penalty is 5 throughout. No field covariate is used to estimate the Re exponent. The common 140-hour window uses wave forcing alone.

**Table S4.** Balanced MSE under M5, with percentage gain over the area model.

|Target|Holdout|Taxon|Environment + area|With holding|Gain (%)|
|---|---|---:|---:|---:|---:|
|seen|region|0.146709|0.190947|0.180426|5.51|
|seen|site|0.126153|0.138144|0.132188|4.31|
|share|region|0.039392|0.040785|0.039678|2.71|
|share|site|0.036576|0.035766|0.034533|3.45|

## S3. Grazing and plant responses

We weighted counts by [laboratory epiphyte feeding rates](https://doi.org/10.1371/journal.pone.0057550) for five species. *Podocerus fulanus* lacked a rate. We averaged the holding adjustment across six taxa and 36 scenarios independently of abundance. Within site and date we centered and standardized epiphyte load, log-transformed potential consumption, holding adjustment, blade area, log shoot density, macroalgal load, shrimp presence and tidal zone. The model included interactions of consumption with holding, area and density. Two sites accounted for 94% of the variation in the interaction with holding. Its coefficient changed from −0.55 to −0.17 when they were removed and to −0.03 when comparisons were restricted to variation within tidal zones.

In [ZEN](https://www.bco-dmo.org/dataset/659737/description), we compared mean chlorophyll per gram of eelgrass with and without grazer deterrents in 599 observations. We averaged log ratios across nutrient treatments within sites and then equally across 15 sites. The resulting ratio of 0.784 measures the effect of access by several grazer groups. In [San Francisco Bay mesocosms](https://www.vliz.be/imisdocs/publications/408381.pdf), *A. valida* reduced both epiphyte and eelgrass mass. In Québec we linked [initial epiphytes](https://doi.org/10.1594/PANGAEA.931118), [invertebrate counts](https://doi.org/10.1594/PANGAEA.930967) and [leaf elongation](https://doi.org/10.1594/PANGAEA.931114). The positive association at low initial epiphyte loads depended on using end-of-interval counts, leaving the direction of the relationship unresolved.
