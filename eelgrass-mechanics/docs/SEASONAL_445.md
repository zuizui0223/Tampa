# Seasonal wave hindcast sensitivity on the 178 transects

This study reuses the fixed 429 panel as habitat templates in each year. It does not observe detachment, local velocities, or seasonal mechanics at these transects. The six modeled taxa need not occur together. Each hourly calculation uses an independent periodic forcing, not a state trajectory propagated across hours.

## Inputs and assumptions

* UTC 2019–24. [NDBC](https://www.ndbc.noaa.gov/faq/measdes.shtml) historical standard meteorology, 5 buoys assigned as in the field panel. Average paired positive WVHT <30 m and DPD <50 s within hour. Missing hours and unavailable files are excluded, including 46015 in 2023. 185,897 buoy-hours expand to 7,156,182 transect-hours. These are shared exposures. Never treat them as independent replicates. Archive includes source file hashes (decompressed).
* [South Bay Table 2.1](https://libraetd.lib.virginia.edu/downloads/7m01bk87q?filename=Influence_of_Zostera_marina_on_Wave_Dynamics_Sediment_Suspension_and_Bottom_Boundary_Layer_Development_within_a_Shallow_Coastal_Bay.pdf#page=41) gives winter, spring, summer (mean of July 2012 and 2013), autumn length 19/27/50/23 cm and width 2.1/3.1/3.95/2.5 mm. Multiply panel dimensions by seasonal ratios to summer. [Rødsand Table 2](https://doi.org/10.1029/2020WR027747) gives pooled spring/summer thickness 0.285/0.360 mm and EI 8.3e-7/2.3e-6 N m². Hold other quarters at spring thickness and scale spring EI by seasonal width relative to spring. These are transferred scenarios, with abrupt DJF/MAM/JJA/SON transitions. Density and macroalgae held fixed.
* Wave amplitude U = 0.1 π Hs / T × [1 + (density × width × length + macro/(1+macro)) X/(1+X)]^(-1/2), X = 0.05 Hs √density. This attenuation model is uncalibrated. Treat Hs and dominant period as one sinusoid. 443 adds a uniform aligned offset of 10% of hourly mean first-bin ADCP speed (SPD01 in cm/s converted to m/s, DEP01 between 0 and 100 m), only where simultaneous. No local current direction or tidal phase inferred.
* Within each transect × calendar year × quarter rank available hours by Hs and randomly sample one hour in each nonempty 0–80, 80–98, 98–100 percentile block. Use block size as weight. One sample per block gives noisy estimates, especially for rare events. In BB a single low-block positive represents 1,709 hours. Regional coverage differs. These estimates are descriptive and do not establish regional rankings.
* Compare EI multipliers 0.5 vs 2 at identical forcing and morphology. Require over 1% reductions in peak resultant blade drag and root elastic moment AND over 1% increases in animal drag and torque averaged over six species, body configurations and feasible positions. Average last three cycle peaks. Repeat at 7/8/10 modes, 600/1200/2400 steps per cycle, 12/24/36 cycles. Require drift <0.01, no bed contact, normalized energy residual <0.01, and <5% differences from middle-resolution loads. Stop on sign failure. Only positives pass full verification. Failed candidate checks are unresolved. Negative screens do not prove absence. Species flags require both animal loads up >1% at every resolution within a pooled positive.
* Walk each positive in both directions by one UTC hour until a negative screen, gap, or unresolved calculation. Deduplicate identical intervals within transect. Sampled windows favor long spells and extreme waves. The duration histogram describes recovered segments only. Concurrent transects can share the same storm. Hourly runs do not establish continuous subhourly conditions.

## Results

Percentages are the weighted share of valid transect-hours passing the full screen. Unresolved time is shown separately and remains in the denominator. No gaps counted as absences.

|Region|Transects|Wave coverage|Seasonal hits/draws|Seasonal %|Unresolved %|Fixed summer %|
|---|---:|---:|---:|---:|---:|---:|
|Bodega Bay|44|78.1%|99/2772|0.739|4.052|0.210|
|Oregon|8|43.7%|22/352|1.190|1.522|1.101|
|San Diego|75|97.7%|0/5346|0|0|0.0034|
|Washington|51|48.8%|0/3366|0|0.059|0|

121 of 11,836 sampled hours on 28 transects at 8 sites pass the seasonal pooled criterion. 75 pass for every species (65 BB, 10 OR). Estimated pooled share = 15,556 / 7,156,182 = 0.2174%, with 76,875 unresolved weighted hours. Winter/spring/summer/fall = 0.299/0.353/0.00245/0.225%. The seasonal contrast depends on the transferred profiles. Neither a probability of detachment nor field validation.

Fixed summer gives 67 hits, 5,965 weighted hours. Only one hit coincides (summer, where inputs are identical). Across both-resolved draws BB gains 12,006 and loses 3,761 weighted hours, OR gains 1,726 and loses 2,027. When omitting one site at a time the full-denominator contrast stays positive for BB but changes sign in OR. The timing is highly sensitive to leaf assumptions. At the same station and hour ADCP overlaps 17,880 wave hours at 46088 and 24,907 at 46266. Matched samples (2,259 WA, 221 SD) yield no positives in either arm and 12 vs 18 unresolved in WA. This does not test current robustness in BB or OR.

## Duration

[Anchor table](../results/duration442.csv) (0 negative screen, -1 unresolved, -2 invalid, -3 missing/outside record) and [summary data](../results/seasonal445.json). All 121 anchors matched by transect and UTC index. After removing one duplicate, 120 transect windows have median observed length 7 h, with 17 reaching at least 24 h. 44 are censored on at least one side. Among 76 bounded by two negative screens the median is 6 h. No annual event count is inferred.

|Region|Windows|Median h|≥24 h|Both ends bounded|Bounded median h|Longest h|Longest UTC interval inclusive|
|---|---:|---:|---:|---:|---:|---:|---|
|BB|98|7|14|60|5.5|48|2019-05-21 21 to 2019-05-23 20|
|OR|22|7|3|16|9.5|57|2020-11-06 04 to 2020-11-08 12|

## Reproduction

Use repository root for workflow paths and eelgrass-mechanics as the Python working directory. Install packages and compile as specified by each workflow. 438 builds buoy438. 439 produces 32 sample shards. 440 uses buoy438 to compute concurrent currents. 441 combines 439 and checks the exact draw list and total exposed hours. 442 reads all 439 shards and walks positive anchors in 16 jobs. 443 requires both 439 and 440 and its own offset-enabled shared object. 444 repeats non-summer draws with fixed geometry, with 24 shards. 445 joins the 441 and 444 outputs on transect, UTC index, region and weight and reuses summer outcomes. The workflows pin upstream run IDs for this analysis. For fresh execution after artifacts expire, replace each upstream run-id in the downstream YAML with the corresponding new run ID. Verify hashes for any updated NDBC files.

[438](https://github.com/zuizui0223/Tampa/actions/runs/52732552577) · [439](https://github.com/zuizui0223/Tampa/actions/runs/52732792007) · [440](https://github.com/zuizui0223/Tampa/actions/runs/52733246314) · [441](https://github.com/zuizui0223/Tampa/actions/runs/52733257359) · [442](https://github.com/zuizui0223/Tampa/actions/runs/52733470577) · [443](https://github.com/zuizui0223/Tampa/actions/runs/52733431868) · [444](https://github.com/zuizui0223/Tampa/actions/runs/52733480562) · [445](https://github.com/zuizui0223/Tampa/actions/runs/52733953634)
