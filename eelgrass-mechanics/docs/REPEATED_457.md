# Hourly drag, repeated loading and low-load intervals on the 178-transect panel

## Two distinct questions

446 revisits all 454 indeterminate **seasonal** screens from 441, using the original hour, leaf profile, buoy and weight. For each stiffness multiplier (0.5 and 2) repeat at 8/10/12 modes, 1200/2400/3600 steps per cycle and 24/36/48 cycles. Compare the last three cycle peaks as before. Require the four signed differences to exceed 1% at every level with contact absent, drift <0.01, energy residual <0.01 and loads within 5% of the middle resolution. The reason is the first failing gate, so causes may overlap. This refines a selected subset only. The high-resolution wave-only positives are additional candidates, not independent replications.

|Region|Replayed|Contact|Drift|Resolution|Additional passes|
|---|---:|---:|---:|---:|---:|
|BB|407|328|75|0|4|
|OR|23|15|7|1|0|
|WA|24|16|8|0|0|

The four additional candidate hours represent 523 weighted transect-hours. Do not turn 450 remaining indeterminate cases into negatives. The separate 453 current sensitivity on these hours uses the original 439 screening resolutions and cannot replace 446.

448–455 ask whether **loads at the reference summer stiffness** predict the survey outcomes, irrespective of the seasonal screen. No post-survey or distant winter events are assigned to a summer sample. The predictor window is 168 UTC hours immediately before 00:00 on the recorded date, following 402. Actual collection hour is unknown. Of 29,904 possible transect-hours, 28,881 have paired wave observations and 28,877 passed the hourly quality screen. No interpolation across gaps. One simulation per available hour (7 modes, 600 steps, 12 cycles, retry 8/1200/24 for failures). These hourly predictors do not require the three-resolution trade-off test.

## Currents

[NOAA NCEI IOOS HF radar archive](https://www.ncei.noaa.gov/data/oceans/ioos/hfradar/rtv/) USWC hourly SIO 6 km vectors, not the 25 h average. Nearest valid vector within 30 km of the nominal wave buoy, per hour (BB 46013, OR 46015). 1,866 requested UTC files including the seasonal audit, 4 unavailable. 1,624 BB and 226 OR station-hours returned, including overlap between regions. Artifact 450 saves source hashes, UTC stamps, cell coordinates, distances and velocity components. ADCP first-bin records from 440 for 46088 and 46266 are reused where available. Add 10% of offshore speed as a steady along-wave offset at each time step. This sensitivity assumes alignment and ignores unknown local transmission, shelter and tide direction. Where currents are absent or a simulation fails we retain the wave calculation in the full panel. A second comparison uses only matched hours for BB and OR with >=120 paired hours per transect.

## Predictors and validation

Maximum over the last three cycles and then the week of the spatially and configuration-averaged local peak force. High-load hours count hours whose modeled cycle peak exceeds 0.05 × body length in mm squared × reference speed squared (mN). Reference speeds 0.02, 0.03 and 0.05 m/s are scenarios, not measured grip strengths. Rest is the longest consecutive run below threshold following a high hour. Gaps reset the sequence. Cycles sum 3600/T over high hours. Each hour is forced periodically, so these are exposure proxies rather than observed fatigue or continuous time above a force threshold.

Leave out an entire region or site across years. Standardize only on training rows and use the same ridge fractional logit (penalty 5) throughout. Occurrence uses Brier score. Dominance uses squared error of the focal share among the defined amphipod pool, retaining zeros except when the denominator is zero. The 178 transects give 1,068 occurrence rows and 1,032 defined shares. Base includes taxon, density, prior wave height and period, epiphytes, macroalgae, shrimp presence, tide zone, blade area and usable hours. Scores are 100 × (1 − model error / base error); positive is better. Time combines hours and rest. Full adds peak to time. Bounded sensitivity clamps held-out predictors to training ranges. Conditional intervals resample whole sites within each of the four regions 3,000 times with predictions fixed. They do not quantify uncertainty for a population of unseen regions.

## Findings

Of 454 seasonal cases, 430 have an offshore current. The 453 sensitivity yields 4 passes, 316 failed sign screens, 109 unresolved candidates and one invalid run. In 456 all eight cases passing either 446 or 453 were checked with the same finer settings and currents. The four 446 positives become three sign failures and one contact case. All four 453 positives persist with currents and had contact without currents. All eight are in BB. This selected comparison shows sensitivity to the forcing and contact criterion. It is not a prevalence estimate. See [case table](../results/refine446.csv), where 1/0/-1/-2 mean pass, failed signs, unresolved and invalid and blanks mean no concurrent current.

|Region|Wave hours|With current|Passed in both|Transects with ≥120 paired hours|
|---|---:|---:|---:|---:|
|BB|7355|7355|7150|44/44|
|OR|1344|1319|1269|8/8|
|WA|7594|7594|6411|36/51|
|SD|12588|978|978|6/75|

These are transect-hours with shared buoy series. On 15,808 paired hours the combined panel uses current forcing, elsewhere the wave-only calculation when valid. Do not infer homogeneous current coverage.

### Error reduction (%) at the middle reference speed

|Holdout and outcome|Peak|Hours|Rest|Cycles|Time|Full|
|---|---:|---:|---:|---:|---:|---:|
|Site, occurrence|1.43|1.24|-0.45|0.66|0.45|0.49|
|Site, share|-0.67|-2.64|-1.45|-3.67|-3.16|-3.21|
|Region, occurrence|-2.68|-9.04|-4.53|-8.29|-8.01|-7.25|
|Region, share|-2.02|-11.94|-4.52|-11.78|-12.44|-12.56|

Peak beats time for occurrence in 6/6 taxa and 12/19 held-out sites, but beats base in only 2/6 taxa and 11/19 sites. Site-stratified 95% interval for peak improvement against base is −0.03 to +3.19%. In BB/OR on matched hours alone, the peak, hours, rest and time site holdout improvements are −0.99, +1.14, −1.81 and −0.76% for occurrence, +0.25, −0.20, +0.72 and +0.76% for share. No consistent winner.

The original region holdout extrapolates severely. Every WA transect lies outside training support in both period and valid hours. Mean WA predicted occurrence is 0.924 vs observed 0.056. Bounding predictors raises the apparent pooled peak improvement to 7.56% for occurrence, mostly WA (+32.85%). A species-only baseline in 455 also beats a habitat-only baseline by 13.53% for regional occurrence and 8.12% for share. In a separate exploratory comparison among 172 positive records only, adding rest to the habitat model improves regional share by 1.99% overall, with a positive gain only in SD. This does not establish a recovery mechanism.

## Follow-up checks (457)

Removing valid hours from the predictors drops the held-out-region baseline occurrence error from 0.402 to 0.207. With bounded predictors and the most recent 140 valid hours per transect, all 178 retained, gaps still interrupt rest. Error reduction vs the same environment baseline:

|Outcome, holdout|Peak|Hours|Rest|Time|
|---|---:|---:|---:|---:|
|Occurrence, region|3.95|1.14|-0.41|2.59|
|Occurrence, site|1.13|0.68|-0.44|0.62|
|Share, region|0.04|1.17|0.37|2.33|
|Share, site|-0.60|-2.39|-0.82|-2.30|

For occurrence peak improves WA by 26.67%, BB by 0.41% but worsens OR by 9.39% and SD by 3.92%. Regional peak model error (~0.190) still exceeds taxon-only (0.163); time model for share (~0.0388) also exceeds taxon-only (0.0379). No general transfer advantage established. These are post hoc diagnostics on the same folds. No measured recovery, endurance or detachment is inferred.

[Machine-readable scores and diagnostics](../results/prediction457.json). Refer to numbered scripts for tag definitions. To reproduce, upstream artifact IDs are pinned. After expiry rebuild 438/440/441 and update run IDs, then 446 and 448/450, 451/453, 454 and 455/457. 456 embeds the eight candidate speeds from 453. 447, 449 and 452 are source discovery checks.

[446](https://github.com/zuizui0223/Tampa/actions/runs/52736928677) · [447](https://github.com/zuizui0223/Tampa/actions/runs/52737091408) · [448](https://github.com/zuizui0223/Tampa/actions/runs/52737171734) · [449](https://github.com/zuizui0223/Tampa/actions/runs/52737225722) · [450](https://github.com/zuizui0223/Tampa/actions/runs/52737427200) · [451](https://github.com/zuizui0223/Tampa/actions/runs/52737542478) · [452](https://github.com/zuizui0223/Tampa/actions/runs/52737581913) · [453](https://github.com/zuizui0223/Tampa/actions/runs/52737944722) · [454](https://github.com/zuizui0223/Tampa/actions/runs/52738302938) · [455](https://github.com/zuizui0223/Tampa/actions/runs/52738427341) · [456](https://github.com/zuizui0223/Tampa/actions/runs/52738381078) · [457](https://github.com/zuizui0223/Tampa/actions/runs/52738541389)
