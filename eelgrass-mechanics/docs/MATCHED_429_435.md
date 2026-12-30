# Do matched blade mechanics transfer beyond Bodega Bay?

![Matched forcing and excursion](matched433.svg)

**Yes in simulations using San Diego geometries.** Sharing dimensionless forcing is very different from sharing observed sea states. At median material properties the 36 distinct transects with a tradeoff under either main target comprise seven in Bodega Bay (BB) and 29 in San Diego (SD). None in Oregon (OR) or Washington (WA) pass under the reference added mass. The targets came from the previous BB analysis. This is a controlled transfer across geometries, not independent field validation.

[Machine-readable results, scenario labels and the 356 primary contrasts](../results/matched433.json)

|Ca|R|BB / 44|OR / 8|SD / 75|WA / 51|Pooled|All six taxa|
|---:|---:|---:|---:|---:|---:|---:|---:|
|296.09|0.785|0|0|2|0|2|2|
|426.36|0.628|0|0|0|0|0|0|
|426.36|0.785|1|0|15|0|16|13|
|500.39|0.785|7|0|27|0|34|29|

All 16 and 34 confirmed main cases pass cycle-by-cycle and using the alternative blade measures in [421–428](JOINT_421_428.md). The 15 and 27 SD cases span three sites. Medians **among qualifying SD cases** for blade drag, root moment, animal drag and torque are respectively −28.0%, −52.1%, +67.7%, +260.1% at Ca 426, and −30.2%, −53.6%, +66.0%, +239.7% at Ca 500. These conditional values should not be generalized to all SD transects. Percentage changes are relative to the stiff blade.

At Ca 426 and R 0.785, Λ <0.60 yields 0/151, 0.60–<0.65 yields 3/14 and ≥0.65 yields 13/13. At Ca 500 these counts are 0/133, 9/18 and 25/27. The OR and WA maxima at Ca 500 are 0.607 and 0.603. Within this design the orbital excursion relative to blade length separates responses much better than Ca and R alone. It is also a function of geometry and effective mass. These bins are descriptive, not a fitted or universal cutoff.

## Materials at Ca 426.36 and R 0.785

|Case ID|Thickness (mm)|Reference EI (N m²)|Cm|Confirmed of 178|
|---|---:|---:|---:|---:|
|2 reference|0.285|6.4852e−7|1|16|
|4 lower EI paired blade|0.435|1.4183e−7|1|15|
|5 higher EI paired blade|0.320|1.5429e−6|1|16|
|6|0.285|6.4852e−7|0.5|0|
|7|0.285|6.4852e−7|1.5|47|
|8 EI alone|0.285|1.5429e−6|1|16|
|9 thickness alone|0.320|6.4852e−7|1|16|

The two empirical pairs were taken near the 10th and 90th EI percentiles of 86 records. Changing EI alone at fixed similarity coordinates left the four percent changes identical to rounding. This does not imply unchanged absolute forces or irrelevance of stiffness under fixed waves. Cm = 1.5 yields 15 BB, two OR, 26 SD and four WA cases. Only two of the original 16 persist. This is turnover, not monotonic expansion. Cm is a scenario parameter. It also changes required T and Λ. None of these 47 confirmed cases were near a paired hour with the reference material properties.

## Field support

At reference properties, Ca 426 and R 0.785 required speeds of 0.00324–0.547 m/s and periods of 0.679–918 s (median 42.6 s). Only BB row 6 passed the paired-hour check at either main target. Extrapolations are substantial. For each target and transect we then searched the 86 measured thickness–EI combinations, holding local length and width constant. We selected the closest material pair and hour by minimizing the larger relative speed or period error before evaluating loads. This is a best-case support diagnostic. A match does not establish that the material occurred there.

At Ca 426, eight transects have a match within 20% (six BB, one OR, one SD), and two give a confirmed tradeoff under the target waves (BB 6 and SD 65). At Ca 500 seven have a match (six BB, one OR) and three BB transects qualify. SD 65 had only one qualifying material combination. The inverse target requires 0.04479 m/s and 10.238 s versus 0.03805 m/s and 8.71 s at the closest hour.

[Matched hours and 100 replay results](../results/support435.json)

When replacing the inverse targets with the closest hourly speed and period, only three of 15 selected combinations passed. All three were in BB (rows 6, 39 and 41 under case 3). For SD 65 the four differences changed from −29.75%, −52.93%, +12.38%, +117.80% at matched forcing to −28.45%, −50.84%, −24.79%, +2.71% at the hourly proxies. Reference Ca fell to 307.67, R to 0.668 and Λ to 0.468. All 86 material pairs passed numerical checks at this same SD hour and none produced the four-load tradeoff. This does not test every hour or rule out other wave histories. It shows why geometric transfer alone is insufficient evidence for local realization.

## Design and assumptions

The 178 transects retain their measured mean lengths L and widths b. The 86 blade records supplied the reference median thickness d and flexural rigidity EI and paired empirical sensitivities. These are shared material scenarios, not measurements from each transect. Added mass per length is ma = Cm ρ π b²/4 with reference Cm = 1, and blade mass per length ms = ρ b d for neutral buoyancy. For each target (Ca,R), speed U and wave period T were solved from:

- U = √[Ca EI / (ρ b L³)]
- T = R 2π L² √[(ms + ma)/EI] / 1.875104²
- Λ = UT/(2π L) = R √[Ca (d + Cm π b/4)/L] / 1.875104²

The code checks all three identities. Λ is orbital displacement amplitude divided by L. At fixed Ca and R, changing EI alone rescales speed and period in opposite directions. Λ cannot be treated as an additional independent forcing. It combines aspect ratio and effective mass. For a paired comparison keep U and T common for the soft (0.5 EI) and stiff (2 EI) blades. Thus Ca and R are matched among transects at reference EI, and at each multiplier f the common coordinates are Ca/f and R √f.

The four-load criterion requires >1% reductions in integrated blade drag and elastic root bending moment, and >1% increases in local drag and grip torque, comparing soft with stiff. Loads are final three-cycle mean peaks, each computed within the same cycles. Animal results average feasible locations, support configurations, orientations and the six species equally. Species-specific checks are reported separately. Species are crossed with geometries, without assuming local presence. This is a modeled loading experiment. No new field detections, failures or grip measurements enter the analysis.

Runs use 7 modes/600 steps/12 cycles, 8/1,200/24 and 10/2,400/36. Both main targets use all three resolutions on all 178. Other scenarios use the third run for any 8-mode blade relief with paired increases for the pooled animal or at least one species. A confirmed case passes signs and margins at all three settings, <5% change of each endpoint load relative to the middle run, no bed contact, cycle mismatch <0.01 and absolute step energy residual <1%. These screens are sensitivity diagnostics. Cycle mismatch can exclude real unsteady behavior.

Field support uses the previous seven days' representative buoy inputs and modeled within-canopy velocities. Rectangular support tests each variable against its own weekly range. The stricter paired check requires at least one valid-height hourly record with both values within 20% of the target in the same hour. These checks are descriptive and depend on the proxy for speed and the short window. The condition did not have to be observed to enter the simulations.

## Reproduction

Use 429 for cases 0–3 and 430 for cases 4–9. Case 0 reduces Ca and case 1 reduces R. Case 3 increases Ca relative to case 2. Run 431 on cases 2 and 3. Set fresh 429 and 430 artifact IDs in 432 for candidate refinement and fresh 429–432 IDs in 433 for scoring. The 433 artifact includes the full per-stage and per-species load tables. Workflow 434 finds support and 435 freezes only the selected hourly and material inputs and replays those proxies. Regenerate the input list for 435 if changing the panel. Archived results label the row indices starting at zero.

- [Actions 429](https://github.com/zuizui0223/Tampa/actions/runs/52714073555)
- [Actions 430](https://github.com/zuizui0223/Tampa/actions/runs/52714079059)
- [Actions 431](https://github.com/zuizui0223/Tampa/actions/runs/52714162259)
- [Actions 432](https://github.com/zuizui0223/Tampa/actions/runs/52714331818)
- [Actions 433](https://github.com/zuizui0223/Tampa/actions/runs/52714530363)
- [Actions 434](https://github.com/zuizui0223/Tampa/actions/runs/52714694814)
- [Actions 435](https://github.com/zuizui0223/Tampa/actions/runs/52714996275)
