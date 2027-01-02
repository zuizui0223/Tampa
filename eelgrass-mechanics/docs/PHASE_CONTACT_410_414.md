# Strong grip on flexible blades | 410–414

![Crossed wave experiment](crossed412.svg)

[Archived results, indices and field definitions](../results/phase414.json)

## What changes sign?

The four-region mean holding advantage at U × 1.2 goes from +0.028 to −0.008 to −0.095 points per exposure as T increases. The last cell is −0.160 in Bodega Bay and −0.222 in Oregon, zero in San Diego and +0.001 in Washington (rounded). Under buoy-derived histories, weekly gains are −1.484, +0.418, 0 and +0.120 points respectively. Region-balanced soft and stiff means are 97.559% and 97.795%. Across the species in archive order, gains are +0.276, −0.482, −0.181, −0.447, −0.613 and +0.028 points. A negative interaction with grip in 409 does not imply negative strong-grip gains everywhere.

The 1,000 ≤ Ca < 10,000 and 0.1 ≤ R < 1 cell has a negative mean under both buoy-derived states (−0.261 points, 28 transects across four regions) and the controlled grid (−0.059, 26 across three). These are descriptive averages over represented states, not a general transition boundary. Correlations between log Ca and log R are −0.950 and −0.954 respectively.

Only seven unique transects in BB and OR supplied the 16 selected adjacent reversal pairs (seven increasing period, nine increasing speed). At half step all retained sign and 14 cleared the margin. At eight modes and 20 cycles, 12 retained sign and margin. Only two original edges, both in BB row index 6, pass the cycle-mismatch screen on both sides. In that transect at fixed Ca 426, R 0.628 → 0.785 changes the refined gain from +0.228 to −0.163 points. At fixed R 0.785, Ca 296 → 426 changes it from +0.118 to −0.163. No contact contribution. At the negative endpoint the refined decomposition is +0.745 pose, −0.760 aligned motion, −0.148 phase. Thus phase matters locally even though it does not explain the pooled loss. No claim of resonance.

## Where the weekly loss arises

Adding the contact constraint last gives +0.088 pose, −0.404 aligned motion, +0.038 phase and +0.042 contact = −0.236 points (rounded). Only 27 transects experience contact in at least one of the paired histories. The raw difference between these transects and other transects does not identify the effect of contact. In the constrained path the mean peak drag averaged across states and body positions falls from 0.03839 mN on stiff to 0.03265 on soft for the pose-only replay, yet full loads average 0.00742 and 0.00796 mN respectively. These are equal-state means over all sampled positions, not the weekly retention metric.

|Constrained replay stage|Soft weekly %|Stiff weekly %|Increment in gap, points|
|---|---:|---:|---:|
|Pose only|95.1651|94.9810|0.1841|
|Aligned horizontal fundamental|98.1270|97.9182|0.0247|
|Add remaining horizontal velocity|96.8092|97.3802|-0.7797|
|Add vertical velocity|97.7229|97.8981|0.3958|
|Add angular velocity|97.5820|97.8411|-0.0840|
|Restore horizontal phase|97.5586|97.7949|0.0228|

The largest negative step is the residual horizontal velocity. It contains higher harmonics, drift and any nonperiodic motion. The replay does not resolve those causes. The positive differential phase term occurs because both leaves lose retention but the stiffer blade loses more. Compute the middle stages from 414 by averaging H414 within region and then across regions, multiplying by 100. The endpoints and aligned-with-rotation stage are columns 4–6 of absolute (one-based). Difference soft minus stiff and then take consecutive changes.

## Design and interpretation

We kept the v409 178 transects, four regions and six species, comparing EI multipliers 0.5 and 2. Strong grip means 0.1 mN at 10 mm with equal weight over six scaling exponents, two support configurations and directions. Species are crossed with all transects. Neither grip nor the stiffness contrast is a field measurement for these samples. No recapture. All signs below refer to flexible minus stiff, in percentage points of the modeled fraction retained conditional on body fit.

For reference EI, Ca = ρ b U² L³ / EI (Cd = 2) and R = T / T1 = T 1.875104² sqrt(EI / (ρ b d + ρ π b²/4)) / (2 π L²). U is modeled orbital speed amplitude inside the canopy. T1 is the linear wet cantilever period with added mass. It is a reference scale, not the nonlinear period during bed contact. For stiffness multiplier f the actual coordinates become Ca/f and R sqrt(f). Comparisons use a common reference so each soft–stiff pair stays in one bin.

- 410 uses the same four representative speed-period pairs and valid hourly weights as 409, with the same finite-window peak force and moment criteria. The regional × species weekly values agree with 409 to 1e−10. A weekly index multiplies hourly factors before averaging across scenarios. Means give equal weight to transects within regions and then equal weight to regions.
- 411 crosses U/mean U = 0.8, 1, 1.2 and T/mean T = 0.75, 1, 1.25 within each transect. This varies reference Ca and R independently within a transect. Across transects they still covary. Scores here are single-exposure holding fractions averaged over the final three cycles. Do not equate them with weekly changes.
- 412 bins Ca at 10, 100, 1000, 10000 and R at 0.1 and 1. In each cell average valid states within transects before balancing represented regions. Adjacent changes require gains above +0.01 and below −0.01 points or vice versa. These exploratory brackets do not estimate a universal threshold.
- 413 repeats selected edges at 1,200 steps per cycle (7 modes and 12 cycles, then 8 modes and 20 cycles together). This checks selected signs only. A mismatch of at least 0.01 is a warning about cycle repeatability.
- 414 uses the same constrained trajectory to partition the aligned-motion term. At each support and cycle represent horizontal leaf velocity as a sin(ωt) + b cos(ωt) + residual with water proportional to sin(ωt). Replace the fundamental with hypot(a,b) sin(ωt) to align phase. Keep the actual angle in all replays. Force is resolved along and across the body and integrated with its moment. Motion interventions are diagnostic load replays and need not be kinematically self-consistent.

The first decomposition uses an unconstrained path for pose, aligned motion and phase, then adds the full change from imposing contact. A free trajectory may cross the bed and is used only as a counterfactual. The second decomposition retains contact throughout. Component assignments are order dependent under thresholding. Do not add the contact term again to the second decomposition.


## Reproduction

Run 410 and 411, then 412 with the corresponding run IDs, followed by 413 using the 412 artifact. 414 runs independently on the 410 code. For a fresh replay update pinned artifact IDs in the scoring workflows. The 412 artifact includes transect-level CSVs. The JSON here preserves the summaries, refinement pairs and 414 inputs after artifact expiry.

- [Actions 410](https://github.com/zuizui0223/Tampa/actions/runs/52708433587)
- [Actions 411](https://github.com/zuizui0223/Tampa/actions/runs/52708573607)
- [Actions 412](https://github.com/zuizui0223/Tampa/actions/runs/52708784312)
- [Actions 413](https://github.com/zuizui0223/Tampa/actions/runs/52708959315)
- [Actions 414](https://github.com/zuizui0223/Tampa/actions/runs/52709016578)
