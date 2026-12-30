# When does a flexible blade amplify drag?

![Drag contrasts for nine paired wave interventions](drag419.svg)

[Machine-readable summaries through 419](../results/spectrum420.json)

## Loads and holding answer different questions

At U ×1.2 and T ×1.25, soft versus stiff blades raise region-balanced mean peak force by 17.74%, moment by 21.32% and required grip by 24.89%. Mean force increases in BB and OR and falls in SD and WA. The force difference is positive for all six species averaged over regions. Yet 146/178 transects show >1% force relief, 28 show >1% amplification and the median change is −26.23%. The ratio of pooled forces weights large forces heavily. It cannot be read as the typical transect response. At the same speed and T ×0.75 the pooled force difference is −5.79%. Across the four buoy-derived bins the corresponding differences from low to high speed are −24.0%, −9.9%, +16.4%, +19.5%.

The high/long contrast remains +9.7% after excluding any net positive modeled contact work and +8.5% in 161 resolution-screened noncontact pairs. Restricting further to low cycle mismatch gives −27.6% in 145 transects from three regions. Selection changes the panel. This is not a causal contrast of contact treatments. In the separate 24-cycle check, 135/178 high/long pairs meet resolution and late-window screens. Mean force gap remains positive among these (+0.00367 mN), but is negative (−0.00125 mN) among the 131 passing pairs without contact. Do not generalize the positive pooled result to all noncontact flows.

## What drives the difference?

|Horizontal velocity share, buoy histories|Soft %|Stiff %|
|---|---:|---:|
|Mean|0.191|0.016|
|Fundamental|95.566|97.874|
|Second|2.116|0.870|
|Third|0.524|0.950|
|Fourth and higher|0.171|0.239|
|Cycle departures|1.432|0.051|

For weekly holding at strong grip the baseline gap is −0.427 points, harmonics add −0.431 and cycle departures add +0.603, leaving −0.255 points. The latter offsets loss on average. The earlier residual-only replay in 414 aligned fundamental phase and used a different order. Its residual included both harmonics and cycle departures. They cannot be given the same interpretation. At the high/long endpoint the force gap splits into +0.00164, +0.00079 and −0.00134 mN respectively, total +0.00108 mN. The 24-cycle update reduces the total to +0.00036 mN. Direction of the harmonic and cycle-departure terms persists, magnitude is sensitive.

## Numerical limits

Median absolute step imbalance falls from 0.00582% to 0.00146% for buoy histories and from 0.00538% to 0.00135% in the controlled grid. It decreases in every paired time refinement. The 99th percentiles after refinement are 0.0269% and 0.0119%. Mean absolute differences in squared-velocity shares at the two resolutions for the buoy runs are 0.013 points for the second harmonic and 0.015 for cycle departures. Higher harmonics persist as balance improves. This supports nonlinear dynamics within the model. Three cycles cannot establish aperiodicity, chaos or validation in a flume.

Balance includes signed contact work. The projection contributes positive net work in 35/48 contact pairs in the buoy runs and 22/26 in the grid, with maximum positive work of 0.78% and 1.43% of the normalization scale. This is a possible numerical energy source even with small closure errors. The 600-step replay differs from 409 for Ampithoe lacertosa in BB by up to 0.00551 weekly percentage points, with all other species-region cells matching to rounding. The cause of the small discrepancy is unresolved. The new 600-step pooled gap is −0.2362 points versus −0.2364 previously.

## Within-transect changes of sign

![Reproduced transitions](transitions420.svg)

[Selected pairs and 24-cycle loads](../results/transitions420.json)

From resolution-screened, contact-free endpoints with cycle mismatch below 0.01, 419 identified 47 adjacent changes from >1% relief to >1% amplification. In 420, 152 selected blade states were run at 1,200 steps with eight modes and 24 cycles. Six of 14 period edges and 25 of 33 speed edges retained the ±1% crossing. Requiring no contact, closure below 1% and mismatch below 0.01 again leaves six and 23 respectively. The 29 edges share 15 transects in BB and OR. All six modeled species crossed the margin on each of these 29 edges. These are selected, overlapping simulations, not independent field replicates.

On every retained edge the sign change is present even in a horizontal replay using only DC and the fundamental, with vertical motion, posture and rotation still taken from the full dynamics. The harmonic contribution at the amplified endpoint is positive in 11/29. There is no single harmonic-amplification explanation. Late BB row 6 at Ca 426.36 changes from −35.23% at R 0.628 to +8.78% at 0.785. Holding R at 0.785 and increasing Ca from 296.09 to 426.36 gives −32.28% to +8.78%. At the shared final state the baseline contributes +17.17 points of the full stiff force and harmonics −8.39, with negligible cycle departures. The soft blade's third harmonic reaches 15.04% of squared horizontal velocity, yet the combined higher harmonics attenuate the force gap. At much smaller R, BB row 9 changes from −5.75% to +11.00% at Ca 28,370 as R rises from 0.0132 to 0.0176. The evidence brackets local switches and does not identify a universal resonance.

## Methods

The matched panel retains 178 transects across BB, OR, SD and WA. Six species, two support configurations and two orientations are crossed with each transect. Holding uses 0.1 mN at 10 mm and six length exponents. EI multipliers are 0.5 and 2. Grip and EI are assumptions. Wave histories are based on buoy waves and modeled canopy attenuation. They do not measure leaf trajectories.

- 415 replays four representative sea states per transect, at 600 and 1,200 steps per wave cycle, seven modes, 12 cycles. The model uses the last three cycles. Weekly holding combines valid-hour counts as in 409. Loads are means of cycle peaks at body-feasible positions, with equal state weights for spectra and diagnostics. Means balance transects within regions, then regions. Species are averaged equally. Positive load gaps mean more load on a soft blade. Positive holding gaps mean a benefit.
- 416 crosses speed multipliers 0.8, 1, 1.2 with period multipliers 0.75, 1, 1.25, at both time resolutions. At reference stiffness, Ca = ρ b U² L³ / EI, R = T/T₁ with the linear wet cantilever period from [410–414](PHASE_CONTACT_410_414.md). A speed intervention multiplies Ca by the squared speed factor and a period intervention multiplies R directly. Changes are paired within each transect. The grid is conditional on the modeled forcing.
- 417 repeats both the highest historical speed bin and the high-speed long-period endpoint at eight modes, 1,200 steps and 24 cycles. This changes mode count and transient length together.
- 418 checks the original 409 weekly values by species and region. Paired sensitivity screening requires absolute stepwise energy residual below 1% at 1,200 steps for both EI values and agreement within 5% for each of mean peak force, moment and required grip between resolutions on each blade. The late-window check also requires the same agreement with 417 and closure below 1% there. Additional exclusions are diagnostics only. The principal results include every transect. Opposite signs beyond ±1% of stiff load at adjacent grid points are exploratory sign changes, not estimated critical thresholds.

### Energy and horizontal velocity

Structural energy is bending plus translational kinetic energy. For a blade with neutral buoyancy we check ΔE = Wdrag + Winertia + Wcontact − Dstructural. Water inertia includes added mass as external work. Fluid work is evaluated at corrected midpoints, contact work from the projection reaction and damping from modal velocities. The sum of absolute step residuals is divided by the sum of absolute elementwise drag and inertia work plus absolute step contact work. Also report the absolute net residual on that scale. Closure checks consistency within the modeled structural system, not conservation of the whole water column.

At each blade position, average horizontal velocity over matching phases of the three final cycles. Fourier decompose the mean into DC, fundamental, second, third and higher harmonics. The remainder is the departure of each cycle from the phase average. It can contain transients, subharmonics, drift and numerical error. The decomposition checks Parseval's identity. Percentages are mean shares of squared horizontal velocity, not total mechanical energy.

For loads keep angle, rotation and vertical velocity fixed. Compare DC + fundamental, plus harmonics, plus cycle departures, and both. Split the interaction by averaging both addition orders. The resulting gaps are additive, with DC + fundamental as the baseline. These diagnostic trajectories need not be dynamically self-consistent. No recapture or new fit to field abundances here.

## Reproducibility

Run 415, 416 and 417, then update the pinned run IDs for 418. It exports the three full CSV tables and JSON. Use its run ID for 419. Script 420 embeds the selected edges from 419. For a changed panel reselect edges before replay. For each late pair use 100 × (soft/stiff − 1) on the full force averaged over species. Apply the same sign margin to each species for the species count. For component shares divide each soft-minus-stiff difference by the stiff full force at that endpoint. See JSON for archived results.

- [Actions 415](https://github.com/zuizui0223/Tampa/actions/runs/52709975170)
- [Actions 416](https://github.com/zuizui0223/Tampa/actions/runs/52709979778)
- [Actions 417](https://github.com/zuizui0223/Tampa/actions/runs/52710109519)
- [Actions 418](https://github.com/zuizui0223/Tampa/actions/runs/52710560807)
- [Actions 419](https://github.com/zuizui0223/Tampa/actions/runs/52710733079)
- [Actions 420](https://github.com/zuizui0223/Tampa/actions/runs/52710988207)
