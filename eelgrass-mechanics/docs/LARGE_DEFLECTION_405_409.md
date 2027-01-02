# Flexible blades and amphipod retention under waves

The fixed panel covers 178 transects (Bodega Bay 44, Oregon 8, San Diego 75, Washington 51), 36 site-dates and six taxa. See [machine-readable results and axis labels](../results/deflection409.json). Each region has equal weight. Simulation averages give equal weight to transects within a region and to species across the full factorial grid. Field losses average within sites first and only score taxa detected in training regions. These are different estimands.

![Flexibility responses](interaction406.svg)

## Field transfer

Leave one region out, using the v402 controls and raw blade area throughout. The baseline includes species, density, wave height and period, epiphytes, macroalgae, shrimp and tidal zone. A penalized fractional logit adds one log effective-area adjustment per fit, averaging predictions across 36 assumptions. The v409 tests match the v402 sample sizes and baseline errors. Positive values below are percent reductions in held-out mean squared error against the raw-area model at reference EI.

|Outcome|Records / sites|Holding only|With recapture|BB / OR / SD / WA with recapture|
|---|---:|---:|---:|---|
|Detection|905 / 19|6.32|6.48|2.76 / 15.22 / 0.03 / 10.36|
|Share of classified amphipods|872 / 18|3.74|3.71|3.40 / 5.24 / 0.65 / 3.90|

With recapture, 17/19 and 11/18 sites improved respectively. Varying EI across the grid gives 6.34–6.48% and 3.60–3.77%. Predictive support for retention does not identify a specific stiffness or establish a separate recapture benefit. The four folds reuse the development panel. Oregon has only eight transects. Zero denominators are excluded for shares. Genus-only records are not assigned to species.

## Observed wave proxies and conditional contributions

The 7 days before survey provide 140–168 valid hourly wave-height records per transect. From v402, U = 0.1 π Hs / T times the canopy attenuation factor based on shoot density, length, width and macroalgal mass. This is a modeled orbital speed amplitude, not an in situ current. For v409 use four speed ranks (84, 67, 14, 3 slots), with a paired speed and period near each bin median, weighted by valid hours. Interpolation supports ranking. Missing height hours receive zero weight. Recapture integrates encounters until reversal or settling with assumed swimming speeds. Products assume redistribution each hour and do not retain event order.

In v408 add mean period and fit log mean U, variance and fraction of valid hours above the weekly mean + 1.645 SD. The median exceedance fraction is 3.85%. Compare the full model with one term removed, using 100 × (1 − full MSE / reduced MSE).

|Outcome|Mean|Variance|Exceedance fraction|
|---|---:|---:|---:|
|Detection|−13.80|−9.23|−12.29|
|Share|−0.12|+0.66|+1.39|

Mean and SD correlate at 0.779. With cutoffs 1.28 and 2 SD the share improvements for frequency become −3.30% and +0.85%. These conditional predictive contributions do not establish independent causal effects. Exceedance hours do not count separate storms.

## Controlled contrasts

At each transect use the mean period and a two-state amplitude distribution. For mean m, SD s and high-state probability q the states are m − s√(q/(1−q)) and m + s√((1−q)/q). Code checks positivity, mean and variance. At reference stiffness and middle grip the following are weekly retained fractions in percent, averaging over exponents and postures without recapture.

|Change|Levels|Retention|
|---|---|---|
|Mean at fixed variance, q = 10%|0.8, 1, 1.2 × mean|83.31, 75.17, 66.70|
|Variance at fixed mean, q = 10%|0, 0.25, 1 × variance|96.17, 89.31, 75.17|
|High-state share at fixed mean and variance|25%, 10%, 5%|83.13, 75.17, 66.74|

Reducing q increases peak magnitude and skewness. This contrast identifies a tail-shape response. It cannot isolate frequency at a fixed peak.

EI multipliers are 0.5, 1 and 2 against the blade median. Grip at 10 mm is 0.025, 0.05 or 0.1 mN times (length in mm / 10) raised to 0, 1, 1.5, 2, 2.5 or 3. Two support configurations and both orientations are considered. Grip and EI are scenarios. A position must fit the body and pass both force and moment limits. Conditional holding fractions are raised to the effective number of hours. These are retention indices, not observed survival.

The interaction is the soft-minus-stiff gain at strong grip minus that gain at weak grip. Negative values indicate diminishing gains or antagonism on the additive scale. With buoy histories the gains are +2.38 and −0.24 percentage points (interaction −2.62, with recapture −2.65). Regional interactions are −5.48, −2.35, −0.45, −2.20 in BB, OR, SD, WA. All six species averages are negative. This does not imply every cell is negative. BB is positive under the synthetic 10% scenario (+2.46). No direct field measurement of a grip-by-EI interaction was available.

## Numerical checks and reproduction

The dynamic planar beam retains finite rotations and inextensibility. Frictionless contact projects configurations at material nodes onto the allowed side of the bed. The solver permits local reversals and checks finite loads, minimum height and rotation per step. It does not resolve blade self-contact or bed friction. The default uses seven modes, 600 steps per cycle and the last three of 12 cycles. This measures finite-window loads.

- Matched grid 3 × 178 × 13 = 6,942 solutions, 511 touching the bed, minimum height −9.21e−10 blade lengths, no substitute wave states. In 770 solutions the squared cycle mismatch was at least 0.01. Buoy histories gave 2,136 solutions with 75 contacts and 153 such mismatches.
- At the rare high state, doubling temporal resolution changed the mean holding fraction by 0.37 percentage points in absolute terms (maximum 7.67 across transects). Eight modes and 20 cycles together changed it by 1.49 points (maximum 19.79). Individual transects remain sensitive.
- Recomputing both states and both EI endpoints at 1,200 steps gives interactions −2.50, −2.73, −5.44 points at q = 25%, 10%, 5%, versus −2.48, −2.02, −5.44. Direction is more stable than magnitude.

Run the Actions workflows in this branch. For a fresh replay of 406 replace the pinned 405 run-id with the new successful matrix run before scoring. The other checks do not require the 405 artifacts. Archived summaries remain available after artifact expiry.

- [404 input audit](https://github.com/zuizui0223/Tampa/actions/runs/52706153248)
- [405 matched beam simulations](https://github.com/zuizui0223/Tampa/actions/runs/52706571673)
- [406 matched contrasts](https://github.com/zuizui0223/Tampa/actions/runs/52706874871)
- [407 half time step](https://github.com/zuizui0223/Tampa/actions/runs/52706883317)
- [408 conditional predictor comparisons](https://github.com/zuizui0223/Tampa/actions/runs/52706963320)
- [409 buoy histories](https://github.com/zuizui0223/Tampa/actions/runs/52707169248)
