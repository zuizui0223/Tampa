# Flexible eelgrass blades can shed load while increasing forces on their inhabitants

*Research article draft • Northeast Pacific • Author information pending*

## Abstract

Does bending protect an organism living on a flexible surface as effectively as it protects the surface itself? We combined a large-deflection blade model with a spatially resolved model of amphipod drag and torque. We compared paired blades under identical forcing across 178 eelgrass transect geometries and six amphipod taxa. In two controlled wave treatments, reductions in both blade drag and basal moment coincided with increases in both resident loads on 16 and 34 transects, respectively. Holding orbital excursion constant did not preserve the reversal. An independent flume comparison recovered the ranking of two stem mimics by tip motion at each wave period but underestimated reconstructed horizontal drag. Field comparisons showed that a mechanically adjusted habitat measure improved on a conventional environmental model, with limited transfer beyond taxon identity. These results identify a physical route by which protection of a habitat former and protection of its inhabitants can diverge. The frequency and biological consequences of this divergence remain open.

## Introduction

For a small grazer, a blade of eelgrass is both a feeding surface and a moving support. Two blades of equal area may offer different opportunities for attachment. A blade that bends downstream presents less frontal area to the flow, yet an animal near its tip can encounter rapid relative motion when the blade swings back. Whether these effects coincide matters for interpreting surveys that use leaf area to describe habitat availability.

Flume experiments have established that reconfiguration often reduces force on flexible vegetation and that oscillatory forcing can also amplify loads (Luhar & Nepf 2016). Spatially resolved stem tracking reveals differences in phase along the same stem (Jacobsen et al. 2019). These observations motivate a comparison across two scales. The integrated force and basal moment determine the mechanical demand on a blade. The velocity and rotation at a particular attachment site determine the demand on an animal.

We asked three questions. Can lower whole-blade loads coincide with higher loads on an attached animal? Does this sign reversal require contact with the bed? Does accounting for the portion of a blade that an animal could hold improve predictions of occurrence and numerical dominance across meadows and regions?

## Methods

### Paired loading experiment

We used 178 transect templates from Bodega Bay (44), Oregon (8), San Diego (75) and Washington (51). An inextensible planar beam represented the blade. We applied sinusoidal flow, quadratic drag, added mass and elastic bending. The resident experienced relative flow and local rotation without feeding forces back to the blade. We evaluated 101 positions, excluding placements in which the body extended beyond the blade. Reference lengths, two support configurations and two orientations represented six non-caprellid taxa (Supplement).

At each forcing we compared half and twice the reference flexural rigidity EI. For each response we calculated 100 × (soft/stiff − 1) from the last three cycle peaks. A reversal required >1% reductions in integrated blade drag and elastic root moment and >1% increases in mean resident drag and torque. We repeated the calculation at 7, 8 and 10 modes, 600, 1200 and 2400 steps per period and 12, 24 and 36 cycles. The primary screen excluded bed contact and required cycle mismatch below 0.01, normalized energy error below 1% and load differences within 5% of the middle solution.

We matched reference Cauchy number ρbU²L³/EI and wave period divided by the first wet natural period across geometries. Water density, width, orbital speed amplitude and length are denoted by ρ, b, U and L. We also examined excursion relative to length, UT/(2πL), where T is wave period. The targets were selected in earlier Bodega Bay simulations. This comparison tests transport of a mechanism across geometries under prescribed conditions.

### Independent laboratory comparison

We froze the model before comparing it with the four 0.30 m stem examples in Jacobsen et al. (2019). We used their measured characteristic velocities and wave periods, nominal material properties and the model's uniform sinusoidal flow, neutral density and fixed drag coefficient of two. We read approximate peak-to-peak tip travel and phase of maximum displacement relative to the water particle from their Figures 6 and 7a. For the two shorter-period cases we reconstructed a horizontal drag proxy from the published total and inertia distributions (Figures 14–15). We did not fit coefficients to these plots.

### Bed intervention

We repeated 454 previously unresolved seasonal cases with the unilateral bed constraint switched on and off at two resolutions. The unconstrained simulation can penetrate the bed and serves only as a diagnostic. We tracked changes in the four signs separately from the convergence test. The cases were selected for ambiguity and cannot estimate the prevalence of contact.

### Field comparison

Field observations covered 19 sites and 36 site-date combinations. We modeled detection in 1,068 taxon–transect combinations and proportional abundance among classified amphipods in 1,032 combinations with positive denominators. These are relative counts and include absences. We fit ridge fractional logistic models leaving out one entire region or site. We retained all six taxa and restricted predictions to training ranges for each covariate. We averaged squared errors within site, then equally across sites within region and across regions. Our taxon-only comparator estimates a separate baseline for each species. The environmental comparator adds shoot density, wave height and period, epiphytes, macroalgae, shrimp presence, tidal zone and blade area.

We aligned the most recent 140 valid hourly records in the week preceding each survey. We compared a weekly holding adjustment to feasible blade area with peak force and cumulative high-load hours plus the longest interval of subsequent low load. The holding model used four representative wave bins and 36 grip and posture scenarios. Hourly alternatives used either wave forcing alone or a partial offshore current correction. All field analyses reused development regions and are exploratory.

## Results

### Lower blade loads can coincide with higher resident loads

At reference period ratio 0.785 and Cauchy numbers 426 and 500, respectively, 16 and 34 of 178 geometries passed the four-response screen. All six taxa met the resident criteria in 13 and 29 cases. The two treatments shared geometries. Together they identified 36 distinct transects, seven from Bodega Bay and 29 from San Diego. At Cauchy number 426, among qualifying San Diego cases, median blade drag and root moment fell by 28% and 52%, whereas resident drag and torque rose by 68% and 260%. These conditional magnitudes describe selected reversals.

In one San Diego geometry, preserving relative excursion at 0.647 while reducing speed and increasing period changed the resident drag response from +12% to −28%. Blade drag fell by about 30% in both cases. Thus the excursion ratio alone did not specify the direction of the local response.

### Laboratory comparison exposes a force bias

The model correctly ordered the two materials by excursion at both periods. Mean absolute errors were about 46 mm in tip travel and 21° in phase across four graphical comparisons. For the more flexible mimic at 2 s, the model predicted a phase of +20° against roughly −9°. Predicted peak horizontal drag was 5.9 and 13.5 mN against reconstructed values near 15 and 27 mN for the more flexible and stiffer mimics. Numerical refinement barely changed the predictions. The discrepancy limits interpretation of absolute load thresholds.

### Contact changes some classifications, with weak numerical support for reversals

The bed constraint activated in 353 of the 454 cases at the finer of two settings. Switching the constraint changed 22 sign classifications. Only 22 contact pairs passed the joint resolution, energy and cycle checks. None of these passed pairs changed classification. The primary noncontact cases establish that contact is unnecessary for a reversal in the model. These additional calculations leave the magnitude of the contact effect unresolved.

### A holding adjustment improves on area in all four regions

![Prediction error relative to the environmental model](transfer463.svg)

With a common 140-hour exposure window, the holding adjustment reduced regional transfer error for detection by 5.09% and share by 2.89% relative to the environmental model. The direction was consistent in all four regions, although the respective gains were only 0.08% and 0.35% in San Diego. For held-out sites the gains were 4.41% and 3.62%. Adding recapture changed regional gains to 5.26% and 2.84%. Gains were similar under the legacy windows (4.99% and 2.79% for holding).

|Outcome and holdout|Taxon only|Environment with area|Holding adjustment|Peak with currents|Hours and rest with currents|
|---|---:|---:|---:|---:|---:|
|Detection, region|0.14671|0.19095|0.18123|0.18584|0.18317|
|Detection, site|0.12615|0.13814|0.13206|0.13800|0.13494|
|Share, region|0.03939|0.04079|0.03961|0.04084|0.03989|
|Share, site|0.03658|0.03577|0.03447|0.03591|0.03591|

Mean squared errors. The holding adjustment outperformed taxon identity alone for share at new sites, but taxon identity alone performed best for regional transfer. For detection, weighting individual rows instead of regions changed the ordering of the peak and time predictors. We found no consistent separation of acute and cumulative exposure effects.

## Discussion

A blade can reduce its integrated load while increasing the speed of water relative to an animal attached to a small part of its surface. The distinction between whole-organ and local loading makes the apparent conflict physically plausible without requiring a transfer of conserved energy from plant to animal. The matched simulations identify conditions under which the conflict is possible. They do not imply a typical cost of flexibility. Even a large increase in predicted torque may have little biological effect when the absolute load remains below the animal's holding limit.

The laboratory comparison helps locate the uncertainty. A uniform sinusoid omits the asymmetric crest and trough velocities in the longer wave. The constant drag coefficient also misses the range inferred at low Keulegan–Carpenter numbers. The discrepancy in short-wave drag and the phase sign error argue for synchronized measurements of blade motion, near-blade flow and force before using the model for absolute detachment thresholds. The two simulated material responses provide only four comparisons from one experiment.

In the field, the modest but consistent benefit over geometric area supports examining attachment constraints alongside habitat quantity. The strongest evidence concerns local variation in relative abundance. A large part of geographic variation is already captured by species identity. Genus-level records in Washington and the small Oregon panel further limit regional interpretation. The holding model integrates uncertain postures and force thresholds, so its performance cannot identify individual grip strengths. Neither fatigue nor recolonization was observed. The field comparison does not independently demonstrate that load reversals caused changes in abundance.

The distinction between available surface and mechanically accessible surface suggests a direct experiment. At fixed blade area and orbital excursion, vary wave period and flexural rigidity independently. Simultaneously measure basal moment, relative flow at marked attachment positions and retention of animals with known grip strength. A useful falsification would be a reversal in the modeled regime that disappears when the observed blade trajectory replaces the simulated trajectory.

## Data and references

[Supplementary methods, sources and computational record](supplement463.md). [Field survey inputs from Aoki and collaborators](https://github.com/lillian-aoki/EelgrassEpifaunaDisease/tree/3bed8c8ac81ed2ab6a13e1ddab45b3c5c682f517/data/input). [Matched simulations](../docs/MATCHED_429_435.md) and [period substitutions](../docs/DRIVERS_436_437.md).

- Luhar M, Nepf HM (2016). [Wave-induced dynamics of flexible blades](https://www.sciencedirect.com/science/article/pii/S0889974615002613). Journal of Fluids and Structures.
- Jacobsen NG, Bakker W, Uijttewaal WSJ, Uittenbogaard R (2019). [Experimental investigation of the wave-induced motion of and force distribution along a flexible stem](https://doi.org/10.1017/jfm.2019.739). Journal of Fluid Mechanics 880, 1036–1069.
