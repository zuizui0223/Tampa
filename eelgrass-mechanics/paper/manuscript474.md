# When does bending protect an eelgrass blade more than its inhabitants?

*Research article draft • Northeast Pacific • Author information pending*

## Abstract

Flexible leaves reconfigure in waves, changing both the total force on the plant and the local flow experienced by attached animals. We paired a large-deflection model with estimates of drag and torque on six amphipod taxa across 178 eelgrass transect geometries from four regions. In uniform sinusoidal flow, flexibility reduced both whole-blade loads while increasing both mean animal loads in 34 geometries at a reference Cauchy number of 500. A drag coefficient varying with Keulegan–Carpenter and Reynolds numbers retained 34 cases. Introducing both crest skewness and vertical shear reduced the count to six, all from San Diego. Comparisons with laboratory mimics showed smaller errors in canopy height and reconstructed drag under the combined model, but substantial underprediction of two sensor peaks. Across six forcing and drag assumptions, a holding adjustment to leaf area consistently improved predictions over a model with geometric area and environmental covariates. The combined model reduced region-held-out squared errors by 5.51% for detection and 2.71% for relative abundance. Taxon identity alone predicted both outcomes better across regions. Thus the predicted reversal depends strongly on flow structure, whereas the incremental predictive value of attachment habitat persists across model choices.

## Introduction

For a small grazer, a blade of eelgrass is both a feeding surface and a moving support. Two blades of equal area may offer different opportunities for attachment. A blade that bends downstream presents less frontal area to the flow, yet an animal near its tip can encounter rapid relative motion when the blade swings back. Whether these effects coincide matters for interpreting surveys that use leaf area to describe habitat availability.

Flume experiments have established that reconfiguration often reduces force on flexible vegetation and that oscillatory forcing can also amplify loads (Luhar & Nepf 2016). Spatially resolved stem tracking reveals differences in phase along the same stem (Jacobsen et al. 2019). These observations motivate a comparison across two scales. The integrated force and basal moment determine the mechanical demand on a blade. The velocity and rotation at a particular attachment site determine the demand on an animal.

An animal that stays on a blade also has time to feed. Amphipods can consume epiphytes that compete with eelgrass for light, so retention could affect the plant through grazing. Experiments have shown that the effects of grazers on epiphytes depend on shoot density and grazer composition (Voigt & Hovel 2019). This raises a further question. Does the ability to stay attached change how the abundance of grazers relates to the food remaining on a blade?

We first asked three mechanical and distributional questions. Can lower whole-blade loads coincide with higher loads on an attached animal? Does this sign reversal require contact with the bed? Does accounting for the portion of a blade that an animal could hold improve predictions of occurrence and numerical dominance across meadows and regions?

## Methods

### Paired loading experiment

We used 178 transect templates from Bodega Bay (44), Oregon (8), San Diego (75) and Washington (51). An inextensible planar beam represented the blade. We applied periodic flow, quadratic drag, added mass and elastic bending. The resident experienced relative flow and local rotation without feeding forces back to the blade. We evaluated 101 positions, excluding placements in which the body extended beyond the blade. Reference lengths, two support configurations and two orientations represented six non-caprellid taxa (Supplement).

At each forcing we compared half and twice the reference flexural rigidity EI. For each response we calculated 100 × (soft/stiff − 1) from the last three cycle peaks. A reversal required >1% reductions in integrated blade drag and elastic root moment and >1% increases in mean resident drag and torque. We repeated the calculation at 7, 8 and 10 modes, 600, 1200 and 2400 steps per period and 12, 24 and 36 cycles. The primary screen excluded bed contact and required cycle mismatch below 0.01, normalized energy error below 1% and load differences within 5% of the middle solution.

We matched reference Cauchy number ρbU²L³/EI and wave period divided by the first wet natural period across geometries. Water density, width, orbital speed amplitude and length are denoted by ρ, b, U and L. We also examined excursion relative to length, UT/(2πL), where T is wave period. The targets were selected in earlier Bodega Bay simulations. This comparison tests transport of a mechanism across geometries under prescribed conditions.

![Blade motion and forcing](fig1.svg)

**Figure 1. Local and whole-blade mechanics.** (a) Schematic of opposing instantaneous velocities at one attachment position. Total drag integrates forces along the blade. Animal loading also depends on the local velocity difference and rotation. (b) Waveforms with equal root mean square speed. (c) Multipliers evaluated at the moving height of each blade element.

### Flow structure and laboratory checks

We compared a uniform sinusoid with constant blade drag coefficient (M0), a KC-dependent coefficient (M1) and a Reynolds sensitivity added to M1 (M2). Starting from M2 we added a second harmonic (M3), vertical shear (M4), or both (M5). These are prescribed perturbations. We did not measure shear or crest skewness at survey locations. The same six alternatives drove both the paired loading experiment and the field calculation.

We compared tip travel, phase and reconstructed horizontal drag against published figures for two materials and two periods (Jacobsen et al. 2019). We then compared mean modeled tip height with deflected canopy height for scaled seagrass mimics (Vettori 2025) and peak horizontal base reaction with a force sensor for a single artificial salt-marsh leaf (Zhang & Nepf 2024). The latter comparison also used measured velocity profiles in place of the prescribed waveform and shear. These distinct endpoints were evaluated separately. No parameters were fitted to minimize benchmark error.

### Bed intervention

In an earlier reference-model diagnostic we repeated 454 previously unresolved seasonal cases with the unilateral bed constraint switched on and off at two resolutions. The unconstrained simulation can penetrate the bed and serves only as a diagnostic. We tracked changes in the four signs separately from the convergence test. The cases were selected for ambiguity and cannot estimate the prevalence of contact.

### Field comparison

Field observations covered 19 sites and 36 site-date combinations. We modeled detection in 1,068 taxon–transect combinations and proportional abundance among classified amphipods in 1,032 combinations with positive denominators. These are relative counts and include absences. We fit ridge fractional logistic models leaving out one entire region or site. We retained all six taxa and restricted predictions to training ranges for each covariate. We averaged squared errors within site, then equally across sites within region and across regions. Our taxon-only comparator estimates a separate baseline for each species. The environmental comparator adds shoot density, wave height and period, epiphytes, macroalgae, shrimp presence, tidal zone and blade area.

We used the most recent 140 valid hourly records within the preceding week. Four speed bins represented wave exposure at the paired periods. We calculated the fraction of feasible attachment area satisfying modeled grip constraints in each bin and compounded these fractions across hours under repeated redistribution. We added the implied log-area adjustment to the environmental comparator, averaging predictions across 36 grip and support scenarios. Field fits use reference stiffness, whereas the paired loading test contrasts two stiffnesses. All four regions informed model development.

### Linking attachment to grazing

In exploratory analyses we let the association of blade area with each outcome vary with epiphyte and macroalgal load. We then tested the additional predictive contribution of holding area. To examine the reciprocal link, we treated epiphyte load as the response. We summed counts weighted by laboratory epiphyte feeding rates for five taxa (Best & Stachowicz 2013) and tested whether the relationship with epiphytes varied with modeled retention, blade area and shoot density within site and date. We also compared annual lags in both directions ([Supplementary analyses](biotic481.md)).

## Results

### Laboratory performance depends on the response

![Laboratory benchmark errors](fig2.svg)

**Figure 2. Absolute errors across six model specifications.** Panels a and b use four graphical estimates of tip motion, c uses two graphical force reconstructions and d uses 309 matched canopy experiments. Vertical scales differ. The sensor comparison is reported separately in Table S2.

From M0 to M5, mean absolute error fell from 46.3 to 40.3 mm for tip travel and from 20.8° to 19.7° for phase. The model still predicted the wrong phase sign for the flexible mimic at 2 s. Horizontal drag error fell from 11.08 to 3.02 mN, and canopy height error from 5.99 to 5.66 mm. In contrast, mean absolute error in two sensor peaks rose from 3.39 to 3.66 mN. Substitution of measured profiles yielded 3.40 mN. Neither case reproduced the observed peak magnitude.

### Flow structure restricts the reversal

![Counts of qualifying geometries](fig3.svg)

**Figure 3. Reversals across the same 178 geometries.** Total bar height gives the number passing the mean-load criterion and numerical checks. The darker portion also passes both local criteria separately in all six taxa. Reference period ratio equals 0.785. M3 and M4 are parallel modifications of M2.

At Cauchy numbers 426 and 500 the reference model yielded 16 and 34 qualifying geometries. The KC and Reynolds formulation retained 17 and 34. Adding skewness alone reduced these counts to 3 and 8, while shear alone yielded 1 and 10. With both changes the counts fell to 0 and 6. At 500, 25 comparisons under skewness alone reached a bed-contact exclusion, compared with three under the combined treatment. The changes in counts therefore reflect both loading and eligibility.

![Changes in the four loads](fig4.svg)

**Figure 4. Paired response of the six M5 reversals at Ca 500.** Labels identify zero-based transect rows from San Diego. Percentages compare flexible with stiff blades. Animal responses are averaged across taxa. These selected cases describe magnitudes conditional on passing the screen.

All six were among the original 34 cases. Blade drag fell by 34.5–37.2% and elastic basal moment by 56.7–57.8%. Mean animal drag rose by 1.3–20.4% and torque by 35.9–99.0%. Four geometries satisfied both animal criteria for every taxon. The other two satisfied them for one and four taxa.

### Contact changes some classifications, with weak numerical support for reversals

The bed constraint activated in 353 of the 454 cases at the finer of two settings. Switching the constraint changed 22 sign classifications. Only 22 contact pairs passed the joint resolution, energy and cycle checks. None of these passed pairs changed classification. The primary noncontact cases establish that contact is unnecessary for a reversal in the model. These additional calculations leave the magnitude of the contact effect unresolved.

### Holding area adds predictive information within the environmental model

![Prediction gains](fig5.svg)

**Figure 5. Transfer of the holding adjustment.** (a) Percent reduction in balanced mean squared error relative to the environmental model containing geometric area. Lines connect model labels for readability. (b) Separate regional holdouts under M5 for Bodega Bay, Oregon, San Diego and Washington.

Across specifications, regional gains ranged from 4.05 to 6.26% for detection and 1.47 to 3.53% for share. M5 improved both outcomes in every region, with detection gains ranging from 0.06% in San Diego to 15.79% in Oregon. Site holdouts gave balanced gains of 4.31% and 3.45%. Under M5, the holding model surpassed taxon identity alone only for share in held-out sites (Table S4). M3 also narrowly surpassed that comparator for regional share.

### Attachment and algal resources

After allowing blade area to interact with both algal measures, adding the holding adjustment under M5 reduced detection and share errors by 3.25% and 2.61% across regions and 3.05% and 3.16% across sites. Interactions of the holding adjustment itself with the two algal measures provided no consistent further gain.

Within surveys, grazer abundance weighted by potential feeding was more negatively associated with epiphyte load where modeled retention was higher (standardized interaction −0.55). Two sites supplied 94% of the variation in the interaction term. The estimate fell to −0.17 without them and to −0.03 in a separate comparison restricted to variation within tidal zones. Unweighted counts gave similar results. Higher potential feeding did not precede lower epiphyte loads at the next annual survey.

## Discussion

A blade can reduce its integrated load while increasing the speed of water relative to an animal attached to a small part of its surface. The distinction between whole-organ and local loading makes the apparent conflict physically plausible without requiring a transfer of conserved energy from plant to animal. The matched simulations identify conditions under which the conflict is possible. They do not imply a typical cost of flexibility. Even a large increase in predicted torque may have little biological effect when the absolute load remains below the animal's holding limit.

The strong dependence on flow structure has two implications. First, varying the drag coefficient alone gave little indication of how many reversals would survive a change in the velocity field. A bent tip samples a different part of the vertical profile, while crest skewness changes the timing and amplitude of relative motion. The separate interventions cannot quantify how much each pathway contributes under natural waves. Second, the two laboratory force comparisons disagree about improvement. Reconstructed drag excludes inertia, whereas the sensor responds to a support reaction. Unmodeled support forces, three-dimensional motion and the use of idealized material parameters could contribute to the difference.

San Diego provided every surviving reversal but the smallest regional prediction gains. This contrast cautions against interpreting improved prediction as evidence for the reversal itself. Holding area integrates a wide range of exposures, including conditions in which both organisms benefit from flexibility.

In the field, the modest but consistent benefit over geometric area supports examining attachment constraints alongside habitat quantity. The strongest evidence concerns local variation in relative abundance. A large part of geographic variation is already captured by species identity. Genus-level records in Washington and the small Oregon panel further limit regional interpretation. The holding model integrates uncertain postures and force thresholds, so its performance cannot identify individual grip strengths. Neither fatigue nor recolonization was observed. The field comparison does not independently demonstrate that load reversals caused changes in abundance.

Independent experiments help interpret the two directions of this relationship. Across 15 ZEN sites, grazer access was associated with 21.6% lower epiphyte chlorophyll per unit eelgrass than grazer deterrence. The manipulation affected several grazer groups. In San Francisco Bay, A. valida reduced both epiphyte load and eelgrass mass in mesocosms. In Québec, amphipod abundance at the end of a growth interval was positively associated with leaf elongation at low initial epiphyte load, whereas initial counts gave no comparable evidence. Together these observations show why a reduction in algal load alone cannot establish a benefit to the plant. We found no transferable threshold at which the plant response changed sign ([independent experiments and feeding assays](switch491.md)).

These surveys suggest a way to distinguish access to food from removal of food. Epiphytes can attract amphipods and decline as amphipods feed. Tidal exposure can change both processes and also alter algal production. The weak within-zone relationship leaves these pathways unresolved. A crossed experiment could vary leaf motion and grazer access at equal initial epiphyte load and shoot density. Paired grazer exclusions would measure algal loss under flow alone. Measuring subsequent loss per grazer-hour alongside residence time would distinguish a longer feeding opportunity from faster consumption while attached.

The distinction between available surface and mechanically accessible surface suggests a direct experiment. At fixed blade area and orbital excursion, vary wave period and flexural rigidity independently. Simultaneously measure basal moment, relative flow at marked attachment positions and retention of animals with known grip strength. A useful falsification would be a reversal in the modeled regime that disappears when the observed blade trajectory replaces the simulated trajectory.

## Data and references

[Supplementary methods, sources and computational record](supplement474.md). [Field survey inputs from Aoki and collaborators](https://github.com/lillian-aoki/EelgrassEpifaunaDisease/tree/3bed8c8ac81ed2ab6a13e1ddab45b3c5c682f517/data/input). [Matched simulations](../docs/MATCHED_429_435.md) and [period substitutions](../docs/DRIVERS_436_437.md).

- Luhar M, Nepf HM (2016). [Wave-induced dynamics of flexible blades](https://www.sciencedirect.com/science/article/pii/S0889974615002613). Journal of Fluids and Structures.
- Jacobsen NG, Bakker W, Uijttewaal WSJ, Uittenbogaard R (2019). [Experimental investigation of the wave-induced motion of and force distribution along a flexible stem](https://doi.org/10.1017/jfm.2019.739). Journal of Fluid Mechanics 880, 1036–1069.

- Vettori D (2025). [Wave attenuation of seagrass in combined wave-current flows](https://doi.org/10.5281/zenodo.14712025). Zenodo, version 1.
- Zhang X, Nepf H (2024). [Laboratory data on individual plant reconfiguration, force and meadow flow](https://doi.org/10.5194/essd-16-1047-2024). Earth System Science Data 16, 1047. [Data archive](https://doi.org/10.6084/m9.figshare.24117144).

- Best RJ, Stachowicz JJ (2013). [Phylogeny as a proxy for ecology in seagrass amphipods](https://doi.org/10.1371/journal.pone.0057550). PLOS ONE 8, e57550.
- Voigt EP, Hovel KA (2019). [Eelgrass structural complexity mediates mesograzer herbivory on epiphytic algae](https://doi.org/10.1007/s00442-018-4312-2). Oecologia.
