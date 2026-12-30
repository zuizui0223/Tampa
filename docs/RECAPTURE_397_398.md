# Can another shoot compensate for single-blade mechanical exclusion?

[397 workflow](https://github.com/zuizui0223/Tampa/actions/runs/52691377486) · [398 workflow](https://github.com/zuizui0223/Tampa/actions/runs/52691462081) · [397 estimates](../results/recapture397.json) · [398 controls](../results/recapture398.json)

![Conditional probabilities and regional error reductions](recapture397.svg)

## Physical assumptions

Reuse [395](CANOPY_394_396.md) with six non-Caprella taxa and 178 transects. G is the fraction fitting on the original blade. H is the fraction also meeting force and moment thresholds. R = H/G represents retention for uniformly sampled feasible starting positions. It is a spatial proxy. No detachment events or grip forces were directly measured.

Assume a spatial Poisson process of other shoots with intensity d, nominal spacing 1/sqrt(d) and one vertical receiving strip of width b and length L per shoot. Exclude the original shoot. Start at a uniformly sampled height (12 midpoints). Drift horizontally at the 395 attenuated velocity U sin(2πt/T), swim transversely at speed v, descend at 2 cm/s and stop at the bed or next flow reversal. Integrate horizontal speed using 32 midpoints. One-way travel avoids counting the return excursion twice. Thin encounters by H, assuming independent uniform landing positions with the same blade mechanics. Conditional attachment probability is the height average of 1 − exp(−d b path H). No contact latency, explicit tube shelter, shoot clustering, or active targeting. Other leaves on the same shoot are omitted. These are conditional scenarios, not empirical probabilities.

The existing motility table codes both Ampithoe species as swimmers and four other taxa as crawlers. Scenario speeds 3 and 0.5 cm/s are effective transverse speeds. No matching six-species velocity measurements were found. [Independent tank observations](https://www.researchgate.net/publication/226085495_Amphipods_and_isopods_in_the_rocky_intertidal_Dispersal_and_movements_during_high_tide) include faster short swims in another species. Sensitivities cover passive, common speed, 1/0.2 and 7/1 cm/s, 5 cm/s descent, 25% encounter efficiency and threefold target intensity.

## Transfer

Keep the 395 covariates and log(1 + ordinary area A). Resistance adds log(1 + AH) − log(1 + AG). Integrated recapture replaces H with H + (G − H)p. Split adds recovery gain with its own coefficient. Prob adds p separately to resistance. Fit 36 scenarios independently then average predictions. Reproduce raw and resistance errors to 1e−7 for each held-out region. Score sites equally within region and regions equally. Rates in the figure average species and transects, independent of detection. Mean p is not weighted by the chance of detachment. The rescue proportion averages (1 − R)p within each scenario before aggregation.

| Region | Mean nominal spacing (cm) | Passive p (%) | Active p (%) | Added retention (percentage points) |
|---|---:|---:|---:|---:|
| BB | 7.72 | 15.16 | 17.05 | 0.0690 |
| OR | 15.57 | 4.46 | 4.84 | 0.0361 |
| SD | 7.07 | 4.75 | 6.88 | 0.00034 |
| WA | 21.94 | 1.71 | 2.08 | 0.00131 |

Occurrence / share error reductions vs raw are 2.828 / 0.350% for resistance, 2.997 / 0.362% for passive and 3.015 / 0.368% for swimming. Compared with resistance alone, swimming improves 10/19 and 6/18 sites. Removing OR from the score without refitting changes the incremental occurrence gain from +0.193% to −0.022%. WA errors rise for all six named taxa. Genus-only records remain unresolved. The separate gain model yields −0.086 / −5.182% vs raw. Adding p independently yields +0.073 / +2.752% but −6.001 / −2.714% in WA. No consistent joint transfer gain from recapture is evident.

## Guild and release controls

Enumerate all 15 choices of two faster swimmers and release at reversal or peak speed. At reversal the measured categories rank 5th (occurrence) and 4th (share) in the integrated model. At peak speed both rank 4th. Peak release gives +2.938 / +0.361% relative to raw and +1.040 / −1.523% in WA. In the split model, actual labels rank first for share in both phases, yet errors exceed raw by over 5%. Ranks do not establish calibrated speeds or a general benefit. All six reversal comparisons match 397 mean squared errors within 1e−7. These related scenarios and four regional folds do not constitute independent replication.
