# Chesapeake-region transfer for Ampithoe valida

## Scope

We tested a single species using 178 Pacific transects and the independent [Chesapeake and Virginia coastal lagoons survey](https://doi.org/10.5281/zenodo.4287639). This is a transfer of predictions conditional on assumed blade geometry. It does not establish measured individual leaf area in the Atlantic. The tests were exploratory and were not preregistered.

* Normalize embedded whitespace in sample IDs, preserving location, date and replicate. This recovers PC-12. Keep the three date conflicts out. From 255 fauna IDs, 252 matched and 250 had positive dry mass. Sum the eight sieve counts. Within a sampled faunal list, an unlisted A. valida is treated as undetected. Counts reflect sampling and identification. The broad share uses the recorded amphipod pool. A second share restricts this denominator to taxa with a builder classification in the v356 table, making it closer to the Pacific definition. Do not combine geographically distinct species pools. 
* Use the last 140 valid hourly pairs in the seven days before midnight on the reported date, interpreted as UTC. The [NDBC historical archive](https://www.ndbc.noaa.gov/data/historical/stdmet/) supplied buoy heights and dominant periods. Locations on the outer coast used 44099, the rest used the nearest eligible bay station (44072 or 44058 in practice). Distances were approximately 7.4–86.5 km. These are regional proxies. Field velocity, tidal phase and local shelter were unavailable.
* Use three Virginia meadow settings from [Hansen and Reidenbach, Table 1](https://reidenbach.evsc.virginia.edu/files/reidenbach/files/hansen_and_reidenbach_2012.pdf). Upper blade length (mean of top 10%, cm), width (mm), shoots per square metre were (33, 2.9, 560), (51, 4.1, 390) and (34, 2.6, 150). Apply each to every site. Area is length times width. In a sensitivity run multiply area by bag dry mass divided by its Atlantic median, keeping geometry in the load calculation fixed. This adjustment represents variation in sample biomass. It does not estimate individual leaf area.
* Reuse M5 blade mechanics with median material properties, a 12.5 mm body and 36 grip and support assumptions. Use the Pacific wave scaling and shoot attenuation, omitting the unavailable wet macroalgal mass term in Atlantic forcing. Four speed bins represent 70, 56, 12 and 2 hours. All 240 runs returned solutions without contact or a cycle drift flag. The full source panel uses its original attenuation. 
* Fit a single-species ridge logistic model (penalty 5, fractional response for share) with training-set scaling and clipping. Compare Pacific training mean, log(1 + area), log(1 + effective area), and log(1 + area) plus the holding adjustment. No Atlantic outcome was used to fit coefficients. Average the 36 predictions. Compute mean squared loss within site and then average over sites. These reduced models differ from the six-species environmental models of [v605](TRANSFER_607.md). A fixed geometry gives a constant ordinary prediction. Relative loss reductions can therefore reflect a change of mean alone.

## Findings

The focal species occurred in 23 bags at six of 20 locations. Of 116 animals, 73 were at Dameron Marsh and 33 at Horn Harbor. Broad and classified denominators summed to 14,272 and 14,150 animals respectively, with 249 nonempty samples. We averaged predictions across all three geometries before scoring. Percentages give relative error reductions versus ordinary area. Intervals are 5,000 site bootstrap draws conditional on the fitted models, with sites sharing buoys.

| Area assumption | Response | Substitute effective area | Add holding adjustment [95% interval] | Pacific mean |
|---|---|---:|---:|---:|
| Fixed | Occurrence | −0.41% | −0.38% [−0.96, 0.60] | +0.10% |
| Fixed | Classified share | −0.48% | +0.76% [−0.97, 3.24] | +2.01% |
| Mass scaled | Occurrence | −0.54% | −0.38% [−1.01, 0.66] | +0.15% |
| Mass scaled | Classified share | −0.87% | +0.84% [−0.89, 3.34] | +2.01% |

For fixed area, adding holding changed share accuracy by +1.08%, +3.69% and −2.70% across the three settings. Even the second setting yielded a negative site rank correlation (−0.294). Under the ensemble, rank correlations were −0.273 for occurrence and −0.280 for share. Among 4,999 random permutations of fixed-geometry ensemble predictions across sites the lower-tail probabilities including the observed assignment were 0.845 and 0.572. This is a descriptive spatial alignment check given shared forcing. Omitting the two most abundant locations gave −0.08% and +1.35% for adding holding. The broad denominator gave +0.76% for share on all sites.

We found no reliable Atlantic transfer benefit under these assumptions. This result cannot distinguish missing local hydrodynamics, habitat geometry, survey effort and real ecological differences. The reduced model and the response unit differ from the Pacific six-taxon regional test. Compare against direct blade and within-canopy measurements in a new survey before inferring a geographic change of mechanism.

[Run summaries](../results/chesapeake611.json). Run 609 repeats the station audit with Python 3.12 and supplies the wave files used in 610. Run 610 also logs a fresh station inventory. Run 611 checks the denominator and location sensitivity. In test rows the first loss-reduction vector uses all sites, the second omits the two focal locations, and entries are Pacific mean, ordinary area, replacement and addition. Geometry 3 denotes the prediction average.

[Run 608](https://github.com/zuizui0223/Tampa/actions/runs/53074424127) · [Run 609](https://github.com/zuizui0223/Tampa/actions/runs/53074590886) · [Run 610](https://github.com/zuizui0223/Tampa/actions/runs/53074723960) · [Run 611](https://github.com/zuizui0223/Tampa/actions/runs/53074882868)
