# Size composition of two co-occurring tube builders

This exploratory follow-up uses the independent [Chesapeake-region survey](https://doi.org/10.5281/zenodo.4287639). The species were chosen after the seven-species screen. These are additional contrasts of the same sample, not independent replications.

## Which sizes account for the contrast?

Across 73 bags in 11 locations, 874 Cymadusa compta and 759 Ampithoe longimana were counted. At 0.4 m reference wave height, doubling dry eelgrass biomass was associated with a 19.58 percentage point difference in the change in the fraction retained on meshes of at least 1.4 mm (C minus A, 95% delete-event interval 1.61 to 37.55). Leaving out each location gave 16.49 to 25.17 points. The equivalent contrast with equal bag weights was 21.72 [0.89, 42.55]. With a salinity interaction and the available subset it was 18.04 [−20.33, 56.41]. With no slope interactions the contrast was 10.23 [−11.12, 31.57]. The mean eight-bin within-species percentile contrast was 8.90 [−3.40, 21.18].

| Sieve (mm) | C count | A count | C slope (pp) | A slope (pp) |
|---|---:|---:|---:|---:|
| 0.5 | 49 | 140 | -1.26 | -2.701 |
| 0.71 | 88 | 158 | -5.521 | 6.136 |
| 1 | 144 | 161 | 0.883 | 10.245 |
| 1.4 | 293 | 174 | -0.461 | -10.387 |
| 2 | 213 | 101 | 2.765 | -2.778 |
| 2.8 | 77 | 24 | 1.672 | -0.499 |
| 4 | 10 | 1 | 1.923 | -0.016 |
| 5.6 | 0 | 0 | 0 | 0 |

For A the increase was concentrated on the 0.71 and 1 mm sieves. The lowest fraction declined. For C the 0.71 mm fraction declined and larger fractions tended to increase. These fractions sum to one within a bag and should be interpreted together. A proportion can change without a decline in the absolute count of large animals.

![Eight sieve slopes](size618.svg)

## Counts beyond the co-occurrence subset

Run 620 uses 208 bags with amphipod records in 17 locations occupied by both species at the location scale. It treats unlisted focal species as nondetections. HC-6 was excluded for both taxa because one C record was incomplete. There were 928 C and 894 A individuals. Results for 144 bags with either species and 73 with both are sensitivity contrasts.

Regressions use location intercepts, log2 eelgrass and epiphyte masses (0.001 g epiphyte offset), wave × biomass terms and date × eelgrass. Slopes are evaluated at 0.4 m and the centered date. Run 618 label 617 uses square-root count weights. Full count slopes below give bags equal weight. The response is log2(1 + count). Intervals delete buoy-date groups (10 for 208 bags, 8 for 73). Windows can overlap. All contrasts are exploratory.

| Retention class | A slope | C slope | A minus C (95% interval) |
|---|---:|---:|---:|
| 0.5 mm | 0.125 | −0.024 | 0.149 [−0.034, 0.332] |
| 0.71 and 1 mm | 0.378 | 0.075 | 0.303 [0.118, 0.488] |
| Below 1.4 mm | 0.376 | −0.013 | 0.388 [0.180, 0.596] |
| At least 1.4 mm | 0.273 | 0.250 | 0.024 [−0.208, 0.255] |

The A minus C small-count slope was also positive with either species (0.469 [0.140, 0.798]) or both (0.549 [0.152, 0.946]). This pattern supports a difference in small-animal association with eelgrass. It gives little evidence for uniquely strong large-animal accumulation in C. In A, detection of the 0.71–1 mm group increased by 12.05 percentage points [4.85, 19.26] across the 208 bags. The detection contrast between species remained uncertain. Counts per bag are not densities per unit of leaf surface.

## Independent experimental context

[Cruz-Rivera and Hay 2003, Figs 8 and 10](https://repository.gatech.edu/server/api/core/bitstreams/8961a65d-0e86-4efb-a5f5-0dbcdf667983/content) experimentally varied food quality and chemical defense. A compensated more effectively for poor food. C females had lower growth, size at ovulation, egg number and clutch volume under low food quality. Only 2–6 surviving C females contributed per treatment. [Diet mixing experiment](https://pubmed.ncbi.nlm.nih.gov/28308730/) also found that food identity mattered for C. The other Ampithoe species in that experiment cannot substitute for A. longimana.

Food quality could change the time spent in a sieve class, as could recruitment, movement, or size-dependent survival. The survey did not measure those rates, ovigerous state or onset of tube building. Do not map these bins to maturity or infer physical detachment. A useful discriminating experiment would manipulate eelgrass structure independently of diet quality and track marked cohorts through molts.

[Run 618](https://github.com/zuizui0223/Tampa/actions/runs/53076476459) · [Run 620](https://github.com/zuizui0223/Tampa/actions/runs/53076677959) · [Results](../results/size620.json). Archived arrays are C, A and C minus A in that order. Columns are estimate and limits, followed in 618 by leave-location extrema. Run 619 stopped on a sample consistency assertion and was superseded by 620.
