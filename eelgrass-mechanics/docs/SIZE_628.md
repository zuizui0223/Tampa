# Where in each species' size distribution does eelgrass matter?

[Chesapeake data](https://doi.org/10.5281/zenodo.4287639) · [Preceding counts](SIZE_625.md)

Seven species contributed 14,065 animals in 859 occupied species-by-sample records from 20 locations and 12 buoy-date groups. The five taxa with support in the previous small-size analysis contributed 13,921 animals. A. valida and P. tenuis enter the seven-species additive sensitivity. The inference concerns proportions conditional on presence.

For each species, order eight retention classes by mesh opening. Allocate each class to quartiles in proportion to overlap of its cumulative frequency interval with the quartile. This handles ties fractionally without resolving individual sizes. A whole-class check assigns each class by its midpoint rank. These ranks describe sampled individuals, without an age or maturity calibration. The common mesh contrast is the share on 0.71 and 1 mm sieves.

Regress within-location size composition on log2 eelgrass mass, log2 epiphytes (0.001 offset), both interactions with wave height and date × eelgrass, with location intercepts. Weight by square root of total count and average species slopes equally. All differences are percentage points per doubling of grass at 0.4 m and centered date. For 95% t jackknife intervals delete each buoy-date across species together, rebuilding ranks. Exploratory intervals are unadjusted for screening.

| Species | Rank span of 0.71–1 mm (%) | Common mesh slope | Middle 50% slope |
|---|---:|---:|---:|
| Ampithoe longimana | 18.4–59.6 | 8.76 | 5.26 |
| Caprella penantis | 3.3–17.1 | −4.34 | 1.32 |
| Cymadusa compta | 5.7–31.6 | −1.56 | 3.08 |
| Elasmopus levis | 17.6–77.3 | 5.86 | 5.27 |
| Gammarus mucronatus | 8.4–34.6 | −0.74 | 0.45 |
| Mean | | 1.59 [−2.12, 5.31] | 3.08 [0.40, 5.75] |

Quartile slopes averaged −3.97, +1.36, +1.71 and +0.90 pp in order. Both central quartiles increased on average, while the smallest quartile had a negative point estimate in all five species. The upper quartile differed in direction. The paired middle-minus-common difference was +1.48 [−3.21, 6.17]. The wave interaction for the middle was −3.46 [−12.90, 5.98] per 0.2 m. The central estimate was +3.50 [0.17, 6.82] with equal sample weights, +2.81 [−0.33, 5.94] with salinity modification on available sites, +2.21 [−1.52, 5.95] with whole-class assignment and +1.71 [−1.01, 4.43] without interactions. The seven-species additive estimate was +3.85 [−6.46, 14.16].

## Cross-checks

Run 628 adds 0.01 per sieve when constructing reference distributions. Defining quartiles exclusively from other locations gave +2.94 [0.01, 5.87], positive in all five species. With the pooled reference the mean ranged from +2.57 to +3.62 when dropping locations and +2.53 to +3.73 when dropping species. Intervals crossed zero after omitting A. longimana or E. levis.

Run 627 compares the whole slope profile via mean pairwise cosine similarity. Common cuts based on the species-balanced pooled distribution give the same number of groups as species-specific cuts. For four groups, similarity rose from 0.139 to 0.313 (difference 0.174 [−0.272, 0.619]). For eight it rose from 0.198 to 0.306. Seven species in the additive four-group comparison gave 0.459 and 0.697. The scale advantage is unresolved. Similarity intervals are unbounded t approximations.

The recurring feature is enrichment near the middle of sampled size distributions. The largest fraction rises for some taxa and falls for others. An increase in the count of small animals can coincide with a lower fraction at the bottom. One sampling date per location cannot separate growth, immigration and selective loss. No observation establishes a common body length, developmental stage or mechanical threshold.

[626](https://github.com/zuizui0223/Tampa/actions/runs/53234813658) · [627](https://github.com/zuizui0223/Tampa/actions/runs/53234872961) · [628](https://github.com/zuizui0223/Tampa/actions/runs/53234913663) · [Logs](../results/size628.json). Source artifact survey617 is required to rerun. Detailed CSVs accompany runs.
