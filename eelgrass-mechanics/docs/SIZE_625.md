# Where in the size distribution do the two species diverge?

[Chesapeake survey](https://doi.org/10.5281/zenodo.4287639) · [Sample selection and preceding screen](SIZE_620.md). This is an exploratory extension of the same observations. Sieve openings are in mm. The smallest retained class does not identify recruits.

## Paired counts

Across 208 bags, 17 locations and 10 buoy-date groups, counts in ascending sieve order were 166, 184, 185, 212, 114, 32, 1, 0 for Ampithoe longimana (A) and 53, 89, 151, 313, 224, 87, 11, 0 for Cymadusa compta (C). Unlisted focal taxa are treated as nondetections. Coefficients express the change in log2(1 + count) per doubling of eelgrass dry mass within location. Models include local epiphyte mass, wave interactions with both resources and date × grass. Values are evaluated at 0.4 m and the reference date from run 617. Brackets are 95% delete-buoy-date jackknife intervals. Wave height varied across locations (0.233–0.871 m). Each location was sampled on one date.

| Count contrast | A | C | Paired A − C |
|---|---:|---:|---:|
| 0.5 | 0.125 | −0.024 | 0.149 [−0.034, 0.332] |
| 0.71 and 1 combined | 0.378 | 0.075 | 0.303 [0.118, 0.488] |
| ≥1.4 | 0.273 | 0.250 | 0.024 [−0.208, 0.256] |
| Combined minus 0.5 | 0.253 [0.014, 0.492] | 0.099 [0.022, 0.176] | 0.154 [−0.106, 0.415] |
| Combined minus ≥1.4 | 0.104 | −0.175 | 0.279 [−0.029, 0.587] |

The 0.71–1 mm interspecific difference remained positive after deleting each location (0.231–0.340). The A minimum count also increased [0.027, 0.223]. Averaging the two middle counts before transformation reduced the A middle-minus-minimum slope to 0.154 [−0.034, 0.343]. Thus a unique threshold in A is uncertain. The A middle-minus-minimum contrast weakened by an estimated 0.220 per 0.2 m higher waves [−0.565, 0.126 for the signed change]. Its interaction with within-location log2 epiphyte mass was 0.011 [−0.105, 0.127]. Including a salinity interaction in 164 bags at 20 salinity units gave 0.110 [−1.516, 1.735]. Uncertainty is substantial. The paired middle-minus-large contrast was 0.177 [0.009, 0.345] without interactions and 0.394 [0.011, 0.777] for 144 bags with either species in the full model.

## Detection and counts

For each size class, let r be the mean log2(1 + count) among positive records pooled across both species. Split each response into r × detection and the remaining deviation. Refitting both parts decomposes the slope exactly. For the 0.71–1 mm A minus C slope, 0.198 [−0.089, 0.485] comes from detection and 0.105 [−0.126, 0.336] from deviations around r = 1.984. Neither component is resolved separately. The allocation depends on the shared reference. Detection in a bag is not a measure of immigration.

## Species screen

Run 624 returned to all bags where each species was recorded. The response is the percentage on the 0.71 and 1 mm sieves. Regression weights are the square root of the denominator count. The second column conditions on at least one animal below 1.4 mm and uses only those animals as denominator.

| Species | All sizes, pp per doubling | Below 1.4 mm only, pp per doubling |
|---|---:|---:|
| A. longimana | 8.76 [−2.19, 19.70] | 6.79 [−10.59, 24.17] |
| C. compta | −1.56 [−6.20, 3.08] | 7.58 [−21.23, 36.39] |
| E. levis | 5.86 [3.26, 8.47] | 4.56 [−3.16, 12.28] |
| C. penantis | −4.34 [−13.65, 4.96] | −0.62 [−8.18, 6.94] |
| G. mucronatus | −0.74 [−7.58, 6.09] | 4.67 [−4.92, 14.26] |
| P. tenuis | −22.17 [−134.72, 90.38] | Insufficient support |

A. valida lacked support for the interaction model across deletions. For E. levis (191 bags, 1,717 animals), equal bag weights gave 7.72 [2.15, 13.28], and omitting all interactions gave 4.46 [−5.25, 14.18]. These are post-screen estimates without multiplicity correction. The same sieve size need not represent the same life stage across species.

## Which fractions change together?

In E. levis, a non-builder in the project database, middle enrichment coincided with nearly equal decreases in the minimum (−2.96 [−9.35, 3.43]) and larger (−2.91 [−7.70, 1.89]) fractions. Independently dropping each location gave +4.74 to +7.19 for the middle. The two decreases are individually uncertain and proportions sum to 100%. No loss of absolute abundance can be inferred.

Run 625 averaged species slopes equally across the five taxa with full small-class estimates. Shared buoy-date groups were deleted jointly. All five middle-share interactions with wave height were negative, averaging −1.79 pp per 0.2 m [−10.51, 6.94]. The four excluding E. levis averaged −1.69 [−13.01, 9.63]. The five-species estimate changed to +1.17 [−14.30, 16.63] with salinity adjustment on available sites. At 0.3 and 0.7 m the E. levis middle slopes were +6.96 [2.62, 11.30] and +2.58 [−2.24, 7.40]. Differences in precision do not establish wave modification.

The ecological signal is species-specific size structure within vegetation. The observations cannot identify transitions through molts, arrival, selective retention or predation. A repeated cohort comparison should measure how many individuals enter each sieve class and how long they remain there.

[623](https://github.com/zuizui0223/Tampa/actions/runs/53156618145) · [624](https://github.com/zuizui0223/Tampa/actions/runs/53156728881) · [625](https://github.com/zuizui0223/Tampa/actions/runs/53156831991) · [Summary logs](../results/size625.json). Arrays in 623 are A, C and A minus C. Arrays in 625 are minimum, middle and larger fractions. Entries are estimate and limits, then leave-location extremes where available.
