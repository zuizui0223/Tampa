# Size structure within Chesapeake-region amphipods

We asked whether stronger waves reduce the fraction of large animals within species and whether more eelgrass mitigates that association. This is an exploratory analysis of the [Chesapeake survey](https://doi.org/10.5281/zenodo.4287639), linked to [regional wave histories](CHESAPEAKE_611.md). Data and scripts remain in the research archive.

## Units and comparisons

We used all eight sieve fractions, 0.5 to 5.6 mm. Mesh retention reflects body shape as well as size. It cannot separate adults from juveniles. We selected taxa with a builder code and at least 50 individuals before size screening. We excluded two incomplete size rows and one sample with negative epiphyte mass. Seven species contributed 14,065 individuals in 248 occupied bags across 20 locations. The denominator is conspecific individuals in a bag. A bag with no focal animals has no size fraction.

The main contrast uses the percentage retained on sieves of 1.4 mm or larger. We also used 1 and 2 mm, species-specific upper classes, and the mean percentile of each bag under its species' pooled eight-class distribution, assigning ties their midpoint. The percentile analysis uses the same reference distribution throughout. The eight classes were never counted as independent replicates.

Mean significant wave height comes from the last 140 available hours in the week before collection. Three buoys, 7–86 km from survey locations, yielded 12 buoy-date groups. We scaled wave height by 0.2 m around 0.4 m. The linear models give percentage-point differences. We weighted species equally and bags within each species by the square root of conspecific count. Jackknife intervals delete one buoy-date group at a time with a t multiplier. Overlapping observation windows may still share information.

The between-location model includes species intercepts, sampling day, wave height, within- and between-location log2 dry eelgrass mass and their two wave interactions, and within- and between-location log2 epiphyte mass with a 0.001 g offset. The local model absorbs each species × location intercept, including fixed site differences in salinity and exposure. It estimates the change in the eelgrass slope with wave height and includes wave × epiphytes and date × eelgrass. The simpler local comparison omits the latter two terms. All biomass associations are conditional on the species occurring in the sample.

## Results

At average grass mass, the estimated wave effect was −3.46 points per 0.2 m [−29.55, 22.63]. Within a location the estimated grass effect at 0.4 m was +2.46 points per doubling [−3.03, 7.94]. Its change per 0.2 m was +0.57 [−6.98, 8.13]. For the species-relative percentile the corresponding interaction was +0.62 [−3.60, 4.84]. Excluding caprellids gave −0.74 points for the 1.4 mm interaction. Restricting to the five common species gave +0.50. Peak and recent height and a speed proxy did not resolve a consistent direction.

The species-by-location model with joint interactions for tube building, animal food use and macroalgal food use gave differences in the buffering slope of +0.52 [−8.60, 9.65], +2.60 [−1.18, 6.38] and +1.50 [−10.14, 13.13], respectively. These binary [trait records](../results/amphipods356.csv) describe capacity. They do not measure feeding in each bag. The seven species are the relevant replication for trait generalization. Macroalgal use is confounded with membership in the caprellids and direct seagrass feeding coincides with construction in these seven species.

## Salinity and counts

The salinity table included conflicting sample years. Run 616 uses the verified fauna collection date for each location, takes observations in the preceding 30 days, averages depth readings by day and then days within location. The resulting 17 locations have 10 buoy-date groups, 204 bags and 13,180 animals. With salinity adjustment the wave slope was +3.60 [−35.00, 42.21]. The local interaction allowing salinity to modify the grass slope was −4.68 [−25.58, 16.22]. The three omitted outer sites account for part of the exposure range, so changes in coefficients cannot be attributed solely to salinity.

On the log2(count + 1) scale, epiphyte mass doubling at reference wave height was associated with +0.10 [0.03, 0.17] for large and +0.13 [0.06, 0.21] for small individuals. The difference was −0.03 [−0.08, 0.01]. These size counts use equal weight per bag within species, conditional on occurrence. Increased epiphyte mass may reflect resources, structure or both.

## An exploratory contrast among tube builders

![Paired comparison](size617.svg)

Among 17 locations hosting both species, the local slopes for C. compta and A. longimana at 0.4 m were +8.17 and −10.03 points, respectively. Their difference was +18.20 [0.93, 35.47]. Using only bags containing both species gave +19.58 [1.61, 37.55]. At 1 and 2 mm the latter contrast was +10.22 and +9.65 with intervals spanning zero. The eight-bin rank contrast was +8.89 [−3.40, 21.18]. The paired wave interaction difference was −15.04 [−52.59, 22.52]. Selection after examining species, small numbers of exposure groups and conditioning on co-occurrence limit these comparisons.

Across each species' occupied bags the simpler size-count model estimated grass slopes of +0.16 for large and +0.39 for small A. longimana, compared with +0.32 and +0.01 for C. compta. The point estimates suggest a stronger contribution of small A. longimana in heavier eelgrass samples. Seasonal recruitment, growth, retention and sampling cannot be separated with one visit. No direct detachment or tube use was measured.

## Reproduction

[Selected logs](../results/size617.json). Use run 612 for inputs, 615 for the 20-location comparisons, 616 for the corrected salinity and count analysis, and 617 for paired comparisons. Runs 613–614 are interim audits superseded by these runs. In fit rows each vector gives slope, lower and upper interval, minimum and maximum deletion estimate. FE vectors are local grass, local epiphytes and wave × local grass. Main and nosal rows start with wave, local grass, wave × local grass, between grass and wave × between grass. Contrast rows give C. compta, A. longimana, then differences for grass, epiphytes and interaction.

[Run 612](https://github.com/zuizui0223/Tampa/actions/runs/53075560692) · [Run 615](https://github.com/zuizui0223/Tampa/actions/runs/53075826473) · [Run 616](https://github.com/zuizui0223/Tampa/actions/runs/53075928732) · [Run 617](https://github.com/zuizui0223/Tampa/actions/runs/53075964700)
