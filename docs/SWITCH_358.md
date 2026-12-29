# 358 · Is there an environmental switch in amphipod dominance?

No supported crossover. The ZEN site pattern is consistent with a declining relative advantage in dense eelgrass. Refuge provision, tissue availability, ingestion and construction were not experimentally manipulated here.

## Evidence audit

See [evidence](../data/358/evidence.csv) and [positive records](../results/screen358.csv). Literature names are retained, with no duplicate Peramphithoe/Sunamphitoe entries. Blank counts mean no matched species column. Counts refer to sites in ZEN, pooled paired transects in NEP, and events in MarineGEO and AxIOM before outcome filtering.

We screened named amphipods for observed macroalgal feeding plus incorporation of tissue into a shelter. Search terms included kelp curlers, tube construction, algal fragments, feeding, nests, rolled blades, algal domiciles and individual taxon names. This is a targeted review. Cerda et al. 2010 [Table 1](https://doi.org/10.1086/BBLv218n3p248) distinguishes rolling one blade, joining several, making portable valves and boring stipes. Food use was checked separately where feeding was unclear. Plant debris, substrate alone, occurrence on seaweed or genus membership were insufficient. Direct includes six accounts with both behaviors including one portable domicile and historical identifications. Two compiled cases combine evidence from different reports. A. longimana is a ninth, mixed-material candidate with records involving eelgrass and detritus as well as algae. All others are retained for screening only. None of these sources implies local animals invariably use the measured algae.

Only A. lacertosa enters the eight-species screen in matched field comparisons. Adding A. longimana extends ZEN from 13 to 20 sites (7 new including 5 W Atlantic). They do not co-occur in these data. Two Mexican Pacific records of nominal A. longimana were retained as published and separately excluded for geographic identification uncertainty. MarineGEO and AxIOM lack sufficient matched information, as described in [357](DUAL_357.md). There is no new independent survey replication. Counts of taxa in the literature do not measure the number of independent trait replicates.

## Model

Run analysis/358_switch.py with the environment in eelgrass358.yml. Survey inputs follow [356](DENSITY_356.md) and [357](DUAL_357.md). NEP includes paired quadrats collapsed to transects. All site means use the same co-detection units for the response and environment. Response is the log2 ratio of focal abundance per detected species to reference abundance per detected species. Sites where either category is absent cannot estimate this conditional quantity. Species turnover within the free-living reference is possible. No zeros were replaced with pseudocounts.

The density slope is a contrast in relative abundance per doubling of shoots per area. Fit centered log2 density, standardized log1p macroalgal amount and their product. Interactions with other moderators instead include additive log1p macroalgae. Temperature and tethered prey removal use standardized values without logging. ZEN blade measure is length, NEP blade measure is area. Between-site comparisons have coast or region intercepts. Within-site comparisons have site × year × tidal stratum intercepts. Local-product sensitivity separates the product of within-block deviations from interactions with the block means. Omit singleton or invariant-density blocks. Do not fit with fewer than 3 residual degrees of freedom or 6 sites.

Site-clustered sandwich SEs use G/(G−1) × (N−1)/(N−P−blocks), t reference with the smaller of G−1 and residual df. Small-sample uncertainty remains. This differs from the restricted permutations of 357. Holm correction covers 10 interaction screens (4 ZEN inclusive and 3 NEP at each scale). Other analyses are exploratory. Crossings are algebraic zeros of fitted slopes within observed marginal support. Their uncertainty can be unbounded when the interaction interval includes zero.

## Comparison

|Panel|Density slopes at quartiles of algae|Interaction [95% CI]|Nominal p|
|---|---|---|---|
|ZEN inclusive, 20|−2.00 / −2.30|−0.171 [−1.129, 0.788]|.708|
|ZEN strict, 13|−1.68 / −2.31|−0.307 [−1.586, 0.971]|.595|
|NEP 24 meadows|−0.02 / +0.67|+0.503 [−0.116, 1.122]|.104|
|NEP 106 transects, 20 meadows|−0.54 / −0.63|−0.047 [−0.413, 0.318]|.789|

ZEN mean slope −2.154. With coast × focal species intercepts it was −2.420, and −2.083 after additionally dropping MX. Restricting references to macroalgal consumers gave −3.010 in 11 sites. Only seven ZEN sites supported co-detection with other algae-eating builders, insufficient for the model. The independent effect of material use remains unresolved.

The NEP site crossing at 2.69 g mean wet mass per quadrat has 7 sites below and 17 above, five shared regions. Adding blade area moves it to 40.31 g with only two sites above. Both models have interaction intervals spanning zero. ZEN values are g per square metre, not commensurate with these wet masses.

Epiphytes per blade area showed opposite exploratory interaction signs between and within meadows (−0.730 and +0.857, Holm .205 and .173). Signs persisted upon omitting each region. The within-block product alone was +0.171 [−3.654, 3.996]. None of the ten screens passes Holm .05. No management threshold follows.
