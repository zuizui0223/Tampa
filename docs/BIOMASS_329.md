# 329 | Does lower shoot density offset longer eelgrass leaves?

[Analysis](../analysis/329_biomass.py) · [Estimates](../results/biomass329.json) · [Reproduction](https://github.com/zuizui0223/Tampa/actions/runs/49946776340)

![Biomass and density contrasts in 25 meadow pairs](../results/biomass329.svg)

## Biomass

The [2014 ZEN survey](https://www.bco-dmo.org/dataset/712069) includes 25 regional pairs. Use dry aboveground Zostera marina mass per square metre, shoot density, mean longest leaf length and sheath width. Compare log2 differences within pairs. The archived pair arrays are log2 values in subsite order. Orient ratios toward longer leaves for descriptive comparisons.

In 13 pairs with longer leaves and fewer shoots, the geometric mean mass ratio was 1.31 (pair bootstrap 95% interval 1.01–1.69). Only two were within a descriptive factor of 1.25 of equality. Among the seven such pairs within 25 km, the ratio was 1.21 (0.90–1.59). Among 12 pairs with both longer leaves and greater density it was 1.74 (1.43–2.10). The groups differ in leaf length contrasts, so the ratio comparison cannot quantify causal compensation.

Fit no-intercept regressions of paired log differences, equivalent to regional fixed effects. The length and density slopes were 0.93 and 0.32. A product-only model constrains both slopes to be equal. Releasing that constraint reduced held-out regional RMSE by 17.3% (11.3–24.2% under single-region deletions). Adding log sheath width to the product instead reduced error by 23.8%. With width included, the length minus density coefficient was 0.23 (−0.36 to 0.93). The estimated difference before including width was 0.61 (0.31–0.92). Width was an exploratory follow-up. These observations cannot identify a causal allocation mechanism.

Distance matters for interpretation. Within 25 km, the separate-slopes gain was 2.6%, and adding width to the product increased error by 1.0%. Different sample composition and predictor ranges could account for this change. The analysis does not demonstrate a biological threshold.

## Animals

For ZEN, compare a log biomass difference model to one adding separate log leaf length and log density terms. Abundance uses log2(1 + animals per gram of dry macrophyte). Richness is the mean observed taxon count per plot. These outcomes depend on sampling and taxonomic resolution. Leave-one-region-out gains were 2.9% for epifaunal abundance, 3.3% for richness, 2.0% for mesograzer abundance and −10.8% for mesograzer richness. In the 17 nearby pairs, the first two became −32.6% and −6.5%. No consistent incremental gain. Small crustaceans were not isolated from other epifauna.

The separate [BiteMap survey](https://doi.org/10.5061/dryad.8cz8w9gnm) has no matched ZEN biomass. Pair same-site same-day seine records, pool by hauled distance and contrast log(1 + fish per 20 distance units) in grass versus bare. Match unique bed classes by field label and normalized site name. Average days within site then sites within field label. Height and density classes improved prediction over the training mean by 3.5% across 12 field labels (15 sites, 44 pairs), but increased error by 17.9% when holding out countries. Catch reflects gear efficiency as well as abundance.

Run python analysis/329_biomass.py from the repository root. Three raw files are checked by SHA256. Main coefficient intervals use 9,999 resamples of regions, dropping singular fits. Estimates are exploratory, without multiple-testing adjustment. Run python analysis/plot329.py with matplotlib to regenerate the figure from the archived JSON.
