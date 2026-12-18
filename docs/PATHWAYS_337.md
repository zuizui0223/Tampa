# 337 | Why are small amphipods more numerous on some transects within Alaska meadows?

[Script](../analysis/337_pathways.py) · [Results](../results/pathways337.json) · [CI](https://github.com/zuizui0223/Tampa/actions/runs/50247818738) · [Source and size definitions](SIEVE_335.md)

## Scope and comparison

Remove the isopod co-occurrence screen in 336. Across 143 quadrats on 72 transects from six Alaska meadows in 2019 and 2021, 883 of 1,931 amphipods were in the smaller group. The category is calculated as total minus large in the source. The collection mesh and sieve cutoffs discussed in 335 limit comparisons across site-years. Size alone cannot identify age.

Demean within meadow × year × tidal band. Give each transect equal weight. S is log2(mean blade area × shoot density), G is log2(1000 / sqrt(shoots per square metre) minus blade width in mm). All S slopes below condition on G. Resample whole meadows 9,999 times for descriptive percentile intervals. With only six clusters, the intervals are approximate. This is a follow-up to a selected regional signal.

* The slope for log2((small + 0.5)/quadrats) was 1.51 [0.64, 3.02] across 72 transects. It was 1.56 in 2019 and 1.48 in 2021. Large counts gave 0.74 [−0.06, 1.67]. Per gram of combined macrophyte wet mass the corrected small-count slope was 0.82 [0.21, 1.88]. The unadjusted S-only count slope was 0.49 [−0.40, 1.80].
* On 68 transects with amphipods and within-band replication, the fraction small rose by 20.45 percentage points [7.05, 38.69] per doubling of S. Deleting each meadow in turn gave 15.44–26.77 points. In 2019 the estimate was 29.32 points and in 2021 it was 9.38, with the latter interval crossing zero. The other four transects include three empty samples and one without a within-band comparator.

## Four hypotheses

1. **Food.** Adding log epiphyte dry mass per blade area changes the S slope for small counts from 1.513 to 1.510. The epiphyte slope was 0.196 [−0.056, 0.506]. Leave-one-meadow-out RMSE for within-band contrasts goes from 1.145 to 1.149. Mean epiphyte dry mass alone gives RMSE 1.144. Standing stock could reflect prior grazing, and food quality was not measured.
2. **Structure and refuge.** Separating log blade area from log density gives a small-fraction change of +19 points per doubling of blade area versus +2 for density. Adding canopy length, seagrass cover and density variability jointly reduces the count slope to 0.79, but prediction error rises to 1.266. Shared geometric information limits attribution. No linked predation or refuge-use measures establish concealment.
3. **Recruitment.** Small animals occurred on 64/72 transects. Among those 64, the uncorrected log count per quadrat slope was 1.72 [0.64, 3.60]. The association extends to abundance where present. Counts were 427 small and 369 large in 2019 versus 456 small and 679 large in 2021. Two summer surveys and no age labels cannot resolve settlement, growth, mortality or movement.
4. **Turnover.** The share of Aoroides sp. increases with S. Four dominant taxon shares included jointly leave a small-fraction slope of about +25 points. Use the allocation bounds below to avoid treating those same-sample covariates as independent evidence.

## What can turnover alone contribute?

Fourteen taxonomic labels exactly reconcile to the source amphipod totals in all 143 quadrats. They include genus-level identifications. The table lacks a full taxon-by-size cross-tabulation. For each possible allocation of observed small animals to taxa in each retained quadrat, calculate each taxon's pooled small fraction in a reference group. Multiply observed transect taxon shares by those fixed fractions and sum. This yields the predicted small fraction from composition. Regress using the identical S and G model.

The slope is linear in the unknown small counts. Within a reference group each taxon has weight equal to its transect shares projected onto the S coefficient, divided by its total abundance. Assign each quadrat's small count to taxa in decreasing or increasing order of weight, respecting taxon counts, to obtain outer extrema. The bounds ignore any additional joint margins and are sample decompositions, not confidence intervals or tests of a stochastic null.

| Reference for each taxon's small fraction | Maximum turnover contribution, percentage points | Minimum remaining slope |
|---|---:|---:|
| All Alaska | 11.73 | +8.72 |
| Year | 14.28 | +6.17 |
| Meadow × year | 24.59 | −4.14 |
| Meadow × year × tidal band | 23.11 | −2.66 |

With pooled rates the minimum remainder stays positive after omitting each meadow. With local rates, turnover cannot be ruled out. The remainder can include unresolved species, sampling noise and within-taxon size changes. It cannot be assigned to juvenile recruitment.
