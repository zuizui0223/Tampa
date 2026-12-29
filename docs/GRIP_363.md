# 363 | Clinging, detection and relative abundance

Run OPENBLAS_NUM_THREADS=1 python analysis/363_grip.py with eelgrass363.yml. Inputs follow the species and environment checks of 349–362, including Collin Gross et al. [data](https://doi.org/10.5683/SP3/L2KWCQ). See data/363/contact.csv for individual references and results/traits363.csv for the full join.

## Evidence

78 surveyed amphipod taxa, with 40 free, 22 builders and 16 unresolved for the binary nesting comparison. Motility is available for 75. Ten nonbuilders have species evidence of attachment posture, behavior or posterior grasping structures. Morphology and behavior indicate substrate use, not measured force. Unknown contact remains unknown. False in documented means no qualifying record in this screen. No predator-catching gnathopod is treated as a clinging leg. Podocerus fulanus is genus-only sensitivity. Apolochus barnardi is excluded because of uncertain status. ZEN swimming is a comparison habit, not a measurement of poor grip.

## Design

Each regional pool includes species observed at least once in the eligible survey region. Retain regions with both groups. At each unit compute mean occurrence per species including zeros, mean log2(count + 1) and mean per-species share of all classified individuals, omitting empty samples for shares only. Difference = clingers minus swimmers. Species are equally weighted within groups. Between-bed responses are site means. Pools and cutoffs stay fixed during paired site deletion. Results are conditional on these regional pools and cannot estimate imperfect detection or generalize to unsampled species.

Within NE Pacific site-year-tide blocks or among sites in a region, compare both density and epiphytes above their respective medians with both at or below. For between comparisons classify arithmetic site means. Include the mixed cells, group intercepts, log1p macroalgal mass and either Crangon detection (NE Pacific, proxy only) or tether removal fraction (ZEN). Report linear contrasts with approximate 95% site jackknife t intervals. Interaction = HH − HL − LH + LL. Contrast HH − LL includes main effects. The continuous alternative compares upper with lower quartiles after transforming density and epiphytes. It can extrapolate. Linear contrasts and intervals are unbounded. All tests exploratory.

## Adjusted changes in percentage points, HH minus LL

| Survey | Clinger detection | Detection relative to swimmers | Share relative to swimmers |
|---|---:|---:|---:|
| NE Pacific within | −3.5 | −2.1 [−13.4,9.2] | −0.03 [−9.4,9.3] |
| NE Pacific between | 24.2 | 25.4 [7.8,43.1] | 11.4 [−6.1,28.8] |
| ZEN between | 17.4 | 2.6 [−52.3,57.4] | −2.0 [−18.9,14.9] |
| ZEN excluding Caprella | −12.9 | −15.8 [−112.6,81.0] | −11.3 [−29.8,7.2] |

NE Pacific covers 473 transects, 32 sites and 6 regions with 4 Caprella and 3 swimmers. Share is estimable for 418 transects. The within minus between difference for differential detection is −27.5 [−47.7,−7.3]. The between interaction is 5.3 [−38.5,49.2]. Adding macroalgal interactions gives differential detection 24.0 [10.0,38.0]. The continuous version gives 22.5 [−12.8,57.9]. Omitting C. californica or C. laeviuscula individually yields positive point estimates with intervals spanning zero. Comparisons with Pontogeneia rostrata alone are also uncertain.

ZEN includes 33 sites on four coasts with 8 documented clingers and 21 swimmers. Only 32 support shares. Excluding Caprella leaves Phtisica marina and Paracaprella tenuis on opposite Atlantic coasts (17 sites, 16 for shares). Podocerus brasiliensis is absent after environmental screening. No documented non-Caprella clinger qualifies in NE Pacific. The proxy extension there is restricted to San Diego. A within-crawler screen in ZEN uses unresolved comparators and cannot identify a grip effect. No within-crawler NE Pacific contrast is available. The three traits are stored separately but clinging, crawling and lineage remain confounded. The result supports a regional Caprella association, not a general grip-strength or dominance rule.

In results/grip363.json each array holds estimate, lower and upper bounds on the original scale. Singletons lack reliable deletion intervals and empty fits lack support. See pools for exact group membership. No species-level replication is inferred from the number of transects.
