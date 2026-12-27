# 342 | Potential predators and the joint association of eelgrass and macroalgae with Aoroides

**Interpretation.** The positive transect estimate is consistent with stronger joint habitat association at higher candidate abundance. It is uncertain, sensitive to guild definition and absent in the other-quadrat estimate. Evidence for a difference between spatial scales is also inconclusive. The survey cannot distinguish refuge use, shared habitat, predators tracking prey or common collection efficiency.

[Analysis](../analysis/342_predators.py) · [Counts, taxon lists, omissions and all tests](../results/predators342.json) · [GitHub Actions](https://github.com/zuizui0223/Tampa/actions/runs/52117473280)

## Sampling and proxy choice

Stage 341 biological filters and pinned inputs were retained. Counts come from the [quadrat matrix](https://github.com/kskoehler10/Epifauna-group/blob/feaa0d661a244987dc9a890685e6508856e17a7b/20230824_allepifauna_wide_macrophyte.csv). The [survey metrics](https://github.com/lillian-aoki/EelgrassEpifaunaDisease/blob/3bed8c8ac81ed2ab6a13e1ddab45b3c5c682f517/data/input/combined_transect_survey_metrics.csv) provide blade area and shoot density.

Across 2019–21, 982 quadrats on 498 transects in 32 meadows contained 3,531 Aoroides. Only three fish records by count were present including a larva and a pipefish. These samples cannot quantify fish pressure. Candidate invertebrates totalled 1,336 individuals in 216 transects, 76 with Aoroides.

| Region | Aoroides | Scale worms | Paranthura | Crangon | Transects with both Aoroides and candidates |
|---|---:|---:|---:|---:|---:|
| AK | 513 | 527 | 0 | 4 | 43 |
| BB | 1085 | 47 | 221 | 4 | 9 |
| BC | 124 | 78 | 2 | 6 | 9 |
| OR | 17 | 35 | 0 | 2 | 1 |
| SD | 46 | 32 | 371 | 0 | 9 |
| WA | 1746 | 6 | 0 | 1 | 5 |

The narrow set uses [P. japonica feeding trials](https://doi.org/10.2108/zs210122) and [C. franciscorum and C. nigricauda diet](https://doi.org/10.2307/1547879). These document amphipod consumption. No local consumption of Aoroides was verified. BB contributed 225 of 238 narrow-set animals and SD none. For coverage across six regions the primary candidate set adds P. elegans by genus and Polynoidae by family, including Harmothoe and Lepidonotus. [Fauchald and Jumars, p. 239](https://repository.si.edu/server/api/core/bitstreams/93a7b48e-a7b8-4964-8bae-cd53cae6bac2/content#page=47) review carnivory and illustrate amphipod capture. Diet extrapolation is uncertain. The extended sensitivity set adds nemerteans, fish and selected crabs with lower specificity. Background comprises remaining counted taxa excluding Aoroides, extended candidates and EMPTY.

## Estimation

The response is log2((Aoroides count + 0.5) / quadrats). L and M are centred log2 mean blade area and log2(1 + mean macroalgal wet g). X is centred log2 shoot density. P is log2(1 + candidates per quadrat). All models include meadow × year × tide block intercepts, region-specific slopes for L, M, X, LM and P, and shared LP, MP, XP and LMP slopes. The opposite-tide model absorbs P in the block intercept. Products precede block demeaning. The LMP coefficient describes the change in LM slope per doubling of one plus candidate density. Intervals are approximate delete-one-meadow jackknife t intervals with 31 df. Omissions test leverage, not six independent regional replications.

| Model | LMP | 95% interval | Two-sided p |
|---|---:|---:|---:|
| Candidate set | 0.0717 | −0.0120 to 0.1555 | 0.0906 |
| Narrow | −0.0337 | −0.6279 to 0.5604 | 0.9086 |
| Extended | 0.0630 | 0.0113 to 0.1147 | 0.0186 |
| Background | −0.0099 | −0.0816 to 0.0618 | 0.7803 |
| Candidate with epiphytes and background adjustment | 0.1098 | −0.0215 to 0.2412 | 0.0981 |
| Candidate from opposite tidal stratum | 0.0819 | −0.1217 to 0.2855 | 0.4185 |

Omitting one region at a time yields 0.0592 to 0.0857 for the primary model. Removing any single meadow gives 0.0585 to 0.0935. The adjusted fit includes log1p epiphytes per area and log2(1 + background per quadrat) with L, M and LM interactions. Other checks include curvature, clean records, binary candidate occurrence, asinh abundance and Aoroides occurrence.

## Paired quadrats

For 482 transects with two quadrats and within-block replication, both directions of m4 and m16 were used. Hold transect habitat fixed and predict log2(quadrat count + 0.5) with candidate abundance from the same quadrat or its partner. Cluster both directions within meadow. The paired contrast uses identical meadow deletions.

| Candidate estimate | LMP | 95% interval | p |
|---|---:|---:|---:|
| Same quadrat | 0.04715 | −0.00001 to 0.09431 | 0.05005 |
| Partner quadrat | −0.0087 | −0.0536 to 0.0363 | 0.6966 |
| Same minus partner | 0.0558 | −0.0270 to 0.1386 | 0.1789 |

The extended proxy also drops from 0.0413 to −0.0089 across quadrats. Its paired contrast has p = 0.0871. No test passes a descriptive Benjamini–Hochberg adjustment across the 26 exploratory estimates and contrasts (minimum adjusted p = 0.242). Partner sampling can reduce shared collection effects and attenuate true short-range signals. Direct evidence would require independent predator observations and measured survival or attack rates in crossed habitat and predator treatments.
