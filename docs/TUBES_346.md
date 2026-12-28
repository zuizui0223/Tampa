# 346 | Do tube-building strategies distinguish macroalgal associations?

In 481 within-transect comparisons the corrected log abundance of Ampithoe increased more with macroalgal wet mass than that of Monocorophium. This is a taxonomic contrast. Material, attachment site and feeding mode can covary, and none was measured on the sampled animals. Direct effects of these traits remain unresolved.

[Script](../analysis/346_tubes.py) · [Results, input taxon names and site coverage](../results/tubes346.json) · [Actions](https://github.com/zuizui0223/Tampa/actions/runs/52241439697)

## Evidence and limits of classification

| Taxon | Relevant evidence | Interpretation |
|---|---|---|
| Ampithoe | [A. valida](https://repository.gatech.edu/server/api/core/bitstreams/da66e0d7-b92f-4ff5-b5e7-0e02b36ce673/content#page=3) uses plant material and detritus. [A. lacertosa](https://olivirv.myspecies.info/sites/olivirv.myspecies.info/files/Oregon%20estuarine%20invertebrates%20-%20Rudy%2C%20P.%20Jr_.pdf#page=107) builds on kelp. | Plant-associated building. The substrate record alone does not establish what material was incorporated. |
| Monocorophium | [M. acherusicum](https://invasions.si.edu/nemesis/species_summary/93590) uses sediment and detritus. [M. insidiosum](https://invasions.si.edu/nemesis/species_summary/93600) uses sediment surfaces or attached substrates. [Juvenile observations](https://www.scielo.br/j/bjoce/a/4J8BLXp4hMkqqFtP3VmrsNj/?lang=en) show changing building materials. | Particle-associated construction with flexible attachment, including algal surfaces. |
| Grandidierella japonica | [U-shaped tubes in mud](https://www.sealifebase.org/FieldGuide/FieldGuideSummary.php?GenusName=Grandidierella&SpeciesName=japonica&print=&sps=) | Only Bodega Bay had records, limiting direct comparisons with sediment anchorage. |
| Ischyrocerus anguipes | [Tubes among algae or hydroids](https://ns-crustacea.linnaeus.naturalis.nl/linnaeus_ng/app/views/species/nsr_taxon.php?id=120263) | Additional substrate comparison in Bodega Bay. |
| Photis | [P. conchicola](https://doi.org/10.2307/1548051) carries a shell shelter. The survey has 6,174 P. brevipes and 20 Photis sp. | No P. conchicola column or confirmed portable group. Photis is an unclassified reference only. No portability coefficient can be identified. |

## Reproduction and inference

Starting with the [quadrat counts](https://github.com/kskoehler10/Epifauna-group/blob/feaa0d661a244987dc9a890685e6508856e17a7b/20230824_allepifauna_wide_macrophyte.csv) and [transect survey](https://github.com/lillian-aoki/EelgrassEpifaunaDisease/blob/3bed8c8ac81ed2ab6a13e1ddab45b3c5c682f517/data/input/combined_transect_survey_metrics.csv), retain the 498 transects, 982 quadrats and 32 meadows of Stage 345. The comparison follows inspection of Stage 345, so all tests are exploratory. The two main genera contribute 5,551 and 4,286 animals. Named subsets use A. lacertosa and A. valida versus M. acherusicum and M. insidiosum.

Fit the difference between slopes for log2(1 + macroalgal wet grams). At transect scale the response is log2((count + 0.5) / quadrats), using mean quadrat mass, meadow × year × tidal-height intercepts, log blade area, shoot density and effort. At quadrat scale use log2(count + 0.5), transect intercepts and log2(1 + seagrass wet grams). Discard incomplete pairs and transects flagged for missing mass or duplicate quadrats. Estimate uncertainty with paired meadow jackknife deletions and approximate t intervals. BH values cover 26 exploratory slope differences, excluding regional descriptions. No transfer of portable status between congeners is assumed.

| Comparison | Difference | 95% interval | p | BH |
|---|---:|---:|---:|---:|
| Ampithoe minus Monocorophium, transects | 0.222 | 0.035 to 0.409 | 0.0216 | 0.082 |
| Named subset, transects | 0.128 | −0.106 to 0.362 | 0.273 | 0.413 |
| Within 481 pairs | 0.282 | 0.137 to 0.427 | 0.00041 | 0.0053 |
| Named subset, same 481 pairs | 0.233 | 0.118 to 0.348 | 0.00026 | 0.0053 |
| Both genera detected somewhere in the pair, 111 pairs | 0.148 | −0.124 to 0.420 | 0.270 | 0.413 |
| Within pairs, conditional Poisson | 0.152 | −0.683 to 0.988 | 0.713 | 0.804 |

Within pairs the two log slopes are 0.357 and 0.075. The ratio (Ampithoe + 0.5)/(Monocorophium + 0.5) rises by about 22% per doubling of 1 + macroalgal wet grams. Regional differences are AK 0.168, BB 0.383, BC 0.142, OR 0.120, SD 0.614 and WA 0.347. The positive direction holds for six paired point estimates and five of six transect point estimates. In the latter AK is negative. Regional tests have few meadows. Restriction to observed co-occurrence conditions on outcomes and changes the population. The conditional count model weights high counts more strongly and drops zero-total blocks separately by genus. The transect count contrast is −0.093 (p = 0.807).

In Bodega Bay, A. valida minus M. insidiosum gives −0.174 (p = 0.286). M. insidiosum minus G. japonica gives −0.051 (p = 0.742). Neither distinguishes construction material or anchorage. No general independent trait coefficient is justified by this limited replication. A decisive test would link individual occupants to tube contents, attachment substrates and transport observations across multiple independent lineages.
