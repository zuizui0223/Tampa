# 347 | Does feeding or construction better explain amphipod responses to macroalgae?

The strongest descriptive association at quadrat scale is with experimental Ulva consumption. Its advantage over tube building is uncertain. Macroalgae in tube walls were not measured and the available substrate records cannot identify a separate causal effect of construction material.

[Analysis](../analysis/347_food.py) · [Traits, species slopes and sensitivities](../results/food347.json) · [Actions replay](https://github.com/zuizui0223/Tampa/actions/runs/52242280070)

## Independent trait evidence

[Best & Stachowicz 2013](https://doi.org/10.1371/journal.pone.0057550) measured consumption in no-choice trials and observed construction separately in the field and lab. We read the [supplementary figure S1](https://doi.org/10.1371/journal.pone.0057550.s001) panels F and A and Figures 3 and 5B. Trait values are approximate transcriptions and binary recodings under CC BY, not raw replicate measurements. The JSON arrays give Ulva wet mg per individual per day, tube indicator, approximate dry body mass in mg and independent material evidence. A zero denotes no significant intake in that assay. It does not establish inability to eat other algae. Trait data come from the Bodega study system. Application to other regions assumes transferability.

| Ulva intake detected | Tube observed | Main species |
|---|---|---|
| Yes | Yes | Ampithoe lacertosa, Ampithoe valida, Aoroides columbiae |
| Yes | No | Allorchestes angusta |
| No | Yes | Ischyrocerus anguipes, Ericthonius brasiliensis, Grandidierella japonica |
| No | No | Caprella californica, Pontogeneia rostrata |

Only Allorchestes angusta represents feeding without building in the main panel, and only in BB. Aoroides columbiae also occurs by name only in BB. No genus-only counts were assigned a species trait. The full survey provided 11 exact name matches. A pragmatic minimum of 20 individuals across the full survey leaves nine species, excluding C. mutica (3) and Protohyale frequens (1). This is an exploratory selection. Ampithoe sectimana was not matched to a different spelling.

## Design

Use Stage 346 [quadrats](https://github.com/kskoehler10/Epifauna-group/blob/feaa0d661a244987dc9a890685e6508856e17a7b/20230824_allepifauna_wide_macrophyte.csv) and [transect vegetation](https://github.com/lillian-aoki/EelgrassEpifaunaDisease/blob/3bed8c8ac81ed2ab6a13e1ddab45b3c5c682f517/data/input/combined_transect_survey_metrics.csv). The nine species contribute 19,873 individuals in 982 quadrats, of which 19,820 are in 481 complete pairs from 32 meadows. Within each region, for each species recorded there, regress log2(count + 0.5) on log2(1 + macroalgal wet g) and log2(1 + eelgrass wet g) with transect intercepts. Retain zero quadrats. No extrapolation to species absent throughout a region.

Regress the 28 species–region macroalgal slopes on region intercepts, feeding and tube status simultaneously. Each species has total weight one across regions. Partial R² is the proportional reduction in weighted residual sum of squares from adding one trait last. It refers to slopes, not total variability of individual counts. Estimated slopes have unequal precision. Permute each binary trait across species within levels of the other, retaining species ranges and observed trait counts. Two-sided exact label tests are exploratory and assume exchangeable species within strata. They do not correct for phylogeny. Meadow deletion intervals hold the species panel and observed ranges fixed.

| Predictor | Coefficient | Meadow jackknife 95% interval | Partial R² | Species permutation p |
|---|---:|---:|---:|---:|
| Ulva intake | 0.0928 | 0.0207 to 0.1648 | 0.310 | 4/60 = 0.0667 |
| Tube building | 0.0532 | −0.0099 to 0.1163 | 0.118 | 9/40 = 0.225 |

Direct coefficient difference +0.0396 (−0.0630 to +0.1421). Feeding has the larger coefficient after each single species, genus or region deletion. In the absence of BB the model has only six species and no positive feeding nonbuilder. The difference should not be interpreted as independent confirmation from all six regions.

## Construction material

[Plant and detrital construction in A. valida](https://repository.gatech.edu/server/api/core/bitstreams/da66e0d7-b92f-4ff5-b5e7-0e02b36ce673/content#page=3), [kelp substrate in A. lacertosa](https://olivirv.myspecies.info/sites/olivirv.myspecies.info/files/Oregon%20estuarine%20invertebrates%20-%20Rudy%2C%20P.%20Jr_.pdf#page=107) and [mud tubes of G. japonica](https://www.sealifebase.org/FieldGuide/FieldGuideSummary.php?GenusName=Grandidierella&SpeciesName=japonica&print=&sps=) provide imperfect proxies. Kelp attachment alone is insufficient evidence of tissue incorporation. Plant fragments need not be macroalgae.

An illustrative assignment to the two Ampithoe species only gives feeding +0.084, tube +0.048 and plant proxy +0.017. Feeding minus proxy is +0.067 (meadow interval −0.136 to +0.271). Assigning this proxy to one genus cannot separate it from genus identity. Keeping A. valida positive and G. japonica negative, the other four builders allow 16 assignments. Material coefficients span −0.106 to +0.048. Across all 64 possible binary assignments for the six builders, two are rank deficient. In 62 estimable cases feeding remains positive (+0.045 to +0.125). Reversing all builder labels reverses the material coefficient by construction. These are sensitivity ranges, not probabilities.

## Robustness

* With continuous log2(1 + Ulva rate), partial R² is 0.384 versus 0.064 for tubes. Including approximate mass gives 0.189 versus 0.088 for binary feeding and tubes.
* With at least five occupied quadrats per species–region, partial R² is 0.262 versus 0.045. Conditional count splits within transects give positive feeding coefficients under both individual and equal-species weighting, with variable tube estimates.
* With all 11 species the ranking reverses (0.198 versus 0.271). With 498 transects, meadow × year × tidal-height intercepts and blade area, shoot density and effort adjustment, both estimates are weak (0.026 versus 0.059).
* A. columbiae has a positive paired slope (+0.161 in BB) and both traits. Its building materials remain unresolved. Direct separation would require observations of tube composition and ingestion on the same taxa, preferably crossing edible biomass with access to structural material.
