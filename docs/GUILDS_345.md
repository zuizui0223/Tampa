# 345 | Amphipod life habits and vegetation across six regions

The selected tube-building genera have a steeper positive association with macroalgal biomass than Caprella on the log abundance index. Evidence is weaker for raw counts. The common slopes for eelgrass blade area do not show clear separation. This is a comparison of taxa chosen to represent habits. It cannot separate habit from ancestry or establish selection, feeding or survival.

[Analysis](../analysis/345_guilds.py) · [Counts, assignments and coefficients](../results/guilds345.json) · [Actions](https://github.com/zuizui0223/Tampa/actions/runs/52240696966)

## Taxon selection

We selected five genera with published behavioral evidence and records in all six regions (AK, BB, BC, OR, SD, WA). Assignments extend evidence from particular species to congeners. They describe characteristic behaviors, which can overlap.

| Group | Genera | Individuals | Evidence |
|---|---|---:|---|
| Tube building | Ampithoe, Monocorophium, Photis | 16,031 | [Best and Stachowicz Table 1](https://abclab.rc.nau.edu/wp-content/uploads/2013/02/best-and-stachowicz_2012.pdf), [M. insidiosum](https://invasions.si.edu/nemesis/species_summary/93600), [M. acherusicum](https://invasions.si.edu/nemesis/calnemo/species_summary/93590), [Photis review](https://www.scamit.org/tools/toolbox-new/ARTHROPODA/Subphylum%20Crustacea/Class%20Malacostraca/Subclass%20Eumalacostraca/Superorder%20Peracarida/Order%20Amphipoda/-OTHER%20USEFUL%20TOOLS/NEP%20Amphipod%20Reviews/Amphipoda%20of%20the%20NEP%20Photoidea.pdf) |
| Swimming-capable epifauna | Pontogeneia | 2,114 | [P. rostrata](https://www.researchgate.net/publication/252755515_Reproductive_pattern_of_the_epifaunal_amphipodPontogeneia_rostrata_Crustacea_on_dolsando_sandy_shore_in_Korea), also described as a nestler |
| Clinging and crawling | Caprella | 15,141 | Best and Stachowicz Table 1 and [caprellid movement observations](https://personal.us.es/jmguerra/pdfs/pdf22.pdf) |

The [quadrat matrix](https://github.com/kskoehler10/Epifauna-group/blob/feaa0d661a244987dc9a890685e6508856e17a7b/20230824_allepifauna_wide_macrophyte.csv) contains 64,271 reported amphipods. The core set covers 33,286 (51.8%). Unassigned taxa are excluded. In particular, 1,759 of 2,114 Pontogeneia came from SD and 1,871 were identified only to genus. No broad inference about all swimmers or crawlers follows from a single representative genus.

The named-species subset drops unresolved taxa and retains the seven named species listed in JSON. A separate exploratory expansion adds [Aoroides](https://invasions.si.edu/nemesis/species_summary/93446) and [Ericthonius](https://biodiversityadvisor.sanbi.org/search/detail/30635) to tube builders and [Calliopius](https://www.scamit.org/tools/toolbox-new/ARTHROPODA/Subphylum%20Crustacea/Class%20Malacostraca/Subclass%20Eumalacostraca/Superorder%20Peracarida/Order%20Amphipoda/-OTHER%20USEFUL%20TOOLS/NEP%20Amphipod%20Reviews/Amphipoda%20of%20the%20NEP%20Calliopioidea.pdf) to swimmers. These assignments remain provisional. Expanded sums exceeded reported amphipods in one quadrat, so the expanded fit omits SD.D.L6.2019. Core sums never exceed the reported total.

## Analysis

Stage 342 filters yield 982 quadrats, 498 transects, 168 meadow × year × tidal-height blocks, 32 meadows in 2019–21. [Vegetation measurements](https://github.com/lillian-aoki/EelgrassEpifaunaDisease/blob/3bed8c8ac81ed2ab6a13e1ddab45b3c5c682f517/data/input/combined_transect_survey_metrics.csv) are at transect scale. For each group fit log2((count + 0.5) / quadrats) with block intercepts, log2 mean blade area L, log2(1 + mean quadrat macroalgal wet g) M, log2 shoot density and log2 quadrat effort. Estimate differences jointly by subtracting slopes on identical rows, equivalent to group interactions. Shared meadow deletions give paired jackknife covariance, approximate t intervals and two-contrast Wald F tests (2,31 df). Holm adjustments cover the two global tests and separately all six pairwise tests. Sensitivities are exploratory.

| Group | L slope (95% CI) | M slope (95% CI) |
|---|---:|---:|
| Tube builders | −0.181 (−0.687, 0.325) | 0.265 (0.097, 0.434) |
| Swimmers | −0.090 (−0.422, 0.243) | 0.154 (0.059, 0.248) |
| Clingers | 0.008 (−0.520, 0.536) | −0.024 (−0.174, 0.125) |

Global Holm p = 0.869 for L and 0.0062 for M. The tube minus clinger M slope is 0.290 (0.126, 0.453), Holm p = 0.0064. The corresponding ratio of corrected abundance indices increases by 22% as 1 + wet grams doubles. Tube minus swimmer and swimmer minus clinger adjusted p are 0.915 and 0.173. The added LM product shows little group differentiation (p = 0.729). Regional point differences for tube versus clinger are positive in all six regions (0.054–0.400), with only five or six meadows per region. Leave-one-region-out pooled differences range from 0.239 to 0.344.

## Sensitivity and interpretation

The M contrast survives adjustment for epiphyte load, candidate predator abundance and seagrass wet mass (+0.304), excluding SD (+0.280), equal log weighting by genus (+0.200), named species (+0.346) and removing each tube genus (+0.186 to +0.340). Individual M slopes were +0.318 for Ampithoe, +0.096 for Monocorophium, +0.112 for Photis and +0.194 for Aoroides. The occurrence-only omnibus p was 0.432. Presence and abundance are different endpoints.

With transect intercepts and seagrass wet mass adjustment in 481 clean quadrat pairs, the corrected log index gives +0.318 (0.200, 0.435) for tube minus clinger. Conditional Poisson models of untransformed counts give +0.313 (−0.077, 0.702) across transects with effort offset and −0.018 (−0.270, 0.235) within pairs. Conditioning removes zero-total strata for each group and gives greater influence to strata with many animals. These results limit the conclusion to the transformed response and warrant testing a broader trait panel with independent taxa. Sampling did not assign each animal to its host substrate.
