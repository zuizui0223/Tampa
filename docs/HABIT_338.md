# 338 | Amphipod habits and geographic transfer

[Script](../analysis/338_habit.py) · [Estimates](../results/habit338.json) · [Replay](https://github.com/zuizui0223/Tampa/actions/runs/50252050880) · [Alaska count definitions](PATHWAYS_337.md)

## Coding before comparison

Behaviors were not scored in these quadrats. The following labels are provisional taxonomic proxies, with no guarantee of behavior on eelgrass at collection.

* Tube candidates: Ampithoe and Monocorophium (302 individuals). See [Best & Stachowicz](https://abclab.rc.nau.edu/wp-content/uploads/2013/02/best-and-stachowicz_2012.pdf) and [Monocorophium acherusicum](https://www.mpi.govt.nz/dmsdocument/32821/direct). The named-species subset has 95 individuals.
* Grasping proxy: Caprella (864, including 862 [C. laeviuscula](https://inverts.wallawalla.edu/Arthropoda/Crustacea/Malacostraca/Eumalacostraca/Peracarida/Amphipoda/Caprellidea/Caprellidae/Caprella_laeviuscula.html)).
* Swimming candidates: [Calliopius](https://www.scamit.org/tools/toolbox-new/ARTHROPODA/Subphylum%20Crustacea/Class%20Malacostraca/Subclass%20Eumalacostraca/Superorder%20Peracarida/Order%20Amphipoda/-OTHER%20USEFUL%20TOOLS/NEP%20Amphipod%20Reviews/Amphipoda%20of%20the%20NEP%20Calliopioidea.pdf#page=3) and [Pontogeneia](https://publications.gc.ca/collections/collection_2012/mpo-dfo/Fs97-6-2267-eng.pdf) based on congeners. Just 23 animals across 10 transects. Adding Paracalliopiella is an exploratory scenario only.
* Aoroides sp. (513) remains separate. [NEMESIS](https://invasions.si.edu/nemesis/species_summary/93446) describes a tube-dwelling congener, while the [NE Pacific review](https://scamit.org/tools/toolbox-new/ARTHROPODA/Subphylum%20Crustacea/Class%20Malacostraca/Subclass%20Eumalacostraca/Superorder%20Peracarida/Order%20Amphipoda/-OTHER%20USEFUL%20TOOLS/NEP%20Amphipod%20Reviews/Amphipoda%20of%20the%20NEP%20Aoroidea.pdf#page=3) discusses uncertainty. No behavior is assigned to the remaining 229 individuals in the core comparison.

## Differences in abundance response

Fit log2((candidate count + 0.5)/(Caprella count + 0.5)) using all 72 Alaska transects. Within meadow × year × tide bands, jointly regress on S = log2(mean blade area × shoot density) and G = log2(estimated gap in mm). Resample six whole meadows 9,999 times. Estimates below are S slopes with percentile intervals.

| Candidate | S slope | 95% interval |
|---|---:|---:|
| Tube candidates | −0.066 | −0.897 to 1.082 |
| Named tube candidates | 0.297 | −0.503 to 1.555 |
| Tube candidates plus Aoroides | 1.065 | −0.079 to 2.650 |
| Swimming candidates | −0.343 | −1.616 to 0.862 |
| Aoroides only | 1.828 | 1.139 to 2.803 |

The Aoroides contrast was positive in 2019 and 2021 (1.376 and 2.363). Single-meadow deletions yielded 1.591–2.152. With both genera present in replicated bands, the slope was 0.702 on 27 transects. Zero correction matters. Mean blade area controlling density gave 1.814. On 426 transects in five other regions the pooled S slope was 0.121 [−0.561, 0.773]. Alaska minus others was 1.707 [0.752, 2.897] with independent meadow resampling, and 1.651 [0.742, 2.732] for mean blade area controlling density. Bodega Bay alone was also positive. Regional analyses use all sizes, include different species under genus names, and exclude missing geometry and widths above 20 mm. These are post hoc comparisons with no multiplicity correction.

## What could each group contribute to the size pattern?

For each quadrat, bound small animals of the focal group by its total and the small and large margins, using the known Ampithoe breakdown when possible. Propagate through the within-band regression weights on 68 informative transects, dividing each group's small count by all amphipods. Bounds apply separately to each group. They are feasible sample ranges, not confidence intervals. Against the overall +20.45 percentage point slope, the core tube candidates contributed at most +2.8 points. Aoroides contributed between +1.4 and +23.7 points. Its increase in abundance does not identify the size composition of the increase. Neither recruitment nor tube construction is established.
