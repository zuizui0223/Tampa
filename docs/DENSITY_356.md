# Shoot density and amphipod dominance · 356

Run python analysis/356_density.py from the repository root using .github/workflows/eelgrass356.yml. Outputs in results/ are checked against a fresh run. Version 356 supersedes 355 for inference.

## Data and alignment

Gross et al. (2022), doi:10.1098/rspb.2021.1762. ZEN data from [Borealis](https://doi.org/10.5683/SP3/L2KWCQ), CC0. Public API https://borealisdata.ca/api/access/datafile/ with IDs 282973 site_data.csv, 282975 species_matrix.csv, 282974 trait_matrix.csv and 282977 README.txt. data/355 stores the three CSVs as UTF-8 LF. The script restores BOM and CRLF in memory to verify each original SHA256. The matrix includes 105 peracarid taxa, 75 retained by the amphipod genus list. The old 14-site subset is checked cell by cell over its available columns. The additional 28 are a subset check within the same survey.

Duffy, Hovel, Stachowicz and Reynolds, [ZEN 2014, BCO-DMO v1](https://doi.org/10.26008/1912/bco-dmo.712069.1), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). bco.csv is a reduced roster with four standardized columns. LI → LI.2 and PO → PO.A in the site file. All 42 locations pass coordinate and rounded shoot density checks. The BCO roster is not additional replication.

NE Pacific data and hash-pinned downloads follow analysis/349_scales.py. Pool two quadrats per transect (481 transects). MarineGEO uses mean mass-standardized abundances per transect (18 transect visits). Data and source preparation follow stages 353–354. AxIOM depth cannot substitute for shoot density. FR.A and FR.B are Mediterranean lagoons grouped with East Atlantic in ZEN. split_FR gives them a separate block.

## Evidence

136 taxa, 118 in stage 354. Sources and units in data/355/evidence.csv and data/356/evidence.csv supplement previous columns. builder=1 uses Best & Stachowicz or species-specific construction evidence, builder=0 uses free-living or non-tube classifications. Unknowns are omitted. dweller expands positives to tube/burrow use. No genus assignments enter either contrast. Free-living is an ecological comparator, not an experimental demonstration of inability. The second pass adds Microdeutopus gryllotalpa and Monocorophium acherusicum as constructors and Ampithoe ramondi only as a dweller.

|Dataset|taxa|size|fecundity|thermal endpoint|diet|builder or free|
|---|---:|---:|---:|---:|---:|---:|
|AxIOM|55|10|7|0|11|6|
|MarineGEO|17|10|9|2|10|10|

Counts use any record in the following fields, excluding proxy and sensitivity columns. Size uses length_mm, best_dry_mg, lit_size, extra_male_mm. Fecundity uses fecundity_max, best_eggs, lit_fecundity, extra_mean_eggs, extra_brood_range. Thermal uses best_loss_h, extra_CTmax_C, lit_thermal. Diet uses macroalgae, lit_diet, extra_diet, Michel2015_resource. Test temperatures and field observations are not limits. Endpoints differ and are not pooled into a single covariate. This is not a five-trait adjusted model.

## Estimation

Use only units with both groups detected. Excess is builder share of classified abundance minus expected share among detected species weighted by (number of other sites occupied + 0.5) / total sites in each survey. Raw share and the log2 ratio of mean abundance per detected builder species to that per detected free species are secondary contrasts. A slope of the log ratio is a difference between group slopes on log2 shoot density. It can reflect species replacement. No inference on colonization or causal refuge effects.

For between-site fits use equal site weights, mean response over eligible transects and log2 of mean density over all sampled transects. Remove coast/region/basin means and singleton blocks, then permute density within blocks 9,999 times. Within-site fits center by site × year × tidal height (NEP) or site × year (MarineGEO), flipping score signs jointly across observations from each site. P values are two-sided, nominal and exploratory. Regional tests below four eligible sites are omitted. MarineGEO has only 12 distinct between-site permutations and one site for within-site builder inference.

|Contrast|n|Excess, points per doubling (p)|Log2 mean ratio slope (p)|
|---|---:|---:|---:|
|ZEN|26|−4.21 (.3103)|−1.181 (.0112)|
|Additional 28|16|−2.99 (.5171)|−1.241 (.0394)|
|ZEN prefix blocks|22|−7.75 (.1497)|−1.338 (.0921)|
|NEP between|30|+0.91 (.8779)|−0.221 (.6964)|
|NEP within|182 transects in 25 sites|−4.22 (.3707)|−0.320 (.3090)|
|MarineGEO between|5|+3.13 (.8356)|+0.573 (.8356)|

All 52 one-taxon deletions kept both ZEN slopes negative. The ZEN raw share slope was −8.43 points (p=.0659). Within macroalgae consumers the log ratio slope was −2.294 (14 sites, p=.0035), versus −0.428 (12 sites, p=.4830) among nonconsumers. The direct paired difference was −1.873 (7 sites, p=.1215). Different subsets and small sample sizes preclude a diet-specific conclusion. The ZEN signal is metric-dependent and lacks consistent support across surveys.
