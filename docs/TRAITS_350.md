# 350 | Does diet gain importance relative to tube building across scales?

[Code](../analysis/350_traits.py) · [Inputs and sensitivity results](../results/traits350.json) · [Baseline definitions](SCALES_349.md)

## Coverage

Same six regions and 962 quadrats. Lowering the 20-individual screen to include every survey match in Best & Stachowicz (2013) adds Ampithoe sectimana (2), Caprella mutica (3), Protohyale frequens (1). Total 12 species and 19,826 animals. The 12 receive equal species standardization even though three spatial profiles are based on very few observations. Approximate graph readings from [Fig S1 A–G](https://doi.org/10.1371/journal.pone.0057550.s001) and tube status from [Best & Stachowicz](https://doi.org/10.1371/journal.pone.0057550), CC BY. No congeneric substitutions.

Supplement only, 16 species and 22,985 animals. Smithsonian NEMESIS accounts supply heterogeneous proxy data. Values below give maximum adult length in mm, brood range, temperature evidence in degrees C, feeding and tube status.

* [Monocorophium acherusicum](https://invasions.si.edu/nemesis/species_summary/93590) 6, 2–70 (Onbe 1966), 30 tested, suspension/deposit, tube.
* [M. insidiosum](https://invasions.si.edu/nemesis/species_summary/93600) 6, 1–36 (mean 10.2, Delgado et al. 2009), 30 field, suspension, tube.
* [Melita nitida](https://invasions.si.edu/nemesis/calnemo/species_summary/93812) 12, 5–51 (mean 30), 32 field, epiphyte dominant, free living.
* [Ampelisca abdita](https://invasions.si.edu/nemesis/species_summary/93329/1000) 8.2, 17–35 (Mills 1964, 1967), 25 culture reproduction, suspension/deposit, tube.

Use range midpoints where means unavailable, with geometric midpoint sensitivity for the wide 2–70 range. Thermal records for these four do not estimate upper limits. Use separate intercepts, within-source standardization and separate feature columns except for a common standardized tube slope. The four proxy feeding codes coincide with tube status. Those four cannot independently identify the two mechanisms. Their inclusion only probes sensitivity. No five-trait assignment was made to abundant unmatched taxa such as Photis brevipes and Caprella laeviuscula.

## Test

Use stage 349 profiles and ridge penalty 8. For each scale refit all subsets. Shapley values allocate shared fit. The last two columns measure the decrease in fitted R² upon deleting one block with the other four retained. These conditional changes are nonadditive. All values in percentage points.

|Scale|Mass|Eggs|Heat|Diet|Tube|Delete diet|Delete tube|
|---|---:|---:|---:|---:|---:|---:|---:|
|Quadrat|5.34|8.24|6.52|7.08|8.99|4.63|9.01|
|Transect|2.93|8.46|5.02|6.30|7.30|4.88|6.99|
|Meadow|4.30|6.87|11.76|11.06|4.86|7.01|4.61|
|Region|4.75|4.78|5.75|11.42|3.94|8.60|3.83|

Exploratory contrast after stage 349. Subtract the tube deletion loss from diet deletion loss, then compare the average for meadow and region against that for quadrat and transect. Use 50,000 joint species label permutations within source, shared across scales, seed 350, plus-one correction. The two-sided contrast tests against random joint trait assignment, without phylogenetic correction. It does not isolate causal effects. Global test uses squared deviations across scales for all five Shapley values.

|Panel|Contrast, pp|Two-sided P|Global P|
|---|---:|---:|---:|
|12 matched|6.83|0.0611|0.3473|
|16 mixed|5.13|0.0834|0.6809|
|12 presence, 20k draws|5.63|0.0746|0.3312|
|12 unscaled log counts, 20k draws|3.73|0.2454|0.5946|

Contrast remains positive in all 12 species omissions (3.77–8.74 pp), all six region omissions (4.81–8.68 pp) and after dropping Ampithoe (6.57 pp). These are overlapping diagnostics. Neither diet nor tube improves leave-one-species-out PRESS relative to its reduced model at any scale in the 12-species panel. The direction merits replication with independently measured species. The four winners are unstable.
