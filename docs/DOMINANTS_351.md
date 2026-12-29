# 351 | How much can two abundant species change the conclusion?

[Script](../analysis/351_dominants.py) · [Results](../results/dominants351.json) · [Previous model](TRAITS_350.md)

The same 481 paired transects cover 32 meadows in six regions. Caprella laeviuscula (6,229 individuals on 191 transects) and Photis brevipes (6,165 on 130) bring the observed total to 32,220 across 14 species. Only the original 12 have comparable five-trait measurements.

## Direct habitat comparison

Within each transect regress the difference between quadrats in log2(count + 0.5) on simultaneous differences in log2(1 + wet g) of macroalgae and seagrass, without intercept. Include paired zeros. Percentile intervals use 5,000 meadow bootstrap samples stratified by region. Both species were collected with vegetation, so habitat amount and collection opportunity can covary.

|Response|Macroalgae slope (95% interval)|Seagrass slope (95% interval)|
|---|---|---|
|Caprella laeviuscula|0.043 (−0.018, 0.104)|0.148 (0.037, 0.242)|
|Photis brevipes|0.071 (0.027, 0.117)|0.050 (−0.045, 0.160)|
|Photis minus Caprella|0.028 (−0.022, 0.077)|−0.098 (−0.244, 0.081)|

Neither species difference is resolved. Removing WA changes the Caprella seagrass slope to −0.042. The Photis macroalgae slope stays positive after every single region omission (0.029–0.081). No inference about consumption or construction follows from these slopes.

## Evidence and sensitivity grid

[Caine 1991](https://doi.org/10.2307/1548544) relates eggs to female size and distinguishes juveniles from eggs. The accessible abstract gives no comparable mean. [Walla Walla University](https://inverts.wallawalla.edu/Arthropoda/Crustacea/Malacostraca/Eumalacostraca/Peracarida/Amphipoda/Caprellidea/Caprellidae/Caprella_laeviuscula.html) describes diatom and plankton feeding. Assume non-tubing as for other Caprella in 350. [ER-1552 report](https://cluin.org/download/contaminantfocus/sediments/Sed-ER-1552-FR.pdf) codes Photis brevipes as a surface deposit feeder with a tube. This is a guild assignment. Comparable brood means and experimental survival losses for both species remain missing.

Hold those tube codes and observed distributions fixed. For each added species independently cross 12 observed (mass, eggs, heat) triples with 12 four-resource feeding profiles. These 12^4 scenarios are sensitivity checks, not imputations or probabilities. With the stage 350 ridge penalty, compare deletion losses for diet and tube conditional on other blocks. A positive shift means that diet minus tube increases from the mean of the two fine scales to the mean of the two broad scales. A full reversal additionally requires tube to lead at both fine scales and diet at both broad scales.

|Scenario|Positive shift|Full reversal|Median shift, percentage points|
|---|---:|---:|---:|
|Species standardized|20705/20736|14299/20736|4.04|
|Presence standardized|19943/20736|11130/20736|2.94|
|Log counts without SD scaling|13822/20736|31/20736|1.06|
|Caprella diets from congeners, Photis diets with nonzero detritus intake|1728/1728|1541/1728|4.57|
|Life and food from same donor per species|144/144|58/144|2.93|
|Photis recoded without tube|20727/20736|8025/20736|3.58|

The grid tests sensitivity to assumptions, with no new permutation P value. Region omissions in the grid retain all 14 species only for AK, BC, OR and SD. The paired regression separately checks every region omission. Species standardization gives rare and dominant profiles equal variance. Without it the complete reversal is very uncommon. Distinguish compositional filtering from fluctuations of abundant species.
