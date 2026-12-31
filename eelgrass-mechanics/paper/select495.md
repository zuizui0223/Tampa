# Does flexible eelgrass preferentially retain epiphyte grazers?

![Feeding roles under simulated loading](select495.svg)

**Figure S7.** A. Difference in repeated-exposure retention between amphipods without detected consumption of live eelgrass and those consuming both foods. Both groups consumed epiphytes. B. Fractions of initial feeding potential retained with equal initial numbers of each species. Each series is normalized to its own starting potential. Flow adds 0.04 m/s. Each triplet shows half, reference and twice the reference flexural rigidity EI. Points average 36 alternative mechanical assumptions. They are scenario means, not samples of animals.

## S13. Evidence and matching

The [trait compilation](../results/amphipods356.csv) contains 12 amphipods with paired [Best and Stachowicz](https://doi.org/10.1371/journal.pone.0057550) feeding entries. Ericthonius brasiliensis lacks length. All 11 retained taxa have positive epiphyte entries. Allorchestes angusta, Ampithoe lacertosa, A. valida and Protohyale frequens also have positive eelgrass entries. A zero may reflect detection limits. Chlorophyll loss and wet tissue loss have different units. We weight each species by its rate divided by the sum for that food. These indices quantify neither realized removal nor net host benefit.

Additional sources are independent evidence about behavior. None supplies a linked force and diet calibration for the 11 taxa.

* [Posture observations](../results/posture495.csv), Gibraltar, Tables II and IV. Fifteen individuals per species were observed for 10 min each. Time parallel to the substrate ranged from 0 to 88%. Posture is distinct from detachment force.
* [Tube and grazing records with source URLs](../results/independent495.csv). The Maine measurements follow the four juveniles remaining in the same tube among nine, preserving historical spelling. The Argentina observations concern construction within 24 h. Neither measures hydrodynamic protection. In Corsica, three taxa including a mixed Gammarus group reduced erect algae on Posidonia in two cages per taxon. Length SD describes individual variation. Total epiphyte biomass did not differ significantly. These contrasts cannot be assigned to individual Zostera feeders.

## S14. Common species pool across 178 field templates

We used Bodega Bay (44), Oregon (8), San Diego (75) and Washington (51), weighting regions equally and transects equally within regions. The M5 beam model uses field blade geometry, median thickness and reference EI. For each template we selected the median-speed record and its period within each of four ranked bins of the last 140 valid proxy hours (70, 56, 12, 2). Nominal speed multipliers of 1 and 1.5 crossed with an aligned constant current of 0 or 0.04 m/s before shear and three EI levels yielded 8,544 solved states. These are imposed conditions. The common subset with drift below 0.01 and no contact in every scenario contained only San Diego (75) and Washington (6).

At 101 positions, the required force is the larger of drag and twice the moment divided by support spacing. We averaged over both axial orientations and the final three cycles, conditioning on sufficient leaf length. Six species had geometry from illustrations. Five used median geometry. Two support configurations, three force normalizations (0.025, 0.05, 0.1 mN at 10 mm) and six length exponents (0, 1, 1.5, 2, 2.5, 3) received equal weight. Repeated retention multiplies viable fractions raised to bin counts, assuming independent redistribution at each exposure and no immigration. This index is not a measured survival probability.

|Repeated contrast in percentage points|Reference waves, no current|1.5× waves with current|
|---|---:|---:|
|All species at reference EI|−4.18|−1.72|
|Builders|+4.87|+0.69|
|Non-builders|−15.22|−4.64|
|Excluding Caprella|+2.09|+0.57|
|Adjusted for log length and building, species OLS|−3.78|−1.46|
|A. sectimana minus A. valida, both builders at 12.5 mm|+0.001|+0.011|
|Common low-drift, no-contact subset|−4.00|−3.60|
|Single exposure instead of repeated|−0.71|−2.46|

Exact two-sided label permutations (330 assignments, no phylogenetic control) gave p = 0.561 and 0.788 for the first row. The matched Ampithoe comparison uses imputed geometry for A. sectimana. Feeding identity never enters the mechanics, so similarity given similar inputs is expected. Under stronger waves with flow the difference was −4.60 pp for one support configuration and +1.16 pp for the wider configuration. Reducing each exposure's loss for builders by an assumed 75% changed the pooled difference to +0.67 pp. Building ability alone does not establish that protection.

Under stronger waves with current, flexible versus stiff blades retained 50.78 versus 44.32% of epiphyte removal potential and 50.84 versus 44.42% of eelgrass consumption potential. Both gains were positive under all 36 assumptions in the regional average. The difference between gains was +0.047 pp (14 positive and 22 negative). Regional gains for the two functions were +7.19/+7.01, +5.09/+5.14, +6.71/+6.69 and +6.86/+6.82 pp in the order above. The restricted subset gave +7.29/+7.24 pp. Flexibility preserved both functions in the simulation. Selective retention by feeding role remained unresolved.

## S15. Field overlap and reproduction

Only five species overlapped the field panel, all builders. Joint detections occurred on 29 Bodega Bay transects and none elsewhere. Within site and date we regressed the difference in log(1 + counts) on the reference retention difference, controlling for epiphytes, macroalgae, blade area, density and tidal zone. The standardized slope was −0.085 across 178 templates (leave-one-site range −0.137 to +0.163), +0.116 in Bodega Bay and +0.049 among 41 occupied Bodega Bay transects (range −0.053 to +0.147). Counts cannot distinguish loss from recruitment.

[Results](../results/select495.json) are keyed by workflow number. Rows follow emit calls in [493](../analysis/select493.py), [494](../analysis/select494.py) and [495](../analysis/select495.py). Scenario order follows panel B. The 495 contrasts use percentage points followed by counts of positive and negative settings. [Render figure](../analysis/render_select.py) from eelgrass-mechanics with matplotlib and numpy. Rerun [492](../analysis/select492.py) first and update artifact run IDs in downstream workflows when expired, regenerating buoy438 and metric454 as needed.

Actions [492](https://github.com/zuizui0223/Tampa/actions/runs/52884644452) · [493](https://github.com/zuizui0223/Tampa/actions/runs/52884908443) · [494](https://github.com/zuizui0223/Tampa/actions/runs/52885017987) · [495](https://github.com/zuizui0223/Tampa/actions/runs/52885288441)
