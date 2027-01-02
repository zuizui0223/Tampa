# Does persistent exposure turn grazing into a cost?

![Temporal tests](time516.svg)

**Figure S9.** A–C show mean ± SE for eight mesocosms per donor meadow in Portugal. Week 0 has no bite measurement. D–E show individual tanks from the high-nutrient donor meadow. Lines link the two replicates of each CO₂ × nutrient treatment. F shows a separate northeastern Pacific simulation under stronger waves and aligned flow (140 valid records). It supplies no estimates of exposure in A–E.

## S19. A temporal test of food depletion

We separated three predictions. Alternative food loss should precede greater direct grazing, direct grazing should precede poorer plant performance, and increasing residence should move the *same species* from a positive to a negative plant effect under food shortage. The first two may occur without the third. A positive growth difference also requires a grazer-free comparison for causal interpretation and a measured animal benefit to support mutualism.

Sixteen DataCite queries returned 53 metadata entries and 38 distinct DOIs (506). These include duplicate deposits, unrelated studies and mixed assemblages. Web and original article searches supplemented this targeted screen. No verified dataset followed marked amphipods, both foods, diet and plant performance while manipulating flexibility and grazer access. We kept observations in their source systems.

[Martínez-Crego, Olivé & Santos (2014), PANGAEA 877809](https://doi.org/10.1594/PANGAEA.877809) and [article](https://doi.org/10.5194/bg-11-7237-2014). We extracted the first workbook sheet, 16 mesocosms × six dates at Ria Formosa. We identified tanks by meadow, nutrient and CO₂ treatment, and replicate. The host was Zostera noltii. The authors attributed grazing to Cymadusa filosa and reported use of leaves in shelters. Bite marks measure leaf damage, not ingestion apportioned among foods. Leaf epiphytes were sampled at week 4 only. Ulva cover was observed, not randomized. Source meadows differed in chemistry, shoot density and initial community composition.

|Week|High-origin Ulva %|Leaves marked %|LAI|Low-origin Ulva %|Leaves marked %|LAI|
|---|---:|---:|---:|---:|---:|---:|
|0|50|NA|2.06|0|NA|5.07|
|1|45|0|2.06|0|0|5.58|
|2|35|2.78|1.39|0|0.69|5.14|
|3|19.06|28.99|0.80|0|1.74|4.01|
|4|5.25|62.15|0.38|0|3.82|2.89|
|6|0.06|80.63|0.09|0|6.88|1.88|

Within the high-origin meadow, six of eight tanks already showed damage at week 3 and all eight at week 4 while Ulva remained in every tank. Four had lost LAI by week 2 without detected bite marks at that date. Decline in Ulva from weeks 2 to 3 did not predict greater damage at week 4 (r = −0.625, two-sided permutation p = 0.106). Decline from weeks 3 to 4 versus week 6 damage gave r = 0.311 (p = 0.463). Baseline cover had no within-origin variation through week 2. The joint trend could reflect simultaneous grazing on both resources, common time trends or changing consumer numbers.

The week 4 bite fraction predicted a more negative subsequent proportional LAI change (LAI6/LAI4 − 1, r = −0.794, unrestricted p = 0.035, leave-one-tank r from −0.927 to −0.698). All four within-treatment pairs agreed in direction. Exact exchange within pairs gave p = 0.125. For absolute LAI change r = −0.096. For weeks 3–4 proportional change r = −0.371 (p = 0.448). Pooling adjacent intervals and exchanging entire trajectories within pairs yielded p = 0.375 for proportional change. We enumerated 8! assignments or 16 paired exchanges. These exploratory p values are unadjusted. The apparent late association depends on response scale and is insufficient to assign mortality to diet change.

## S20. Independent checks

* [Alsterberg et al. (2013)](https://doi.org/10.1594/PANGAEA.830714), 40 experimental units. In each warming × pH combination, total macroalgal mass averaged 65–92% lower with mesograzers (Gammarus locusta plus gastropods). The endpoint can itself respond to consumers. It cannot be treated as an externally fixed food supply.
* [Cimon et al.](https://doi.org/10.1594/PANGAEA.930967), Québec. We matched plot IDs and verified treatment labels against [growth](https://doi.org/10.1594/PANGAEA.931114) and [baseline epiphytes](https://doi.org/10.1594/PANGAEA.931118). Of 40 plots, 20 had amphipods in both early and concurrent samples and eight had a shared taxonomic entry. The latter includes an unresolved juvenile category. Controlling for treatment, standardized log initial epiphytes and log counts at each date, repeat detection of any amphipod corresponded to −0.060 SD in relative elongation (leave-one-plot −0.167 to +0.094). For Gammarus alone seven plots showed recurrence, associated with +0.720 SD elongation and +0.900 SD log chlorophyll. Abundant epiphytes and positive growth can coexist. Recurrence does not establish residence. The separate density series has two baseline records per plot and 20 later plots per occasion and was excluded.
* Approximate digitizations in 515 use the axes of [Duffy et al. (2001), Fig. 1A](https://repository.si.edu/server/api/core/bitstreams/67d941df-d4f9-4e95-9ca7-ad9b670460b8/content) and [Diversity 2014, Figs. 1–2](https://doi.org/10.3390/d6040751). Chesapeake Gammarus treatment chlorophyll relative to controls changed by about +15%, −34% and −60% at weeks 2, 4 and 6. Final sampling was incomplete. In San Francisco, Ampithoe valida reduced epiphytes per plant mass by about 47% and plant mass by 28% in the first 15 days. The second phase reassigned treatments. Neither record follows a switch in the sign of plant growth.

## S21. From blade mechanics to a testable sign change

At each of the last 140 valid hourly records we assigned the corresponding speed-bin viable fraction from S14. We accumulated the product of fractions from the start to each record, then summed these 140 products. Final products reproduced 492 for every species and setting. This restricted exposure index assumes independent repositioning and irreversible loss. It excludes missing hours, immigration and active emigration. It has no experimental calibration as hours of residence.

At 1.5× waves with 0.04 m/s current, changing EI from twice to half the reference increased the region-balanced index for A. lacertosa from 75.13 to 84.76 and for A. valida from 78.04 to 87.42. All four regional means increased. Among 36 mechanical settings, 32 and 36, respectively, increased in the regional mean. Without the current the corresponding gains under strong waves were 1.58 and 1.91. These two taxa cannot be assigned to the Portuguese trial.

Starting with S18, we substituted cumulative exposure for endpoint retention. We used two alternative macroalgal predictors (log mass or any detection within site × tide × year), four forcing conditions and three penalties. In 510 we compared the environmental interaction model, all relevant pairs and the full model. Three-way terms improved on pairs for blade-area change in 2/24 site and 4/24 region tests for A. lacertosa and 14/24 and 4/24 for A. valida. These repeated fits share data.

In each held-out occupied transition we predicted annual change in log(1 + mean blade area) at observed abundance minus that at zero, once for each EI extreme. A reversal required a positive contrast on stiff blades and a negative contrast on soft blades with higher cumulative exposure. Models learned coefficients at reference EI and projected them to both extremes. Under both validation schemes, the same transition and setting had to reverse. 

|Species|Occupied transitions|Eligible projections|Site reversals|Region reversals|Matching reversals|
|---|---:|---:|---:|---:|---:|
|A. lacertosa|18|426|31|8|0|
|A. valida|3|66|0|4|0|

Restricting to no recorded macroalgae at baseline and a later decline in epiphytes gave 0 matched among 168 and 18 projections. The decline is post-baseline and used descriptively. These projections are correlated scenarios, not independent events or counts of individual animals. The annual contrast cannot resolve within-season feeding, so failure to reproduce the predicted change leaves its occurrence open.

[Selected numerical outputs](../results/time516.json) · [Figure code](../analysis/plot_time.py). Rebuild 492 and 475 if artifacts expire. Run 507 before 510, 513 and 515, and 508 before 509, 511, 512, 514 and 516. Update corresponding workflow artifact run IDs. In 515 the count vector lists site, region, matched reversals, then consistent increases and decreases in the modeled abundance contrast. Matrix in 512 is ordered by treatment pair, variable (Ulva, marks, LAI) and week (1,2,3,4,6).

Actions [506](https://github.com/zuizui0223/Tampa/actions/runs/52889276334) · [507](https://github.com/zuizui0223/Tampa/actions/runs/52889459480) · [508](https://github.com/zuizui0223/Tampa/actions/runs/52889538974) · [509](https://github.com/zuizui0223/Tampa/actions/runs/52889808322) · [510](https://github.com/zuizui0223/Tampa/actions/runs/52889735835) · [511](https://github.com/zuizui0223/Tampa/actions/runs/52889910276) · [512](https://github.com/zuizui0223/Tampa/actions/runs/52890203520) · [513](https://github.com/zuizui0223/Tampa/actions/runs/52890062404) · [514](https://github.com/zuizui0223/Tampa/actions/runs/52890176215) · [515](https://github.com/zuizui0223/Tampa/actions/runs/52890269456) · [516](https://github.com/zuizui0223/Tampa/actions/runs/52890321682)
