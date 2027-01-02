# v638: identify the physical origin of size-dependent trophic opportunity

Working analysis branch; no manuscript changes. v637 baseline 62ab81c36dc971e35e7763585a940e30540d4021.

The existing v632 two diagonal forcing cells (reference wave/no added current and strong wave/added current) cannot isolate waveform velocity changes from an aligned current. Add only the missing cells using the frozen native solver, the same 178 transects, 140 hourly records, four representative velocity bins, original size support, and 36 grip/posture configurations. All eight solves are crossed with flexibility multipliers 0.5 and 2.0 relative to the baseline solver. Strong waves multiply wave velocity by 1.5; the added current is +0.04 m/s in the solver bulk-velocity term. This is a scenario attribution, not universal wave-vs-current dominance or current-only conditions.

The primary endpoint is the flexible-minus-stiff difference in cumulative retention opportunity times standardized independent no-choice intake for each fixed observed assay size quartile. It is not a measured feeding flux or eelgrass damage. Report smallest and largest quartiles separately, their absolute difference, and paired factorial contrasts (conditional current and wave, their equal-weight averages, wave-current interaction). Use paired site-within-region and assay-prefix bootstrap counts across all four cells; report complete common numerical support and a common clean subset (its region composition may differ; no claim of full geographic replication on that subset), and settings-level sign sensitivity (not independent observations). Preserve archived v632/634 diagonal results before restricting support; check exact point replay. The original clean subset comprises two rather than four regions; report the region counts explicitly. The source assay is the v632 artifact, verified in the original workflow against two archives.

Interpretation: If current is necessary for a meaningful size gradient under these scenarios, the ecological result becomes an environmental gate on the trait–consumer interaction. If strong waves alone reproduce the gradient, the gate is different. If both matter nonadditively, report the interaction rather than choosing a single driver. A small reference gain is not a reason to inflate ratios. No new field causal claim.


## Completed results (run 53314924009, artifact 18473210610)

All 16 new solver shards and the combined analysis succeeded. The 32 raw shards (16 archived and 16 new) were downloaded and the full result independently replayed locally, agreeing to numerical precision with the published workflow JSON. All 178 geometries completed all eight treatments. The four-cell common clean sample remains 81 geometries, 75 San Diego and 6 Washington; its geographic coverage differs from the full sample.

| Model forcing | Q1 gain | Q4 gain | Q4 − Q1 [joint 95% interval] | Q4 > Q1 settings |
|---|---:|---:|---:|---:|
| Reference, no added current | 0.01010 | 0.01790 | 0.00780 [0.00245, 0.01211] | 20/36 |
| Reference, added current | 0.02922 | 0.05418 | 0.02496 [0.01448, 0.03660] | 30/36 |
| Strong, no added current | 0.00907 | 0.01336 | 0.00429 [−0.00137, 0.01184] | 17/36 |
| Strong, added current | 0.03649 | 0.06171 | 0.02522 [0.01363, 0.03849] | 32/36 |

The reference + current Q4 gain is 88% of the strong + current Q4 gain. More importantly, the absolute Q4−Q1 difference is almost identical (0.0250 vs 0.0252). Averaged equally across wave treatments, adding the prescribed current increases the size contrast by 0.01905 [0.01027, 0.02916], positive in 32/36 settings and all four regional point estimates (0.01639–0.02529). In contrast, the average effect of scaling wave velocity on the size contrast is −0.00163 [−0.00518, 0.00298], with opposite regional directions. In the common clean subset, the current contrast remains positive (0.02253 [0.01527, 0.03027]), and the wave contrast also becomes positive (0.00650 [0.00167, 0.01189]). The wave-current interaction on size amplification is not resolved by the joint intervals in either subset. Thus strong waves are not necessary for a substantial size-dependent benefit when current is added; the current result is directionally robust in these specific scenarios, while wave effects are conditional. It does not prove the same hierarchy in all hydrodynamic regimes. Within the clean subset, the settings-level sign sensitivity remains material.

Independent species-profile v634 results already show similar large two-pathway gains in reference + current and strong + current. This agreement across within-species size and among-species diet allocation connects the engineering contrast to ecological interactions; the endpoints differ (cumulative vs final retention) and should not be pooled as the same measurement.

## Proposed manuscript emphasis (not applied to main)

Lead with reciprocal habitat-consumer roles rather than a hydrodynamic parameter ranking. Physical substrate motion changes the opportunity for consumers to act, not their diet. The crossed forcing shows that a background aligned current can expose strong size dependence even in reference waves; wave amplitude alone is not a reliable proxy for the biological importance of substrate flexibility under these imposed scenarios. Larger consumers can recover disproportionate feeding opportunity, so the potential beneficiaries of biomechanical buffering depend on how diets align with size and retention traits. A common field causal chain has not been measured: the tidal-zone-adjusted field association and independent feeding evidence should be distinguished rather than hidden.

Candidate sentence for Results 2: “Adding a background current recovered almost the same size-dependent opportunity gain under reference and amplified waves, whereas increasing wave velocity without current did not consistently amplify the size contrast.”

The existing local-load counterexample (blade drag −30%, resident drag +9%) is a distinct converged case; the S1 matched M5 Ca=500 sign screen reports 6/178 positive geometries (34/178 under reference dynamics). The two tests should be explicitly distinguished if bringing prevalence into the main text.

The full tables, joint cluster intervals, individual assumption counts and regional contrasts are archived in results/interaction638/size_factorial638.json. The other artifact files contain a compact quartile table and a comparison plot.
