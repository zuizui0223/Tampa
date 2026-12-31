# Mechanical reserve and continuous activity windows

## S40. Position and phase

![Figure S16](window578.svg)

**Figure S16.** A, percentage points (pp) of geometrically accessible blade length lost beyond peak retention when requiring half of grip capacity in reserve, first at an arbitrary phase and then continuously for one second. Width is constant along the modeled blade. B, site-held-out error for two-year change in log(1 + summed count) of the four candidate feeders. Panels use different forcing regimes as indicated. No observed feeding bout duration enters the model.

We reran the v492 moving blade solver at reference stiffness for 178 records, four wave bins and two forcings (1, reference and 10, amplitude ×1.5 plus 0.04 m/s). We compared local drag F and equivalent force 2|M|/d from moment M and support span d to grip capacity G. We retained the maximum of each load in each of 200 equal phase bins of the last cycle. Full-cycle maxima matched the maxima over bins within each rerun. At each of 101 positions, eligibility required both loads within capacity throughout that cycle. Among eligible positions we required both loads ≤ 0.50G or 0.75G for one bin, 0.25, 1 or 2 seconds, rounding durations up and wrapping across the period. The resulting area fraction averages valid start phases, two orientations and postures, 18 hypothetical grip laws and four taxa, with wave-bin frequencies 70:56:12:2. A single bin approximates an instantaneous criterion. The reserve and duration are sensitivity parameters. Access does not establish feeding.

At reference waves, retention averaged 99.71% of accessible area and the one-second half-capacity criterion gave 99.47%. Under amplified waves plus current these were 96.33% and 93.64%. For A. lacertosa the latter comparison was 91.11% versus 86.91%. In strong forcing, applying the one-second margin only to drag or only to torque while still requiring retention gave 93.64% and 96.28%, respectively. The added restriction was dominated by drag in this model.

**Replay audit.** Comparing three-cycle mean retention against the archived v566 array revealed discrepancies above 1e−8 in 24/712 and 11/712 record–bin combinations. Mean absolute discrepancies were 0.000018 and 0.000029 across all cells but maxima reached 0.175 and 0.632. The cause is unresolved. The calculation uses rerun retention for both terms. Requiring full agreement across all bins and grip settings retained 155 and 169 records with corresponding retention/window percentages 99.73/99.50 and 96.28/93.59. Archived numerical flags and replay agreement are separate screens.

## S41. Does the deficit predict scars?

Using the S37 ten-wave, p = 0.25, one-second search scenario, we propagated three-cycle retention products by grip law and posture over 140 exposures. Each surviving weight was multiplied by the final-cycle ratio of window area to retained area (zero for an empty denominator). The lost weight defines a deficit. We calculated this over all exposures and separately after passage, weighting the latter by separation probability. We multiplied species contributions by initial counts, summed and used log1p for field models. Search and activity budgets are separate parameters.

On 44 pairs, adding the post-separation deficit to the S39 scar model increased site-held-out mean squared error from 0.10525 to 0.10654 at reference waves and 0.11750 to 0.12784 at strong forcing. Among the 19 overlap records corresponding errors changed from 0.19746 to 0.19300 and 0.20264 to 0.20967. The original negative association remains unexplained. Adjusting descriptively for concurrent changes in feeder counts, epiphytes and macroalgae retained a negative median separation coefficient at reference forcing. These concurrent measurements cannot identify mediation.

## S42. Exploratory transfer to feeder counts

We kept the S36 ridge and meadow splits. At reference waves the full-exposure one-second deficit reduced error from 2.0030 to 1.7343 (7/9 meadows). To isolate continuity, we added the excess deficit beyond the instantaneous requirement to a baseline already including the instantaneous deficit. Error fell from 1.7707 to 1.6885, with negative slopes in all nine folds. This incremental gain persisted on the 39 replay-matched lines (1.7381 to 1.6469) and was small within the 19 overlap lines (5.0807 to 5.0678). It survived eight of nine single-meadow omissions, failing without BB.C. Two seconds and a smaller reserve also reduced error. These comparisons do not estimate an optimal bout duration.

Adding initial species log counts, presence and squared log total to the baseline reduced the incremental gain to 2.44% at reference and 1.74% at strong forcing. The adjusted gain on the archived clean subset was 5.53% and −3.19% respectively. The more complex baselines had higher absolute errors. Responses combine movement, demography and sampling. The test is exploratory, with two regions and no independent validation of feeding, survival or mutualism.

### Reproduction

[Run 575](https://github.com/zuizui0223/Tampa/actions/runs/52943044816) · [output 575](../results/window575.json)  
[Run 576](https://github.com/zuizui0223/Tampa/actions/runs/52943336921) · [output 576](../results/window576.json)  
[Run 577](https://github.com/zuizui0223/Tampa/actions/runs/52943505491) · [output 577](../results/window577.json)  
[Run 578](https://github.com/zuizui0223/Tampa/actions/runs/52943584864) · [output 578](../results/window578.json)

575 supplies eight shards. The downstream workflows use this run and archived 566 and 524 inputs. Regenerate and update run IDs after artifact expiry. Area index 0 is three-cycle retention, 1 last-cycle retention, 2–5 half-capacity instantaneous through two seconds, 6–9 analogous at 75% usable capacity, 10–11 one-second half-capacity force and moment alone and 12 an even-bin rounding check. CV blocks end with baseline error, extended error, improved folds, median added slope and positive folds. 576 cv rows include replacement then incremental blocks. 577 time and 578 lag test additional duration deficit. 578 equal and individual divide aggregate deficit by aggregate retained exposure under equal or initial-count weighting.
