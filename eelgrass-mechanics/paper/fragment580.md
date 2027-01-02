# Can interruption be distinguished from a shortage of usable time?

## S43. Within-cycle controls

![Figure S17](fragment580.svg)

We used the v575 trace calculation with the saved v566 amplitude and period for each transect and wave bin. At each geometry-eligible position that survived peak load, we fixed the exact number k of usable intervals among 200 phases for that taxon, orientation, posture and grip law. We treated the cycle as circular and required b consecutive intervals (duration rounded up). We varied duration (0.25, 1, 2 s) and reserve (25%, 50%). The focal comparison follows S42 at 1 s and 50% reserve.

* Instantaneous access I = k/200.
* The largest possible fraction of valid starts P is max(k−b+1,0)/200 when k < 200. If all intervals are available, P = 1. Packing into one run achieves this bound.
* W is the fraction of valid starts under the simulated phase order.
* R = choose(k,b)/choose(200,b) is the exact expected fraction of valid starts under random ordering without replacement, zero if k < b.

I−P is the unavoidable cost of fitting a bout into a single window, including starts too close to the end. P−W isolates interruption at fixed available time. P−R is the corresponding expected cost of random ordering. All comparisons precede averaging. These are mathematical controls on load sequences. Rearranging phases does not produce another physically simulated wave. We checked bounds on every calculated cell and enumerated every binary ring of sizes 3–10 to check the formulas and circular filter.

**Figure S17.** Bars give I minus each start fraction in percentage points of accessible blade position × start phase, averaged over 178 records and four taxa. Panel scales differ by a factor of ten. Under reference waves the cost I−P was 0.1153 points, compared with 0.0151 additional points from interruption. Under amplified waves with current those costs were 1.2526 and 0.0010 points. Only positions that pass retention and have some but not all phases usable can contribute interruption.

## S44. Phase order and numerical checks

The single-window cost represented 88.42% and 99.92% of I−W for reference and strong forcing. On the 95 common diagnostic records the shares were 95.87% and 99.98%. Averaged over all records, P−W was only 3.15% and 0.0195% of P−R respectively. Modeled activity opportunities were much more contiguous than under uniform permutation. The high-flow sample is conditional on retention. This result cannot establish a protective effect of flexible blades without a matched rigid comparison.

Using the archived forcing eliminated strong-forcing discrepancies with v566 at tolerance 1e−8 across all 712 record–bin pairs. Under reference waves, 24 pairs across 23 records still differed (maximum 0.17535). Their cause remains unresolved. Restricting reference forcing to the 155 exact records gave P−W = 0.0139 percentage points. This analysis supersedes the attribution of the S42 duration gain to interruptions.

## S45. Does interruption improve meadow transfer?

We accumulated each deficit using the same within-grip retention weights and initial species counts as S42 and used log1p after summation. The response is change in log1p total feeder count in 44 lines across nine meadows. The baseline includes instantaneous deficit. The packed, ordered and uniform-permutation models each add one variable, respectively I−P, I−W or I−R. The final model adds P−W to the packed model. Values are equally weighted mean held-out meadow MSE.

| Predictor beyond instantaneous controls | Reference | Amplified + current |
|---|---:|---:|
| None | 1.77069 | 1.96234 |
| Packed | 1.68682 | 1.87648 |
| Ordered | 1.68848 | 1.87647 |
| Expected under random order | 1.67019 | 1.90165 |
| Packed plus interruption | 1.72685 | 2.02441 |

The random-order predictor depends only on total usable phases and required duration. Predictive gain over the instantaneous model therefore does not establish a role for the actual order. Under reference waves, adding interruption worsened MSE by 2.37% (2.55% on 39 exact pairs). Under strong forcing it worsened MSE by 7.88%, with nonzero count-weighted interruption in only seven lines across three meadows. For all 12 combinations of forcing, reserve and duration the incremental error increased in nine and was unchanged in three with zero field support. These scenarios are correlated. With additional initial species controls, the focal reference comparison improved by 1.09% but had a positive median slope, opposite to the hypothesized penalty. Equal-taxon weighting did not improve the focal comparison. Scar MSE changed from 0.13100 to 0.13018 and from 0.12337 to 0.13077.

Dropping BB.C removed the unadjusted packed and ordered benefits under both forcings. The packed gain was small with initial species controls after this omission. The evidence supports a mechanical distinction between fitting a bout and interruption. It does not show an independent negative population effect of interruption. The regular repeated wave and assumed activity thresholds do not resolve behavior under irregular wave trains.

### Reproduction

[Run 579](https://github.com/zuizui0223/Tampa/actions/runs/52973764131) · [results](../results/fragment579.json)  
[Run 580](https://github.com/zuizui0223/Tampa/actions/runs/52973980368) · [results](../results/fragment580.json)  
[Run 581](https://github.com/zuizui0223/Tampa/actions/runs/52974112909) · [results](../results/fragment581.json)

579 creates eight shards. 580 and 581 require these shards plus v566 and v524. Rebuild expired dependencies and update artifact run IDs if needed. Area rows give forcing, reserve percent, seconds, subset, n and [retention,I,P,W,R]. 581 test rows give forcing, reserve, seconds, predictor, subset, n, nonzero n, baseline and extended error, improved folds, median coefficient and positive folds. Deficits below 1e−9 are set to zero for the separate interruption term in 581. Fraction rows give forcing, n, aggregate (I−P)/(I−W), (P−W)/(P−R), affected record count and interruption quantiles.
