# Does holding area transfer across regions?

The six-species M5 analysis used 178 northeastern Pacific transects. No external survey met the complete requirements for a new ocean test. A region held out of fitting remains part of the study that informed development. All subsequent results are conditional on this distinction.

## Matched prediction tests

We recomputed effective area for each of 36 grip and support assumptions as blade area times the geometrically accessible fraction times simulated retention over the same 140 hours. We averaged predictions across assumptions. Four folds leave one region out. Two harder folds leave out WA and OR together or BB and SD together. Training data alone set feature ranges and scaling. Models share taxon indicators and a fixed ridge penalty of 5. Each response used identical records across alternatives. Squared losses were averaged within sites, then across sites within regions and equally across regions. Positive percentages denote lower error. Relative abundance uses the classified amphipod pool, conditional on a positive denominator.

| Change to environmental model with ordinary area | Occurrence | Share | Occurrence, two regions out | Share, two regions out |
|---|---:|---:|---:|---:|
| Replace ordinary area by effective area | +1.26% | −1.95% | +4.66% | −3.98% |
| Retain ordinary area and add log holding adjustment | +5.51% | +2.71% | +7.69% | +3.80% |

The replacement uses log(1 + effective area) directly. The added covariate is log(1 + effective area) minus log(1 + geometrically feasible area). Only run 605 recomputes geometric accessibility. Run 604 was an intermediate approximation and is superseded. With single-region holdouts, 3,000 within-region site bootstrap draws give conditional 95% intervals of [0.43, 2.05] and [−5.25, 0.78] for replacement, [4.03, 7.43] and [1.75, 4.20] for addition, respectively. These intervals reuse held-out predictions and do not incorporate retraining or uncertainty across oceans.

The added term improved occurrence for all six taxa, share for three. Omitting *Podocerus fulanus* from scoring only gave +3.44% and −0.49%, based on rounded species losses. In WA replacement increased share error by 40.79%. Even with the added term, the environmental model had higher mean errors than taxon identity alone (0.18043 vs 0.14671 and 0.03968 vs 0.03939). The incremental gains cannot establish superiority over all baselines.

## Area-only comparison with taxon indicators

Holding other environmental covariates out of both models, replacing ordinary area with effective area changed prediction accuracy by −0.25% [−0.96, 0.43] for occurrence and +1.57% [−0.52, 4.03] for share. With two regions held out, gains were +3.12% [1.57, 5.37] and +1.44% [−0.02, 2.72]. Neither design uses the external surveys for fitting.

## External survey inventory

| Survey | Retrieved unit | Remaining mismatch |
|---|---|---|
| [ZEN 2014](https://www.bco-dmo.org/dataset/712069) | 50 subsites under 25 codes, 30 Atlantic and 20 Pacific. All have mean longest leaf length, sheath width and shoot density. | Site summaries lack a species-by-plot matrix. Sheath width is not blade width. |
| [Akkeshi aquaculture](https://doi.org/10.1371/journal.pone.0197753.t003) | Original table, three regions by two treatments, 351 amphipods including 69 A. valida and 14 A. lacertosa | Published counts aggregated over samples. No matched blade geometry and waves. |
| [Hokkaido lagoons](https://doi.org/10.1371/journal.pone.0201791.s001) | Separate 20-site study, 185 rows with 183 complete for height, shoot density and epifaunal biomass | Total epifauna cannot stand in for amphipods. |
| [Dalby Bay and Kertinge Nor](https://doi.org/10.1371/journal.pone.0146479.s001) | Epifaunal species means and SE for two meadows | Keep infauna separate. No replicate-level join. |
| [Chesapeake](https://doi.org/10.5281/zenodo.4287639) | Matched location, date, replicate and sample after removing tin suffix. 251 of 255 IDs joined across 20 locations. 934 amphipod rows for 250 IDs, 14,370 individuals including unidentified groups. A. valida accounts for 116 individuals in 23 IDs. | Dry mass is available. Missing field blade dimensions and local forcing. No automatic zero imputation. |
| [Gåsö](https://doi.org/10.5281/zenodo.10689724) | Nine candidate net-bag and length pairs by site and stripped sample code | Confirm pairing, leaf width and local forcing before inference. |
| [Rødsand](https://doi.org/10.5281/zenodo.3755315) | Independent morphology and bending data | No paired animal counts. |

Do not pool the ZEN summary with previous ZEN subsets or double-count published tables as independent of their Dryad originals. A future independent test needs the same species and denominator, survey-level sampling zeros, area, blade geometry, exposure and habitat covariates for each observation. Preserve trial-level and survey-level units separately.

## Reproduction

[Run summaries and file hashes](../results/transfer607.json). Run 603 collects workbooks and survey files. Run 604 audits them. Run 605 rebuilds M5. Run 606 recovers original article tables. Run 607 exports predictions and survey joins. Prediction columns 0 through 4 refer to environment plus ordinary area, taxon only, environment plus area and adjustment, environment with effective area substituted, and taxon plus effective area. The species_area column is taxon plus ordinary area. Rebuild upstream artifacts and update run IDs if expired.

[603](https://github.com/zuizui0223/Tampa/actions/runs/53035431986) · [604](https://github.com/zuizui0223/Tampa/actions/runs/53035557504) · [605](https://github.com/zuizui0223/Tampa/actions/runs/53035638479) · [606](https://github.com/zuizui0223/Tampa/actions/runs/53035727711) · [607](https://github.com/zuizui0223/Tampa/actions/runs/53035871395)
