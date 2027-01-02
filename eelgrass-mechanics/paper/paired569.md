# Can drift algae move away while grazers remain?

## S34. Local passage under a shared forcing sequence

![Figure S14](paired569.svg)

**Figure S14.** Conditional exposure after the first modeled passage. Panel A varies the required distance at a fixed transport factor of 0.585. Panel B uses one nominal shoot spacing (sample sizes in parentheses). Both use a 0.10 m/s onset, reference stiffness, 1.5× wave amplitude and an added 0.04 m/s current. Passage beyond a local feeding patch is a hypothesis. Neither permanent export nor the sign of plant growth is observed here.

We matched 178 transect records to v492 using ID and order, retaining the last 140 valid hourly bins of a 168-hour window. Each bin uses one of four representative wave amplitudes and associated periods derived from attenuated buoy proxies. Gaps do not contribute exposure. The water signal at half blade height was U(sin θ − 0.2 cos 2θ)/√1.04 plus current. We integrated positive velocity above onset over one period (512 phases), multiplied by a transport factor and compared it to k/√D for shoot density D per square metre. This is a forward excursion criterion. It omits reversal, reattachment and accumulation over waves. The 2048-phase run reproduced all first passage bins at the reference onset and distance for four forcings.

[Florida red algae](https://aquila.usm.edu/fac_pubs/2118/) supplied tidal onset and rapid transport scenarios (0.10, 0.20 m/s) and speed factors (0.50–0.67). [Ulva flume data](https://www.sciencedirect.com/science/article/abs/pii/S0278434307000052) supplied movement (0.02–0.03) and suspension (0.07–0.09 m/s) sensitivities. Applying these steady-flow observations to waves and borrowing a common transport factor are assumptions.

Of 11 taxa, four had positive direct feeding records in the assay table. For each of 18 grip laws and two postures, we multiplied the fraction of feasible positions through successive exposures or used its running minimum for persistent rank. These alternatives bracket different dependence assumptions without measuring attachment survival. Animal force and moment constraints come from v492. For a passage bin, model weights are survival through that bin (algae first), loss before it (animal first), and loss during it (unresolved). Without passage, survivors are censored. We verified closure. The exposure share q sums surviving weights strictly after passage divided by the sum over all bins, pooling equal starting weights across taxa and records.

## S35. How much resistance would prevent local passage?

| Wave multiplier | Current added (m/s) | Onset only | One spacing | q at one spacing | q on common diagnostic subset (95) |
|---|---:|---:|---:|---:|---:|
|1|0|40|8|2.0%|0%|
|1|0.04|125|45|19.5%|2.0%|
|1.5|0|95|44|16.5%|1.4%|
|1.5|0.04|177|95|36.7%|28.1%|

At the strongest forcing, model weights were 46.7% algae first, 20.5% animal first, 2.3% unresolved and 30.4% censored. The algae-first weight ranged from 41.8% for Ampithoe lacertosa to 48.8% for Protohyale frequens. Persistent rank gave q = 41.0%. Using only velocity in excess of onset reduced q to 5.0%. The transport factor range gave 24.8–43.5% at one spacing. The assumed loss distance alone moved q across the equal-rate sign boundary of S32. That boundary requires all local food to disappear on passage, benefits only before passage and damage only afterwards. Alternative food, depletion, direct feeding before passage and plant responses are unresolved.

We inverted the excursion integral for the largest onset still permitting one spacing. The corresponding horizontal resistance per effective drag area is ρUcrit²/2 (ρ = 1025 kg/m³). In WA, 31/51 records could not traverse the spacing even at zero onset, compared with 0/44 in BB, 0/8 in OR and 1/75 in SD. This geometric limit is independent of the assumed positive release threshold within this model.

For a normalized snag force F = min(number of contacts × wrap multiplier, breaking limit), net buoyancy B perpendicular to drag and relative drag area A, onset was 0.10 × sqrt(sqrt(F² − B²)/A). Forces are relative to the reference horizontal resistance. Doubling contact capacity or wrap alone reduced passages from 95 to 45. Doubling drag area alongside capacity restored 95. Halving breaking capacity or doubling drag area alone yielded 130. These equivalences demonstrate confounding. They do not identify branching, friction, rupture, fragment fate or buoyancy in the field.

## S36. Field transfer and overlap

We matched 44 two-year pairs (21 BB, 23 SD) in nine sites. All 19 records with both candidate grazers and macroalgae were in BB (five sites). Counts there were 56 Allorchestes angusta, 25 A. lacertosa, 1184 A. valida and zero P. frequens. Only two of 19 passed the strongest-forcing numerical screen. We cannot infer cross-region replication or attribute scars to a particular species.

We predicted changes in scars using ridge regression (penalty 5, train-scaled covariates clipped at ±3, unpenalized intercept, region indicators). Predictors included U1, baseline area, density, macroalgae, epiphytes and scars, log1p feeder abundance and retained exposure, and passage step (zero without initial algae). We added log1p count-weighted exposure after passage, set to zero outside overlap. The stricter baseline also included overlap and its interaction with log1p retained exposure. Site-held-out mean squared error increased in all four one-spacing comparisons on 44 records with this baseline. At strongest forcing it rose from 0.11681 to 0.11748 and from 0.20192 to 0.20263 within the 19. In the latter subset, only amplified waves without background current reduced error slightly, with a negative median slope. Strongest forcing put all 19 above q = 0.5, leaving no binary contrast. These data cannot establish a switch in net plant effect.

[Machine-readable results](../results/paired569.json) include commit and run IDs. In 567, summary rows give scenario, fixed rank, onset, subset or [spacing, speed factor, excess], n, passages, four weights, q and number of record–species cells above half. Scenarios 1, 4, 7, 10 follow table order, with adjacent indices halving or doubling stiffness for animals only. In 569 base rows give n, zero reach, pressure quartiles, passages, q and cells above half after the label. In 568 and 570 CV rows end with baseline and extended errors, folds improved, median added coefficient and positive folds. Empty support cells have undefined shares even when code returns zero. Scripts depend on upstream Actions artifacts. Rebuild expired inputs before rerunning.

[566](https://github.com/zuizui0223/Tampa/actions/runs/52914702256) · [567](https://github.com/zuizui0223/Tampa/actions/runs/52914937710) · [568](https://github.com/zuizui0223/Tampa/actions/runs/52915030118) · [569](https://github.com/zuizui0223/Tampa/actions/runs/52915094612) · [570](https://github.com/zuizui0223/Tampa/actions/runs/52915178305)
