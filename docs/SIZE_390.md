# Body length, delivery and mechanical access

[390 run](https://github.com/zuizui0223/Tampa/actions/runs/52678843294) · [391 run](https://github.com/zuizui0223/Tampa/actions/runs/52679131064) · [size results](../results/size390.json) · [balance results](../results/balance391.json)

![Conditional flow responses](size390.svg)

## Paired comparison

Hold the C. penantis drawing-based support geometry constant across hypothetical lengths 3–40 mm in 1 mm steps. An added anterior contact at 85% is assumed. Average the two parallel orientations. Mechanical access requires body fit on the 150 mm blade, peak force within total grip G and moment within G times half the support span. G = 0.05 (L/10)^beta mN with L in mm unless varied. Grip and posture are scenarios. The 30 mm extrapolation does not establish a natural size for this species.

For each of ten blade sections multiply the accessible fraction A by first-contact water volume H and sum. H counts each particle once per cycle, averaged over two starting phases. Uniform concentration, geometric intersections, no local flow diversion or retention model. Average matched blades within plant, then plants equally. Baseline 2 s, 5.0 to 15.4 cm/s, 29 blades on 17 plants, 1 mm/s settling. No demographic data enter this calculation.

At beta 1 the first negative change occurs at 19 mm (+0.229 at 18, −0.014 at 19). All 2,000 plant resamples have one positive-to-negative switch, central 95% 18–21 mm, conditional on assumptions. With beta 0, 1.5, 2 the corresponding results are 14, 35 and no downward switch. Only 1,794 resamples yield a unique switch for 1.5. At beta 3 the response switches upward from 5 to 6 mm. Halving/doubling reference grip gives 10/38 mm. Removing footprint gives 18 mm. Holding short span at 20% and moving its midpoint from 50% to 15% shifts 19 to 6 mm. The second drawing geometry gives 19 mm under the same anterior contact assumption.

At beta 1 the other paired comparisons give 25 and 19 mm for 2 s (5 to 10.1 and 20.6 cm/s), 8 mm for 1.4 s (8.9 to 16.7), 13 mm for 1.1 s (6.6 to 12.8). Different speeds and plant subsets preclude attributing these differences to period alone. The shortest period contains just two plants.

## Why the response changes sign

391 uses all 600 load time steps instead of every third. The exact symmetric decomposition is mean(A) dot change(H) plus change(A) dot mean(H), with means across speeds per blade and section. It shares the interaction equally. These are descriptive model contributions in mL per cycle.

| Length | Low | High | Encounter | Access | Net | Decreases |
|---|---:|---:|---:|---:|---:|---:|
|13|8.281|10.476|9.306|−7.112|2.195|0/17|
|30|6.790|5.091|6.457|−8.156|−1.699|15/17|

About 73% of the net contrast comes from the smaller gain in accessible encounters at 30 mm. Both components depend on both physical fields. This percentage is specific to this allocation rule.

For neutrally buoyant particles, changing the horizontal displacement multiplier to 1 − exp(−height/d) for d = 15 and 50 mm shifts the downward switch from 19 to 22 mm and then removes it over the grid. At 30 mm net change goes from −1.822 to −1.226 to +1.352. Only particle paths change. Leaf motion and loads remain fixed, so this isolates sensitivity to particle delivery and cannot establish a coupled boundary-layer effect.

## Field evidence boundary

[Vertical diatom survey](https://doi.org/10.1016/j.aquabot.2021.103466) reports 0.24–2.10 mg per g across eight 5 cm canopy layers in Zostera noltii. Vertical height differs from distance along a moving blade, and standing biomass differs from first encounters. Do not fit the profile to those values. Direct paired length–grip records and same-site animal positions with flow are still needed for ecological validation. Neither beta nor field occupancy or dominance was estimated by these runs.
