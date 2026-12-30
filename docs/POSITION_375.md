# 375 | Where is the local load minimum?

![Location of low load](../results/profile375.svg)

The three positions in [v374](BEAM_374.md) missed the low-load region near three-quarters of blade length. In 296 common admissible scenarios the median drag minimum lies at 74% of arclength from the base (10th–90th percentiles 58.5–78%). The continuous blade is sampled at 101 evenly spaced points via linear interpolation of nodal velocities and accelerations. This is a reporting grid. The solver retains 40 or 56 segments. For 295/296 cases the two resolutions agree on peak drag minimum location within five percentage points. Every v374 drag location was checked numerically at both resolutions. A median taken after aggregating by plant also gives 74%.

## Definitions

Use the same 688 wave × measured leaf combinations and inherited assumptions as v374, including length 15 cm. Of these 392 fail at least one resolution check. Counts among the remaining cases describe a selected simulation grid with repeated plant records and unequal wave coverage. None are field observations of animal position. The unresolved HDPE force amplification mismatch in v374 still applies.

The hypothetical animal has area 10 mm² and drag coefficient one. In mN, the vector load is 5 |r| r + 0.001 m (a_water − a_leaf), with r the water velocity relative to the blade, SI accelerations, and m an effective mass in mg. Neutral buoyancy is assumed and m includes added mass. The mass values are scenarios. Peak is the maximum vector norm over the last cycle. RMS and fourth-power equivalent loads use the square root of mean squared norm and fourth root of mean fourth power. These indicate repeated loading under stationary waves. No fatigue curve, damage accumulation or time to failure is estimated. The low-load width is the contiguous span around the grid minimum within 10% of that minimum. Its definition is not a measured attachment threshold.

| Metric | Median minimum position | Median low-load width |
|---|---:|---:|
| Drag | 74% | 4% |
| Peak, 3 mg | 74% | 4% |
| Peak, 15 mg | 74% | 6% |
| Peak, 45 mg | 73% | 6% |
| RMS, 15 mg | 75% | 6% |
| Fourth-power equivalent, 15 mg | 74.5% | 6% |

At a fixed 75% position, drag is below the midpoint value in 266/296 cases and within 10% of the individual minimum in 181/296. With 15 mg these become 267 and 218. The median ratios to midpoint load are 0.176 and 0.278. At an illustrative 0.05 mN threshold, drag exceedances at 50% and 75% number 52 and 47. Choosing each case's own lowest point gives 43. For 15 mg the counts are 54, 47 and 44. A lower relative load does not necessarily cross a grip threshold. The 75% comparison was selected after viewing the profile.

## Forcing and sensitivity

At period 2 s, for the same records valid at both 0.05 and 0.101 m/s the drag minimum shifts toward the base by a median 5 percentage points (36 pairs). At 0.05 versus 0.206 m/s the shift is 13 points (17 pairs). This does not generalize to every period. A supplementary grid crosses five EI quantiles, four velocity amplitudes and six periods at median width and thickness. Only 59/120 cases pass both screens. Holding other variables fixed, just six pairs span 1.1 to 5 s, five span 0.05 to 0.2 m/s and four span the lowest and highest EI. Signs differ in each contrast. Inadmissible grid rows must be filtered by both flags.

## Reproduction

[Actions](https://github.com/zuizui0223/Tampa/actions/runs/52657630000) runs analysis/375_beam.cpp and analysis/375_test.py. The artifact contains summary375.json, positions375.csv and two compressed profile arrays. In each npz, P has axes case × metric × arclength, and valid marks eligible cases. Metrics in order are drag, peak at 3, 15 and 45 mg, RMS and fourth-power equivalent at 15 mg. Percentile triplets in the summary are 10th, 50th and 90th. Exceedances are at quarter, middle, tip and adaptive minimum. Local supplementary runs use python analysis/375_profile.py with the two arrays and python analysis/375_factorial.py with the compiled beam375 executable. The latter grid contains additional hypothetical waves. Results and scripts are archived on the analysis branch.