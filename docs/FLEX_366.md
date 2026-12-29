# 366 | When can moving leaves offset a weak grip?

A theoretical screen constrained by two independent artificial vegetation experiments and one independent plant dataset. No animal was present in these flumes. No species-level force, attachment success, field occurrence or dominance was observed here.

![Conditional switch map](../results/map366.svg)

## Empirical checks

1. [Villanueva, Paul & Schlurmann](https://doi.org/10.1038/s41598-023-46612-z), [Hannover SeaArt data](https://doi.org/10.25835/33om1uvt). Data and adaptations of the Hannover data are under [CC BY-NC-SA 4.0](https://creativecommons.org/licenses/by-nc-sa/4.0/). Changes include extraction of MATLAB tables, filtering, summaries and coupling to hypothetical blades. The mats used 25 cm polyamide mimics with EI 800 N mm² (0.0008 N m²). They are distinct from the later virtual blades.
2. 12 wave settings × three mat layouts × four or five vertical positions give 168 runs. Four simultaneous sensors yield 672 slots, 671 reported orbital RMS speeds. The 428 MB velocity archive yielded 532 usable phase profiles (finite, at least 95% of nominal samples at 50 Hz). Peaks are the largest absolute deviation from the cycle mean in the phase average, not instantaneous extremes. One profile and a summary from the same sensor are not independent replications.
3. At ADV4, heights 3.3 and 10.5 cm, match depth, incident height, wave period and elevation to controls. Median by wave after summarizing across heights gives RMS ratios 1.101 for one mat and 0.902 for two. The two-mat ratio falls below one for 10/12 settings. Phase peak ratios are 1.041 and 0.825 (9 settings each). At sensor-height level, two mats give 0.928 (23 pairs) and 0.831 (13). Dividing each ratio by its ADV1 counterpart gives 0.993 (23) and 0.993 (9). Thus neither reductions nor increases can be attributed unambiguously to local damping. Upstream may itself be affected. The depths, heights and periods were not fully crossed.
4. [Luhar & Nepf, Table 1 and Fig. 11](https://arxiv.org/pdf/1510.01237). Manually read symbol centers in the embedded page 26 image resized to width 950 px. Ratio = 10^((237.4−y)/406.8). Approximate median per material and length across eight waves, without assigning overlapping symbols to particular periods. Numerator is measured RMS horizontal blade force. Denominator is a rigid reference calculated using velocimetry. No animal forces or independent rigid-blade observations are inferred. Error bars are not propagated.

| Length (cm) | HDPE observed | HDPE hinge | Foam observed | Foam hinge |
|---:|---:|---:|---:|---:|
|5|1.04|1.02|0.44|0.76|
|10|1.27|0.88|0.22|0.17|
|15|0.55|0.20|0.17|0.18|
|20|0.33|0.17|0.13|0.18|

HDPE EI ≈ 9.92e−5 and foam EI ≈ 5.72e−6 N m² from the reported nominal dimensions and moduli. At 10 cm HDPE (reported Ca 0.24–4), both the first harmonic (0.93) and hinge (0.88) miss the observed increase. Distributed bending, velocity gradients and transient vortex shedding are unresolved. The benchmark rejects quantitative transfer of the amplification boundary.

## Mechanical scenarios

The harmonic check uses a single cantilever shape and equivalent linear drag. Only 86 of 6,106 forcing–blade combinations passed the small excursion and convergence screens. Use the finite rotation model for the exploratory map. It idealizes each blade as a rigid strip on a torsion spring with K=4EI/L (static small-angle tip displacement matched to uniform loading). The restoring torque includes buoyancy. Horizontal water speed is U sin(2πt/T). Integrate normal drag with local relative velocity u cos θ − s θ′, displaced-fluid acceleration and added mass. Four-point Gaussian quadrature, RK4, 12 cycles. Last-cycle endpoint drift in angle and angular speed divided by frequency must have norm <0.01 and maximum absolute angle <90°. This excludes some potentially interesting unsteady motions. Doubling the minimum time steps from 180 to 360 changed peak tip drag ratios by at most 0.00017. This tests discretization only.

The reference animal has projected area 10 mm² and drag coefficient one. Peak load in mN is five times squared peak relative speed in m/s. At distance s along the strip the squared speed is (u cos θ − s θ′)² + (u sin θ)². The animal is passive, fully exposed and does not affect the blade. No acceleration load on the animal, lift, boundary-layer shelter, fatigue, reattachment or grip geometry. Blade drag coefficient two, added mass coefficient one. Grip limits G and 2G are scenarios (G = 0.025, 0.05 or 0.10 mN), not measured force estimates.

* Substitution means weak grip fails on a fixed blade but succeeds on a moving blade and strong grip alone also succeeds on a fixed blade.
* Complement means even strong grip fails on a fixed blade and only strong grip holds on a moving blade. This is a threshold definition, not evidence of biological synergy.
* Amplification is flagged first when tip drag rises by >10%. It is not evidence of resonance or detachment. In the 9,348-case rotation grid all 47 flagged cases remained below 0.021 mN, even below the weakest assumed grip.
* With G=0.05 mN the fixed thresholds 0.100 and 0.1414 m/s follow algebraically from the assumptions. The model determines whether the moving blade crosses them. Changing animal area or grip changes both limits.

## Independent input crossing

Use 71 valid ADV4 near-bottom RMS measurements × √2 as sinusoid amplitudes with their measured periods. Cross with 86 independent-source width/thickness/EI keys from [Vettori & Marjoribanks dataset](https://doi.org/10.5281/zenodo.3755315) as processed in [365](FLEX_365.md). These are repeated plant/segment records from 25 plants, not matched flume specimens. Hold length at 15 cm and neutral buoyancy. Neither the same water parcel nor the same leaf is observed. The 6,106 combinations are deterministic scenarios, not field sample size or probabilities.

At the tip, 4,792 pass. 1,558 substitution, 362 complement, 215 motion sufficient even when strong grip on the fixed blade fails, 1,035 low load, 60 strong grip sufficient, 1,562 both fail. None has >10% amplification. Changing length to 10 or 20 cm or the spring factor to 2 or 8 leaves 2,160 cases admissible in all five runs. Of those, 523 always show substitution and five always require both. Mid-blade the corresponding counts are 390 and zero. Sensitivity is structural. Mode frequency depends on grid weights and chosen grip.

## Reproduction

See [workflow](../.github/workflows/eelgrass366.yml). Download and check source files with 366_extract.py, compile 366_rod.cpp as rod366.so, run 366_modes.py then 366_switch.py. Run 366_map.py for the SVG. Row IDs in rod366.csv are zero-based indices in waves366.csv and data/365/paired.csv. The raw comparison grid and aggregate results are in the Actions artifact. [Switch table](../results/switch366.json).

[Full summary](../results/flume366.json) · [Nonlinear run](https://github.com/zuizui0223/Tampa/actions/runs/52539687728) · [Switch verification](https://github.com/zuizui0223/Tampa/actions/runs/52539828916)
