# 376 | From blade phase to finite-body torque

![Phase and mechanical access](../results/mechanics376.svg)

The minimum near three quarters of the blade occurs where horizontal amplitude and timing nearly match the water. The mechanical area accessible to a longer animal depends strongly on how its force capacity increases with size. All estimates are conditional simulations. No animal retention or area use was measured.

## Flow decomposition

The 296 rows in data/376/keys.csv are the common retained subset of 688 [v375](POSITION_375.md) cases, 86 geometry records on 25 plants crossed with eight wave settings. Recompute the seven-mode trajectories (600 samples in the final cycle) at 101 positions. Check the drag minimum against every v375 key. Uniform horizontal sinusoidal forcing is imposed. Direction, density, boundary conditions and exclusions follow v374–375. The unresolved artificial-blade force amplification remains a limitation.

Normalize by water velocity amplitude U. Write the horizontal blade velocity as A sin(ωt) + B cos(ωt) + e with first-harmonic amplitude H and lag φ. The cycle mean of squared relative speed divided by U² is exactly

(1−H)²/2 + H(1−cos φ) + mean(e²) + mean(v_vertical²).

The code verifies closure. Negative lag is a lead. The zero-amplitude base has no meaningful phase. From 50% to 75% the ensemble mean reduction is 0.08035. Amplitude contributes +0.02164, phase +0.06487, horizontal residual +0.00216 and vertical motion −0.00832. From 100% to 75% the reduction is 0.15693 with respective contributions 0.08564, 0.04722, 0.00395 and 0.02012. These are changes in mean square, not a partition of the peak. Median minimizers are 69% for amplitude error alone, 75% for horizontal fundamental mismatch, 75% for full mean square and 74% for peak drag. Median of the minimum is not necessarily the minimum of the median profile.

## Animal data and assumptions

* [Hemiaegina minuta, UKMMZ-1457/1458](https://www.researchgate.net/publication/394411071_NEW_RECORD_OF_Hemiaegina_minuta_MAYER_1890_AMPHIPODA_SENTICAUDATA_CAPRELLIDAE_FROM_SULTAN_ISKANDAR_MARINE_PARK_MALAYSIA) supplies body and V–VII segment lengths in mm.
* [Caprella danilevskii, male mean](https://drs.nio.res.in/drs/bitstream/handle/2264/8870/Ind_J_Geo-Mar_Sci_51_33a.pdf?sequence=1) supplies length only. The segment fractions are borrowed from male C. aino.
* [C. aino](https://doi.org/10.47853/FAS.2023.e38) supplies male and female lengths and pereonite ratios. Assume I–VII occupy 90% of body length. [C. carinata](https://www.accesson.kr/jsr/assets/pdf/55611/journal-14-2-200.pdf) supplies male length and II–VII ratios. Assume those segments occupy 80%.
* [Takeuchi & Hirano 1995](https://doi.org/10.1163/193724095X00497) reported mainly upright H. minuta and parallel C. danilevskii in Japanese Sargassum. These categories are transferred across populations and substrates. Both poses are simulated for all taxa. Exact angles, contact points, grip strength and foot spacing on eelgrass are unknown. The two remaining species have no assigned preferred posture here.

A straight body pivots at the mean of the V–VII segment centers, taking the V–VII center separation as an effective support span even in the upright scenario. Feet can extend from the body. No measured foot placement is implied. The body axis rotates with the local tangent plus 0°, 45° or 90°. At longitudinal offset x the relative normal velocity is the pivot-relative normal component minus x times local angular speed. Integrate signed quadratic normal drag and its first moment exactly across the body, splitting where velocity changes sign. Axial drag acts through the axis with coefficient 0.15 relative to normal. Assume width 0.1 length, normal coefficient 1. This is a one-way drag model without animal inertia, lift, three-dimensional orientation, flexion, blade contact feedback or shelter. The 200 time points used for force maxima were compared against 600 in every tenth case.

At each anchor require peak resultant ≤ G and peak torque ≤ G × span/2. This is a simplified pair of independent limits. G = 0.05 mN is illustrative. Include projected body length and effective support span along the blade within the endpoints. Integrate allowable anchor positions with trapezoid weights times measured width on one face of a uniform 150 mm blade. Lateral overhang is permitted. This measures potentially usable anchor area, not the footprint or number of animals. Average fractions and mm² separately over the selected scenarios. Standardized bodies have pivot 17% from the rear and span 20% of length. Grip sensitivity includes half/double G and length or length-squared scaling around 10 mm. The focal species rows are scenarios for published specimens or means, not population estimates. Under geometric similarity drag scales approximately with length squared and torque with length cubed before angular velocity effects. A strong size gradient at constant G is partly built into this design.

## Reproduction

[Actions run](https://github.com/zuizui0223/Tampa/actions/runs/52659177570) regenerates velocities, verifies minima, checks decomposition and tests constant-flow forces and lever arms. The artifact contains body376.npz and model/phase/area tables. Run analysis/location_376.py and analysis/plot_376.py from the output directory to regenerate the local location summary and graphic. See [areas](../results/area376.csv), [profiles](../results/phase376.csv), [locations](../results/location376.csv) and [scenarios](../data/376/body.csv). F75 and M75 are median peak mN and mN mm at 75%. The location diagnostic minimizes the larger of force and moment divided by half the support span.