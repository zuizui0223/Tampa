# Research archive for the eelgrass mechanics project

These working notes preserve the original analysis numbers, diagnostics and exploratory extensions. Numbering is local to the archive. The [mechanics manuscript](manuscript474.md) and [supplement](supplement474.md) are preserved as the earlier reading copy; the canonical interaction paper is now [v637](manuscript_interaction.md), with [Supporting Information](supplement_interaction.md).

## S1. Perturbations

Let θ = 2πt/T, KC = UT/b and Re = Ub/ν with ν = 10⁻⁶ m² s⁻¹. U denotes the nominal orbital amplitude before perturbation. M0 uses blade Cd = 2. M1 uses max[1.95, 10 max(1.7, KC)^(−1/3)] following the KC scaling used in flexible-blade modeling (Luhar & Nepf 2016), with a low-KC cap. M2 multiplies this by [min(10, max(0.1, Re/1000))]^(−0.12). This exponent is an assumed sensitivity. The simulations cannot identify its field value. No corresponding change was made to body drag coefficients.

The horizontal oscillatory velocity is U [sin θ − a cos(2θ)] [1 + s(2z/L − 1)] / √(1 + a²). M0–2 have a = s = 0. M3 uses (0.2, 0), M4 (0, 0.2) and M5 (0.2, 0.2). The time derivative at fixed elevation supplies fluid acceleration. The beam samples local elevation as it moves. Only the waveform factor preserves RMS speed. Shear changes the amplitude experienced by a bent blade. The second harmonic tests crest–trough velocity skewness. It does not span all forms of wave asymmetry. Reference Ca excludes Cd. Neither the effective forcing nor the wet period of each altered stiffness is held invariant. See [implementation](../analysis/physics465.py) and [matched design](../analysis/matched429.py).

## S2. Independent experiments

### Independent graphical check

Jacobsen et al. (2019), DOI [10.1017/jfm.2019.739](https://doi.org/10.1017/jfm.2019.739), [open PDF](https://pure.tudelft.nl/ws/portalfiles/portal/62662649/experimental_investigation_of_the_waveinduced_motion_of_and_force_distribution_along_a_flexible_stem.pdf). Cases a–d are identified by Figure 3 and Tables 2–3. Figure 6 panel 3 supplies approximate excursion ratios for the four highlighted symbols. Multiply by 25 or 87 mm. Figure 7a supplies uncorrected tip phase, water maximum time minus tip maximum time. Numerical values use the final three cycles. Approximate readings are suitable for checking order and scale only.

**Table S1.** Graphical estimate / M0 / M5, using ten modes for predictions.

|Case|Tip range (mm)|Phase (degrees)|Horizontal drag (mN)|
|---|---:|---:|---:|
|a|102.5 / 87.3 / 88.8|-9.0 / 19.7 / 9.2|14.7 / 5.9 / 11.8|
|b|182.7 / 273.5 / 284.1|7.0 / 20.9 / 17.1|—|
|c|35.0 / 15.7 / 30.3|79.0 / 76.1 / 53.4|26.8 / 13.5 / 30.0|
|d|143.5 / 83.6 / 102.3|29.0 / 66.8 / 53.9|—|

For Figures 14 and 15 use the full published pages 1059 and 1060 at 987 × 1401 pixels. Run [digitization](../analysis/digitize_jacobsen.py) with the two PNG paths in that order. Match each pixel to its own vertical color scale. Subtract signed inertia from total forcing and multiply the depth mean by 0.30 m, treating vertical position as projected length. Average absolute peak estimates over four near-cycle windows. Trimming six additional boundary pixels changes the flexible estimate from 14.7 to 16.3 mN and the stiffer estimate from 26.8 to 26.6 mN. This approximation ignores exact arclength, projection and near-tip masking. Published force fields were inferred from motion. They are not direct load-cell observations. Stem materials are polystyrene and ABS. This is a mechanics benchmark, not validation on living eelgrass. The imposed second harmonic does not reconstruct the individual published waves.

### Scaled meadow

[Vettori 2025](https://doi.org/10.5281/zenodo.14712025), CC BY 4.0. The checksum-verified Data.zip yielded 324 rows. The [height analysis](../analysis/meadow472.py) returned 309 complete, solvable rows common to all specifications. We used mean above-canopy longitudinal speed as a uniform current and solved ω² = gk tanh(kh) for wavenumber. Wave velocity amplitude at 55 mm above the bed was aω cosh(0.055k)/sinh(kh), with a here denoting gauge amplitude. The effective blade was 90 × 2 × 0.09 mm with density 920 kg m⁻³ and reported plant rigidity 1.24 × 10⁻⁷ N m². We added 10 mm for the dowel to mean vertical projection over three cycles. A single effective blade approximates the four-blade mimic. Canopy density, wake interactions and turbulence remain unresolved. This comparison evaluates height as a proxy for reconfiguration, without attempting to reproduce wave attenuation. Mean signed error changed from +2.44 to −0.55 mm. The 309 rows share an experimental design and are not independent study replicates.

### Single-leaf sensor

[Zhang & Nepf 2024](https://doi.org/10.5194/essd-16-1047-2024), Fig. 2 and Table 1. We checked the Figshare MD5 of SMCW.nc (57,391 variables). Of five leaf force keys with Fmax in the reduced archive, two met the matching and velocity-profile requirements in [force473.py](../analysis/force473.py). Both use 0.45 m depth and 2.01 s period. We used the first horizontal velocity column, resampled each cycle to 402 phase points, sorted elevations and interpolated the mean and first three complex harmonics over 21 heights from 45 to 145 mm. Bulk U equals the norm of the vertically averaged harmonic amplitudes. The measured-profile substitution replaces the prescribed waveform and shear with those harmonics and their time derivatives.

We modeled a 100 × 3 × 0.12 mm leaf with density 1350 kg m⁻³ and E = 4.8 GPa. The sensor comparison uses maximum absolute phase-averaged force against the mean of three cycle maxima of absolute horizontal fluid force less blade inertia. The 45 mm support contributes no drag in this calculation. A sensor peak may include support-related effects. The full plant, live plant and stem-only records were excluded. Both non-neutral laboratory checks include buoyancy and weight work in the numerical energy audit. All matched heights and sensor cases passed the cycle and energy limits with zero contact. Laboratory runs do not have the three-resolution requirement of the paired field geometries.

**Table S2.** Peak horizontal force (mN). The last column uses measured profiles with the M5 coefficient.

|Case|Sensor|M0|M5|Profile|
|---|---:|---:|---:|---:|
|h45_f05_W1|1.412|0.367|0.446|0.513|
|h45_f05_W5|9.346|3.608|2.994|3.444|

## S3. Screening

**Table S3.** Each cell reports counts at Ca 426 / 500. The first failed check terminates a pair. Contact counts therefore cover only cases reaching that check. All other excluded cases failed a sign check. Repeated geometries cannot be counted as independent trials.

|Model|Mean passes|All six|Contact exclusion|Sign exclusion|
|---|---:|---:|---:|---:|
|M0|16 / 34|13 / 29|0 / 2|162 / 142|
|M1|14 / 34|13 / 29|0 / 2|164 / 142|
|M2|17 / 34|14 / 28|0 / 2|161 / 142|
|M3|3 / 8|0 / 3|9 / 25|166 / 145|
|M4|1 / 10|0 / 9|0 / 0|177 / 168|
|M5|0 / 6|0 / 4|0 / 3|178 / 169|

## S4. Field design

Ampithoe lacertosa, A. valida, Aoroides columbiae, Grandidierella japonica, Ischyrocerus anguipes and Podocerus fulanus. Genus-only records were not reassigned. See [survey provenance](../docs/FIELD_392_393.md), [holding model](../docs/LARGE_DEFLECTION_405_409.md) and [hourly load definitions](../docs/REPEATED_457.md). We averaged separate predictions over 36 grip and support assumptions for the holding adjustment. The term is the log difference between effective area and geometrically feasible area, added alongside ordinary log area. Weekly holding compounds the simulated probability of remaining attached under repeated redistribution. For each posture the required holding force is the larger of drag and twice the absolute moment divided by support spacing. We integrated passing positions relative to geometrically feasible positions and multiplied the bin fractions raised to their hour counts (70, 56, 12, 2). The adjustment uses log(1 + area) in both terms. This repeated-redistribution index assumes independent opportunities to occupy feasible positions. No measured survival or grip data enter the response. The ridge penalty is 5 throughout. No field covariate is used to estimate the Re exponent. The 140-hour mask is inherited from the aligned exposure series. Only wave forcing enters the revised holding model. Peak and duration alternatives in the earlier comparison were not refitted here.

**Table S4.** Balanced MSE under M5, with percentage gain over the area model.

|Target|Holdout|Taxon|Environment + area|With holding|Gain (%)|
|---|---|---:|---:|---:|---:|
|seen|region|0.146709|0.190947|0.180426|5.51|
|seen|site|0.126153|0.138144|0.132188|4.31|
|share|region|0.039392|0.040785|0.039678|2.71|
|share|site|0.036576|0.035766|0.034533|3.45|

## S5. Reproduction

[Results](../results/wave474.json) contain one object per mode. Pass rows give zero-based index, treatment (2 or 3), status, four signed changes and number of qualifying taxa. Meadow arrays contain matched and quality-filtered n, absolute and signed error in mm. The first three MAEs are tip travel, phase and reconstructed drag. The last two are sensor force under prescribed and measured flow. Field rows contain mode, target, holdout, averaging group, full target sample size and MSEs. Run python paper/figures474.py from eelgrass-mechanics to rebuild all figures. Logs marked R465, R466, R469, R472 and R473 contain the underlying numerical comparisons. Build 471 after 467 and update the download run IDs when artifacts expire. The 472 and 473 workflows patch energy accounting before compilation. The field material is neutrally buoyant.

[464](https://github.com/zuizui0223/Tampa/actions/runs/52756200112) · [465](https://github.com/zuizui0223/Tampa/actions/runs/52756313961) · [466](https://github.com/zuizui0223/Tampa/actions/runs/52756349488) · [467](https://github.com/zuizui0223/Tampa/actions/runs/52756393769) · [468](https://github.com/zuizui0223/Tampa/actions/runs/52756468197) · [469](https://github.com/zuizui0223/Tampa/actions/runs/52756539033) · [470](https://github.com/zuizui0223/Tampa/actions/runs/52756644216) · [471](https://github.com/zuizui0223/Tampa/actions/runs/52756783676) · [472](https://github.com/zuizui0223/Tampa/actions/runs/52757557694) · [473](https://github.com/zuizui0223/Tampa/actions/runs/52757562141)

### Earlier contact intervention and window alignment

458 harmonizes taxa and scoring while retaining the legacy exposure windows. 463 uses exactly 140 common hours per transect. The 409 calculation uses four representative speed bins (70, 56, 12, 2 hours). The 457 calculation uses individual hours. Both have wave-only versions. PeakC and timeC additionally include a 10% aligned offshore current where available and valid. Rebuild artifact metric454.npz following [the upstream workflow](../docs/REPEATED_457.md) if expired. The 459 analysis had four failed partitions from concurrent datetime lookup. 462 replaces these using integer hour offsets. For a new run use bed462.py across indices 0–15. Combine using unique transect and hour keys. Paired output compares 7/600/12 with 8/1200/24. The 446 label used higher resolution and can differ. Signs are soft relative to stiff at the second resolution. Limitations include 264 unconstrained runs with below-bed motion among 353 contact comparisons.

[Paired contact results](../results/bed459paired.csv) · [Numerical results](../results/summary463.json)


Actions runs [458](https://github.com/zuizui0223/Tampa/actions/runs/52744834705) · [459](https://github.com/zuizui0223/Tampa/actions/runs/52745151348) · [462](https://github.com/zuizui0223/Tampa/actions/runs/52745386676) · [460](https://github.com/zuizui0223/Tampa/actions/runs/52745199778) · [461](https://github.com/zuizui0223/Tampa/actions/runs/52745501889) · [463](https://github.com/zuizui0223/Tampa/actions/runs/52745717697)


[Sections S6–S8 and Figure S5. Biotic interactions, grazing and temporal direction](biotic481.md)

[Sections S9–S12 and Figure S6. Independent experiments, feeding and host performance](switch491.md)


[Sections S13–S15 and Figure S7. Selective retention of feeding roles](select495.md)


[Sections S16–S18 and Figure S8. Food choice and annual responses](feeding505.md)


[Sections S19–S21 and Figure S9. Grazing through time and cumulative exposure](time516.md)


[Sections S22–S24 and Figure S10. Resource history and grazing scars](history530.md)

[Sections S25–S27 and Figure S11. Community change, potential sources and habitat persistence](history539.md)

[Sections S28–S30 and Figure S12. Raft transport, capture and subsequent herbivory](transport555.md)

[Sections S31–S33 and Figure S13. Residence times and the sign of grazing effects](duration565.md)

[Sections S34–S36 and Figure S14. Algal passage and grazer retention under shared flow](paired569.md)

[Sections S37–S39 and Figure S15. Wave reversal, interception and search](burst574.md)

[Sections S40–S42 and Figure S16. Mechanical reserve and continuous activity windows](window578.md)

[Sections S43–S45 and Figure S17. Fixed-time tests of activity interruption](fragment580.md)

[Sections S46–S48 and Figures S18–S19. Measured velocity profiles and paired rigid–flexible comparisons](waves592.md)

[Sections S49–S51 and Figure S20. Velocity distribution and temporal order](matched601.md)

