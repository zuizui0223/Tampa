# Supplementary methods and audit

### Independent graphical check

Jacobsen et al. (2019), DOI [10.1017/jfm.2019.739](https://doi.org/10.1017/jfm.2019.739), [open PDF](https://pure.tudelft.nl/ws/portalfiles/portal/62662649/experimental_investigation_of_the_waveinduced_motion_of_and_force_distribution_along_a_flexible_stem.pdf). Cases a–d are identified by Figure 3 and Tables 2–3. Figure 6 panel 3 supplies approximate excursion ratios for the four highlighted symbols. Multiply by 25 or 87 mm. Figure 7a supplies uncorrected tip phase, water maximum time minus tip maximum time. Numerical values use the final three cycles. Approximate readings are suitable for checking order and scale only.

|Mimic, T|Tip range, mm (published / predicted)|Phase, degrees (published / predicted)|Horizontal drag proxy, mN (reconstructed / predicted)|
|---|---:|---:|---:|
|2, 2 s|103 / 87|−9 / 20|15 / 5.9|
|2, 3 s|183 / 274|7 / 21|—|
|3, 2 s|35 / 16|79 / 76|27 / 13.5|
|3, 3 s|144 / 84|29 / 67|—|

For Figures 14 and 15 use the full published pages 1059 and 1060 at 987 × 1401 pixels. Run [digitization](../analysis/digitize_jacobsen.py) with the two PNG paths in that order. Match each pixel to its own vertical color scale. Subtract signed inertia from total forcing and multiply the depth mean by 0.30 m, treating vertical position as projected length. Average absolute peak estimates over four near-cycle windows. Trimming six additional boundary pixels changes the flexible estimate from 14.7 to 16.3 mN and the stiffer estimate from 26.8 to 26.6 mN. This approximation ignores exact arclength, projection and near-tip masking. Published force fields were inferred from motion. They are not direct load-cell observations. Stem materials are polystyrene and ABS. This is a mechanics benchmark, not validation on living eelgrass. The model also omits the measured asymmetry of the longer wave.

### Field design

Ampithoe lacertosa, A. valida, Aoroides columbiae, Grandidierella japonica, Ischyrocerus anguipes and Podocerus fulanus. Genus-only records were not reassigned. See [survey provenance](../docs/FIELD_392_393.md), [holding model](../docs/LARGE_DEFLECTION_405_409.md) and [hourly load definitions](../docs/REPEATED_457.md). We averaged separate predictions over 36 grip and support assumptions for the holding adjustment. The term is the log difference between effective area and geometrically feasible area, added alongside ordinary log area. Weekly holding compounds the simulated probability of remaining attached under repeated redistribution. Recapture adds encounters with another shoot. The alternative predictors are maximum drag, or cumulative high-load hours plus the longest subsequent low-load run. The reference speed of 0.03 m/s is a sensitivity assumption. All fits use penalty 5. The comparisons harmonize evaluation and time coverage, retaining distinct material, discretization and biological assumptions of the two model families. They do not isolate the causal effect of any single parameter.

### Reproduction

458 harmonizes taxa and scoring while retaining the legacy exposure windows. 463 uses exactly 140 common hours per transect. The 409 calculation uses four representative speed bins (70, 56, 12, 2 hours). The 457 calculation uses individual hours. Both have wave-only versions. PeakC and timeC additionally include a 10% aligned offshore current where available and valid. Rebuild artifact metric454.npz following [the upstream workflow](../docs/REPEATED_457.md) if expired. The 459 analysis had four failed partitions from concurrent datetime lookup. 462 replaces these using integer hour offsets. For a new run use bed462.py across indices 0–15. Combine using unique transect and hour keys. Paired output compares 7/600/12 with 8/1200/24. The 446 label used higher resolution and can differ. Signs are soft relative to stiff at the second resolution. Limitations include 264 unconstrained runs with below-bed motion among 353 contact comparisons.

[Paired contact results](../results/bed459paired.csv) · [Numerical results](../results/summary463.json)


Actions runs [458](https://github.com/zuizui0223/Tampa/actions/runs/52744834705) · [459](https://github.com/zuizui0223/Tampa/actions/runs/52745151348) · [462](https://github.com/zuizui0223/Tampa/actions/runs/52745386676) · [460](https://github.com/zuizui0223/Tampa/actions/runs/52745199778) · [461](https://github.com/zuizui0223/Tampa/actions/runs/52745501889) · [463](https://github.com/zuizui0223/Tampa/actions/runs/52745717697)
