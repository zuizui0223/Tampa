# 360 | Do density × epiphyte interactions reverse across spatial scales?

Run OPENBLAS_NUM_THREADS=1 python analysis/360_conditions.py from the repository root with the versions in eelgrass360.yml. Inputs and survey screening follow 359. See results/conditions360.json and results/traits360.csv.

## Species evidence

16 builders from stage 356. Food is a nonexclusive summary, with original ZEN, Best, 352–355 records retained. Literature additions in data/360/evidence.csv supplement those fields. In particular Grandidierella japonica can filter feed even though the original suspension column is missing. Never recode a missing value as absence. Material is known for 10, attachment context for 8, food for 15. The reported context describes observations, sometimes in aquaria, and does not establish obligate use or portability. Particles include mud, sand and debris. Blade includes mixed nest use. Flexible taxa can use both surface and sediment. Aoroides columbiae is unassigned for attachment because of uncertain historical identification.

[Cadien, NE Pacific Aoroidea, pp. 2–4](https://scamit.org/tools/toolbox-new/ARTHROPODA/Subphylum%20Crustacea/Class%20Malacostraca/Subclass%20Eumalacostraca/Superorder%20Peracarida/Order%20Amphipoda/-OTHER%20USEFUL%20TOOLS/NEP%20Amphipod%20Reviews/Amphipoda%20of%20the%20NEP%20Aoroidea.pdf#page=3) covers Lembos, Microdeutopus, Aoroides and Grandidierella. Food mode evidence includes [G. japonica](https://cir.nii.ac.jp/crid/1390293710917912704) and [M. insidiosum](https://www.ismar.cnr.it/wp-content/uploads/2022/11/rapporto-tecnico-01-ismar-cnr.pdf#page=29). [Crangon diets](https://oup.silverchair-cdn.com/article-minimal/2328044) motivate only a co-occurrence sensitivity.

## Interpretation

Conditional dominance is log2 mean abundance per present builder divided by mean abundance per present nonbuilder on the log ratio scale. Both groups must occur. Sum sensitivity uses guild totals. Species models compare each present builder with the reference mean and include species-specific strata. No inference on occurrence or absolute survival.

Within NE Pacific site × year × tidal height and between site averages within region use the same eligible transects, with fixed intercepts removed at each level. Means of transformed variables precede between-site products. A density doubling × one transect SD of epiphytes is evaluated at mean log(1 + macroalgal wet mass) and its transect quartiles. Quartiles are reference values, not splits and can extend beyond site mean support. Include all lower orders plus binary Crangon detection. Local sensitivity uses within-stratum deviations and cross-level density and epiphyte terms. Delete sites jointly for jackknife errors, t intervals with n sites minus one df. Missing coefficient or interval indicates insufficient support or rank. Exploratory p values unadjusted.

| NE Pacific contrast at mean transformed mass | Within | Between | Difference (95% CI) | p |
|---|---:|---:|---:|---:|
| Guild, 21 sites | 0.54 | −6.05 | 6.59 (0.10 to 13.08) | .047 |
| Species, 20 sites | 0.54 | −2.70 | 3.24 (−3.61 to 10.09) | .335 |
| Guild, local deviations | 1.66 | −6.05 | 7.72 (−3.15 to 18.58) | .154 |
| Guild, additive macroalgae | 0.51 | 0.55 | −0.05 (−6.54 to 6.45) | .988 |

The two guild slopes separately overlap zero. At 0 and 13.13 g mean quadrat wet mass, differences are 7.38 and 5.89. The change per log unit is −0.56 (−4.83 to 3.70), p=.786. Only 3 of 158 matched transects have either shrimp. Exclusion and rematching gives 153 transects, difference 6.33. No local predation gradient can be inferred.

ZEN covers 21 complete guild sites across four coasts. Site means only. Tether removal proportion modifies the between-site interaction by 10.43 (−25.84 to 46.69), p=.555 with macroalgae adjusted. Macroalgal moderation with removal adjusted gives −0.77, p=.514. Models are separate due to limited site replication. No second within-site replication.

Joint species models code macroalgal feeding, blade construction, and capacity for surface attachment including flexible taxa. With 4 NE Pacific and 6 ZEN eligible species the 14-column design has ranks 11 within and 10 between in NE Pacific, 11 between in ZEN. Effects cannot be separated. NE Pacific blade estimates reproduce A. lacertosa alone. Group subsets can overlap. The apparent reversal is sensitive to model specification and does not establish a switch threshold or causal mechanism.
