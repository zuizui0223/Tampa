# 362 | Do dense, epiphyte-rich beds favor nonbuilders?

## Finding

The clearest association is a higher fraction of transects with nonbuilders across NE Pacific beds, concentrated in Caprella. The ZEN site survey instead shows greater richness and numbers of nonbuilders. A lower builder share remains uncertain in both surveys. No consistent positive density × epiphyte synergy or causal release from habitat constraints is established.

## Data and estimands

Run analysis/362_release.py followed by analysis/362_species.py with the workflow versions. The latter reads the committed results/release362.json. Data assembly and species decisions follow 349–361. NE Pacific sources are the pinned EelgrassEpifaunaDisease and Epifauna-group tables in 349. ZEN site and community data are from Collin Gross and collaborators, [Gross et al.](https://doi.org/10.1098/rspb.2021.1762) and [data](https://doi.org/10.5683/SP3/L2KWCQ). The site matrix aggregates survey counts. Leaf epiphytes are measured per leaf area in NE Pacific and per eelgrass dry mass in ZEN. Do not compare absolute counts between surveys.

- NE Pacific includes 473 complete positive-density transects with two sampled quadrats each, 165 site-year-tide strata, 32 sites, six regions, eight nonbuilders and ten builders observed. Within-stratum comparisons use fixed intercepts for each stratum. Between-site comparisons use site means and fixed regional intercepts. The two levels share sites. 
- ZEN has complete habitat and predation measures at 33 of 42 sites across four coasts, with 37 nonbuilders and 19 builders. Only among-site contrasts are possible. Fixed coast intercepts account for broad differences.
- All models in the observed comparison adjust for log1p macroalgae and a predator covariate. In NE Pacific only 13 transects had either Crangon species. This is a co-detection indicator. ZEN uses the observed proportion of tethered amphipods removed. Neither measures species-specific mortality.
- Detection means at least one recorded member. Richness counts classified species. Totals are log2(1 + guild count). Advantage is builder minus nonbuilder transformed total. Fraction is the actual builder share among classified individuals where either guild occurs, averaged across eligible transects for NE Pacific sites. Positive-only analyses and conditional mean per present species comparisons are reported separately. Unclassified taxa are omitted.

## Evidence in observed combinations

To avoid extrapolating to poorly sampled combinations, use within-stratum and within-region medians as descriptive cutoffs after inspecting continuous model support. H denotes strictly above median, L includes ties. Density comes first. Site categories use arithmetic site means of raw density and epiphytes. NE Pacific HH/LL groups contain 40/221 transects and 7/11 sites. ZEN has 8/11 sites. Presence and share models are linear probability contrasts. Estimates below are adjusted HH minus LL with approximate site jackknife 95% intervals. Cutoffs and transformations are held fixed on deletion. Comparisons are exploratory without multiplicity correction.

| Outcome | NE Pacific within | NE Pacific between | ZEN between |
|---|---:|---:|---:|
| Nonbuilder detection, percentage points | −1.8 [−12.8,9.1] | 27.0 [6.1,47.9] | 2.4 [−9.4,14.1] |
| Nonbuilder richness | −0.055 [−0.190,0.080] | 0.407 [−0.002,0.816] | 1.878 [0.351,3.405] |
| Nonbuilder log total | −0.144 [−0.602,0.314] | 1.044 [−0.673,2.762] | 2.327 [0.345,4.310] |
| Builder share, percentage points | −1.7 [−10.3,7.0] | −7.2 [−28.0,13.7] | −17.8 [−62.7,27.0] |

The paired detection difference (within minus between) is −28.8 points [−51.7,−5.9]. Each single-region omission leaves the among-site detection estimate positive (18.5 to 38.8 points). Excluding Caprella gives −0.1 points [−17.1,16.9]. C. laeviuscula and C. californica contribute 0.253 and 0.161 to the richness contrast. Their separate intervals overlap zero. ZEN nonbuilder log total excluding Caprella is 2.595 [0.388,4.803]. HH minus LL tests combined habitat contrast. DID = HH − HL − LH + LL tests synergy. These are distinct. No observed DID for nonbuilder detection, richness or advantage excludes zero.

## Continuous checks

The continuous panel retains 389 transects in 31 sites with within-block variation in both variables and regional replication. Density is log2, epiphytes log1p relative to the median positive value. The main fit includes their product with additive macroalgae and predation. A positive among-site interaction in nonbuilder totals weakens with raw epiphytes, macroalgal moderation or Caprella exclusion. Only 4 NE Pacific transects and 1 ZEN site reach both upper quartiles and no NE Pacific site falls in both lower quartiles on this panel. The within and between quartiles differ. Compare slopes using gap.xe in the respective outcome object, not a subtraction of those different quartile contrasts. The common variant reproduces the v361 conditional interaction difference of 6.58335 after restoring original epiphyte scaling. It conditions on both groups occurring and cannot test absence.

In results/release362.json estimated contrasts are [estimate, lower, upper] or a single estimate if a deletion is rank deficient. results/species362.json adds minimum and maximum leave-region-out estimates and the number of estimable omissions. Species coefficients sum to the observed richness contrast. Occurrence can reflect detection, immigration or local survival. These observational data do not measure the constraint itself.
