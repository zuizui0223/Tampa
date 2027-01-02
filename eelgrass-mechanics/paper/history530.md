# Resource history and subsequent grazing scars

## S22. Matched transects and independent tanks

Twenty DataCite searches yielded 628 unique dataset DOIs after pagination and deduplication ([catalogue](https://github.com/zuizui0223/Tampa/actions/runs/52898833280)). The six keyword groups screened metadata only. Of 628 records, 38 matched at least three groups, including occurrence downloads. These counts do not measure replication.

We joined [Aoki et al.](https://www.cs.cornell.edu/gomes/pdf/2025_aoki_ecology_seagrass.pdf) [scar and plant records](https://github.com/lillian-aoki/EelgrassEpifaunaDisease/tree/3bed8c8ac81ed2ab6a13e1ddab45b3c5c682f517/data/input) to [faunal samples](https://github.com/kskoehler10/Epifauna-group/tree/feaa0d661a244987dc9a890685e6508856e17a7b). Of 6,085 leaf records, 6,021 had a binary score before applying the original WA and SD 2019 subsampling. Transects were paired by region, meadow, tidal stratum and transect number across calendar years. We required two valid grabs for mean wet macroalgal mass and summed counts of 23 matched taxa. Leaf scar prevalence records any marked leaf among scored leaves. Scars may reflect snails or other crustaceans, persist over time, or disappear with leaf turnover.

The one-year comparisons covered 123 pairs in 19 meadows across four regions (2,440 endpoint leaves). The 2019–2021 comparison covered 164 pairs in 30 meadows across six regions (928 of 3,239 leaves marked). These windows overlap. Neither continuous depletion nor individual residence was observed.

## S23. Spatial decomposition

![Figure S10](history530.svg)

**Figure S10.** Coefficients and meadow-clustered t intervals. Equal-weight transect regressions included region by endpoint year, tidal stratum, current blade area and shoot density, current and past macroalgal wet mass (g) and epiphyte load per area (multiplied by 1,000). Continuous plant and resource variables were log1p transformed and standardized within analysis sets. The decomposition splits standardized predictors into meadow-year means and deviations, retaining the original SD for both. Declines-only models refit the pooled regression where earlier macroalgal mass exceeded current mass. Estimates across subsets use different SDs.

The pooled two-year association was +6.15 percentage points per SD (p = .038). Earlier epiphyte load contributed −0.20 points (p = .935). Adding initial scar prevalence, blade area and shoot density reduced the macroalgal estimate to +5.66 points (p = .060). The between-meadow estimate was +14.49 points (p = .0022, restricted meadow score sign flips p = .0086), remaining positive when omitting each region (+11.99 to +19.16). The within-meadow estimate was −1.48 points (p = .447). With initial state adjustment the two estimates were +14.50 and −1.95. The one-year pooled estimate changed from +3.72 (p = .201) to +6.12 (p = .034) after conditioning on current Lacuna, idoteid and ampithoid densities, potential mediators. These are exploratory tests without multiplicity correction.

Adding both histories to ridge models (penalty 5) reduced two-year mean squared error across held-out meadows from .04810 to .04714 (16/30 improved), but increased error across held-out regions from .08144 to .08327 (3/6 improved). Persistent meadow properties could explain this spatial association.

## S24. Depletion, retention and host response

We separated decreases and increases using positive parts of the difference in transformed resources, one resource at a time, conditional on current levels and the other resource's history. Models with current simulated retention H included H and its interactions with both current resources, the other history and both change terms. Products were centered before multiplication and standardized after multiplication. H averages modeled cumulative retention across settings and taxa (S21). It is a mechanical proxy.

|Lag|Pairs with H|Macroalgal declines with H|Decline × H, macroalgae (pp, p)|Decline × H, epiphytes (pp, p)|
|---|---|---|---|---|
|1 year|68 in 9 meadows|30 WA, 2 SD|−1.67 (.222)|+5.98 (.219)|
|2 years|53 in 12 meadows|15 WA|−2.44 (.337)|+6.39 (.473)|

High regional leverage limits interpretation. Substituting retention for *A. valida* and *A. lacertosa* gave one-year macroalgal interaction estimates of +1.44 and −2.79 points and two-year estimates of −4.71 and −3.01. These share a community scar endpoint. Earlier macroalgae did not consistently predict higher log counts of either species or the summed panel. Five focal taxa were modeled separately. Only eight two-year transects had *Grandidierella japonica* at the endpoint, making its nominal positive association (p = .045) fragile. Current scars showed no clear two-year association with changes in log blade area (p = .859) or shoot density (p = .075). Neither measures individual leaf growth.

In the independent [Portuguese experiment](https://doi.org/10.1594/PANGAEA.877809), seven tanks from the high-nutrient source had zero Ulva cover at week six. Integrated cover through week four correlated with final bite prevalence (r = .607, two-sided exact permutation p = .148), but weakly with its change from week four (r = −.116, p = .809) or proportional leaf area index change (r = −.262, p = .584). Permutations assume tank exchangeability. This comparison holds current Ulva constant only. Direct tests require new scars and leaf elongation over known intervals alongside species-resolved residence.

### Reproduction

[Paired input build](../analysis/history524.py) · [Models](../analysis/history529.py) · [Piecewise models](../analysis/history531.py) · [Results](../results/history530.json)

Results are keyed by script number and Actions run. Arrays follow each script's emit order. In 529 and 531 the final ten fields are pairs, meadows, rank, columns, estimates, clustered SEs, t probabilities, sign-flip probabilities (9,999 draws), and minimum and maximum region-deletion estimates. Decomposed effects are within macroalgae, within epiphytes, between macroalgae, between epiphytes. Piecewise effects are decline then rise. Deletion diagnostics can lose rank when geographic support disappears. Versions 525–527 instead report interactions on the product of separately standardized variables. Version 528 reports fold-averaged prediction errors and numbers of improved folds.

[522](https://github.com/zuizui0223/Tampa/actions/runs/52898117950) · [524](https://github.com/zuizui0223/Tampa/actions/runs/52898263621) · [525](https://github.com/zuizui0223/Tampa/actions/runs/52898318441) · [526](https://github.com/zuizui0223/Tampa/actions/runs/52898396601) · [527](https://github.com/zuizui0223/Tampa/actions/runs/52898468508) · [528](https://github.com/zuizui0223/Tampa/actions/runs/52898522751) · [529](https://github.com/zuizui0223/Tampa/actions/runs/52898625066) · [530](https://github.com/zuizui0223/Tampa/actions/runs/52898833280) · [531](https://github.com/zuizui0223/Tampa/actions/runs/52898900591)
