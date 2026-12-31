# Biotic interactions on moving blades

## Question and scope

Does attachment opportunity alter the association between amphipods and their food, and does this account for the spatial prediction gain? These exploratory checks use the same survey and model-development regions. A food-rich blade can attract grazers, and grazers can remove food. Standing epiphyte load reflects both pathways plus productivity and hydrodynamic losses. Experiments by [Voigt & Hovel (2019)](https://doi.org/10.1007/s00442-018-4312-2) motivate conditioning the grazer relationship on habitat structure.

![Incremental transfer and time lag](biotic479.svg)

**Figure S5.** (a) M5 holding adjustment added to an environmental model with both blade area by algal interactions. Intervals are 2.5th and 97.5th percentiles across 4,000 resamples of sites within regions using fixed holdout errors. They quantify sensitivity to site composition only. Labels count sites with lower error. (b) Coefficients for previous epiphyte load in models of next-year log mean counts or the rate-weighted index, conditional on previous response, holding adjustment, macroalgae, blade area, shoot density and region by year intercepts. The same standardized scale is retained when San Diego is omitted. Oregon has no paired years.

## S6. What do interactions add to prediction?

All models retain taxon identity, log mean blade area and the environmental covariates of the main analysis. E and M are log(1 + 1000 times recorded epiphyte and macroalgal values). A denotes log(1 + blade area). H is the difference between log-transformed feasible area after versus before the 140-hour holding adjustment. Higher H indicates less modeled loss. Cross products use training-standardized predictors clipped to the training range. Ridge penalty, holdout groups and averaging across 36 posture and strength cases follow the main text.

|M5 specification|Detection region|Detection site|Share region|Share site|
|---|---:|---:|---:|---:|
|Environment|0.190947|0.138144|0.040785|0.035766|
|+ H|0.180426|0.132188|0.039678|0.034533|
|+ H and A × E|0.161127|0.128544|0.041230|0.035581|
|+ H and A × M|0.182460|0.131739|0.039402|0.034431|
|+ A × E and A × M|0.168180|0.132080|0.042154|0.036648|
|+ A × E and A × M and H|0.162707|0.128054|0.041052|0.035491|
|+ all four products and H|0.166774|0.129055|0.041106|0.035453|

Each row extends the first row. All entries are balanced MSE. Adding A × E to the holding model reduced regional detection error by 10.70% but increased regional share error by 3.91%. The detection gain was concentrated in Oregon and Washington. Adding squared terms for A and E still yielded a 10.03% reduction for regional detection when A × E was added. The fitted product was negative in all four training sets. These overlapping training sets are not four independent tests. The regional detection error of 0.16113 remains above the taxon-only error of 0.14671. Including H × E and H × M together after the two area interactions increased regional detection error by 2.50%. A large predictive benefit of resource-dependent holding is unsupported.

## S7. Does the grazer association depend on attachment opportunity?

We multiplied survey counts by the species-level epiphyte feeding values in [amphipods356.csv](../results/amphipods356.csv), summing across five species with [independent laboratory feeding trials](https://doi.org/10.1371/journal.pone.0057550). Podocerus fulanus lacks this measurement and is excluded from this index. Weighting represents potential consumption under laboratory conditions. It cannot estimate realized grazing. The five-species association of H × E slopes with feeding weakened on scaling by dry mass or restricting each taxon to regions with detections. Only three transects recorded shrimp. We adjust for presence but cannot determine predator effects.

At each transect we averaged H across the six taxa and 36 scenarios without weighting by field abundance. We centered log(1 + potential consumption), H, A, log shoot density, macroalgal load, shrimp and upper-zone indicators within site and survey date and standardized them. We regressed similarly centered and scaled E on these terms and centered standardized products of consumption with H, A and density. The coefficient for consumption × H describes how the slope changes with retention opportunity. It is not a percentage removed. The M5 coefficient was −0.548, compared with −0.584 for unweighted counts of the five species and −0.517 for all six. No advantage specific to assay weighting is evident. Removing A. lacertosa from the weighted index attenuated it to −0.115.

|M5 sensitivity|Coefficient|Site sign-flip diagnostic|
|---|---:|---:|
|Full|−0.548|0.012|
|Omit OR.A and BB.F|−0.167|0.037|
|Also omit BB.A|−0.057|0.125|
|Rank all three products|−0.188|0.007|
|Clip predictors at two SD|−0.243|0.053|
|Center within tidal zone as well|−0.033|0.822|
|Include quadratic terms and additional interactions|−0.249|0.107|

We residualized the focal product and outcome on the other regressors and summed their cross-products by site. The diagnostic compares the absolute summed score against 19,999 random site-level sign flips with a plus-one correction. It assumes symmetric independent site scores and is exploratory without multiplicity adjustment. OR.A and BB.F accounted for 82.3% and 12.2% of the focal product sum of squares before partial regression. Removing sites changes scaling. Within-zone centering leaves 66 groups of one to three transects and weak evidence. Shared tidal gradients, local growth rates and sampling structure remain plausible explanations.

## S8. Direction and species turnover

We paired adjacent survey years within site and tidal zone (30 transitions at 13 sites, including 16 at four San Diego sites). Counts are averaged across transects then log(1 + mean) transformed. Epiphyte load is averaged after transformation. We fit standardized linear models in both directions, controlling for the previous response. Adjusted models additionally include prior habitat variables listed in Figure S5. No individual blades or cohorts were followed. The forward slope of +0.476 reversed to −0.440 on omitting San Diego and fell to +0.053 for the five assayed taxa. Within San Diego the corresponding Podocerus association remained positive after controlling for year, tidal zone and site. It became unstable under site by zone intercepts when one site was omitted. Prior potential consumption did not predict lower epiphyte load one year later (adjusted slope +0.214). Short-term depletion and annual persistence are distinct hypotheses.

## Reproduction

[Numerical results](../results/biotic479.json) · [Influence diagnostics](../results/grazing481.json) · [Figure code](biotic479.py)

The first key identifies analysis and mechanics version. In 476 the twelve MSE columns are base, base plus AE, AM, both, then H added to base with no products, HE, HM, both H products, AE, AM, both A products and all products. In 477 feeding comparisons permute the five species labels. In 478 deletion order is BB, SD, WA. In 479 the MSE columns are H, H with AE, H with quadratics, H with quadratics and AE, H with AM, H with quadratics and AM. In 480 the last four terms are abundance, abundance × density, abundance × H and abundance × A. In 481 entries give sample size, slope, site-deletion extrema, region deletions, sign-flip diagnostic and largest site weights. Rebuild 475 first if its panel artifacts expire and update the run ID in dependent workflows.

[475](https://github.com/zuizui0223/Tampa/actions/runs/52877923418) · [476](https://github.com/zuizui0223/Tampa/actions/runs/52878211686) · [477](https://github.com/zuizui0223/Tampa/actions/runs/52878307461) · [478](https://github.com/zuizui0223/Tampa/actions/runs/52878448878) · [479](https://github.com/zuizui0223/Tampa/actions/runs/52878521771) · [480](https://github.com/zuizui0223/Tampa/actions/runs/52878692201) · [481](https://github.com/zuizui0223/Tampa/actions/runs/52878780629)