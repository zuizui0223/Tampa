# 333 | Does shoot arrangement add information beyond a surface proxy?

[Code](../analysis/333_geometry.py) · [Results](../results/geometry333.json) · [Replay](https://github.com/zuizui0223/Tampa/actions/runs/50025051207) · [Previous analysis](RESOURCES_332.md)

Using the same [2014 ZEN survey](https://www.bco-dmo.org/dataset/712069) as 332, take second minus first subsite in each of 25 regions, sorted by subsite. Fit through the origin and hold out one entire region at a time. F is the difference in mean epifaunal richness. R and B track mean mesograzer and site-level epifaunal richness. Gains are percentage reductions in held-out RMSE relative to the model left of +.

## Contrasts

M is log2 aboveground eelgrass biomass. S = L + W + D with log2 longest leaf length, sheath width and shoot density. At fixed S, higher D implies smaller L + W. J = L − W measures elongation using sheath width. Including S,D,J is an invertible re-expression of L,W,D. X,Y,V are log2 coefficients of variation for density, length and width, K their mean. H is log2 of one plus raw mean animal count from the same samples. All transformations precede differencing.

| F comparison | Region | Nested partial ridge | Pairs within 25 km (17) | Hold out ocean (2 folds) |
|---|---:|---:|---:|---:|
| M+S | +4.91% | +3.76% | +0.18% | +8.41% |
| MS+DJ | −0.02% | −2.57% | −10.87% | +2.51% |
| MS+XYV | −1.24% | −3.12% | −18.29% | +8.96% |
| MS+DJXYV | −9.45% | −1.32% | −42.21% | −32.45% |
| MH+S | +13.44% | +11.70% | +13.99% | +16.07% |

Nested validation leaves the baseline unpenalized. Within each training set, regress added columns on the baseline, scale residuals to unit RMS and select a ridge penalty by inner leave-one-region-out error, including the option to drop all additions. Only the nested column uses this procedure.

## Limits of identification

Removing each region and repeating ordinary cross-validation gives a gain of 0.66–8.17% for M+S and −3.89 to +3.68% for MS+DJ. The apparent contribution depends on the comparator. M,D,J alone achieve RMSE 1.559 versus 1.583 for M,S and 1.583 for M,S,D,J. Adding S to M,D,J thus worsens error by 1.55%. The two explanations remain compatible with the data. Ocean transfer for variation alone looks promising but has just two folds and does not persist in nearby pairs.

The product is a compact predictor relative to biomass alone. It omits leaf counts, blade width and taper. Within-site variation can reflect sampling noise and provides no spatial coordinates or information about gaps. Conditioning on counts changes the question and cannot substitute for standardized sampling. This exploratory reuse of 332 provides no independent confirmation. A discriminating test would measure actual blade area and gap distribution separately, or vary shoot spacing at fixed total blade area and sampling effort.
