# 339 | Aoroides, blade area and macroalgae in Alaska and Bodega Bay

[Script](../analysis/339_drivers.py) · [Estimates](../results/drivers339.json) · [Replay](https://github.com/zuizui0223/Tampa/actions/runs/50553948332) · [Original genus contrast](HABIT_338.md)

## Design

Follow the two regions selected in 338. [Quadrat counts and wet masses](https://github.com/kskoehler10/Epifauna-group/tree/feaa0d661a244987dc9a890685e6508856e17a7b), [Aoki et al. survey data and SST](https://github.com/lillian-aoki/EelgrassEpifaunaDisease/tree/3bed8c8ac81ed2ab6a13e1ddab45b3c5c682f517/data/input) and [near-bed loggers](https://www.bco-dmo.org/dataset/877355) are hash checked. Keep the geometry screen and first quadrat record per ID from 338. Alaska (AK) contributes 72 transects and 513 Aoroides sp. in 2019 and 2021. Bodega Bay (BB) contributes 100 transects and 1,085 A. columbiae in 2019–2021. Each region has six meadows. Identifications, mesh and sorting protocols may differ. This comparison cannot establish a shared species response.

Response = log2((Aoroides count + 0.5)/number of quadrats). Equal transect weights, center all terms within meadow × year × tidal band and remove singleton bands. Cluster percentile intervals resample six meadows 9,999 times, independently by region for slope differences. RMSE uses held-out meadow deviations from the observed band mean. Intervals are approximate and comparisons exploratory. Regions were selected for their positive ratios.

## Absolute responses

With S = log2(mean blade area × shoot density) and G = log2(estimated gap), the AK ratio slope decomposes as 2.000 − 0.172 = 1.828. BB gives 0.863 − (−0.519) ≈ 1.381. Caprella intervals include zero. The Aoroides slope is positive in each observed year. The unadjusted S-only slope in BB is just 0.012. Distinguish blade area from whole-canopy area and specify the density adjustment.

The direct blade model uses L = log2 mean blade area and X = log2 shoot density. LX gives +1.879 [1.274, 2.967] in AK and +0.881 [0.214, 1.221] in BB. The response is on a corrected log count scale. Adding a covariate can attenuate this coefficient through shared variation and does not estimate a mediation fraction.

| Addition to LX | AK blade slope | BB blade slope | AK RMSE reduction | BB RMSE reduction |
|---|---:|---:|---:|---:|
| Epiphyte dry mass per area E | 1.875 | 0.881 | −1.45% | −1.27% |
| Macroalgal wet mass M | 1.844 | 0.644 | −9.68% | +7.18% |
| Longest blade length H | 1.081 | 0.870 | +1.45% | −0.26% |
| H, cover C, shoot-density SD V | 1.024 | 0.950 | −1.66% | −2.96% |

E, H and V are log2 transformed. E is a standing-stock proxy, without dietary or algal taxonomic resolution. M uses log2(1 + mean grams per quadrat). The M slope was −0.109 [−0.588, 0.202] in AK and +0.359 [0.115, 0.622] in BB. BB minus AK = +0.468 [0.065, 1.065]. Adding log2 eelgrass wet mass W retains the difference (+0.467 [0.086, 1.110]). In the full LX + M,W,E,H,C,V fit the blade coefficients are 0.697 [−0.816, 2.976] and 0.692 [0.051, 0.913]. The AK model loses 33% in predictive accuracy as measured by increased RMSE. H and L share geometric information. Neither concealment nor a separate causal height effect is established.

Within individual transects, compare quadrats adjusting for log2(1 + eelgrass grams). The BB M slope is 0.163 [−0.052, 0.297] and 0.161 after removing the transect with duplicate quadrat ID and inconsistent masses. Co-collection of algae and animals remains a concern.

## Temperature

June 2021 is the common near-bed window. Use UTC days with at least 72 readings and bands with at least 20 qualifying days. Temperature is shared within band, so test its interaction with L and X simultaneously, centered at the regional mean of matched bands. AK had 30 transects in 10 bands (6 meadows), BB 27 in 9 bands (5 meadows). L slope change per °C was +0.355 [−4.448, 3.099] and −0.417 [−2.022, 1.619]. Neither improved held-out RMSE. Independent sensor type checks use the survey's June satellite series, which covers only 2019 in BB. Near-bed temperatures can include low-tide exposure. Effects of between-region water temperature are not identifiable from these two selected regions.
