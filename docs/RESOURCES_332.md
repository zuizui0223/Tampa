# 332 | Food proxies and eelgrass architecture

[Script](../analysis/332_resources.py) · [Numerical record](../results/resources332.json) · [Successful replay](https://github.com/zuizui0223/Tampa/actions/runs/50013127575)

## What transfers across regions?

[ZEN survey](https://www.bco-dmo.org/dataset/712069), 2014. Two subsites per region. Fit within-region differences through zero, leaving one region out at a time. Gain = 100 × (1 − expanded RMSE / baseline RMSE). M is log2 aboveground eelgrass dry biomass. S sums log2 longest leaf length, sheath width and shoot density. P and C are log2 standardized periphyton and log2 leaf C:N. SW lacks P.

| Outcome (24 complete pairs) | Add S to M | Add P and C to M and S |
|---|---:|---:|
| Log2(1 + mass-standardized mesograzer abundance) | −3.5% | −10.5% |
| Mean mesograzer richness | +0.2% | −7.4% |
| Mean total epifaunal richness | +7.5% | −9.7% |

The resource proxies did not improve prediction. Grazing may itself change standing periphyton. The comparison cannot exclude food limitation.

## Exploratory follow-up

Including SW, adding S to M improves mean total richness RMSE by 4.9% across 25 pairs and just 0.2% for 17 pairs within 25 km. After seeing roughly opposite M and S coefficients we explored Z = S − M. This proxy omits leaf number and taper and substitutes sheath width for blade width. Actual surface area was not measured.

* Per doubling of the structure-to-mass ratio, the estimated difference is +0.94 taxa (regional percentile bootstrap interval 0.18 to 1.75, 19,999 resamples). RMSE falls from 1.618 to 1.523 versus predicting no difference. Leaving out whole oceans reduces the gain to 1.2%.
* H is the log2 of one plus mean raw animal abundance. Adding Z to H lowers RMSE from 1.329 to 1.135 (14.6%, 13 of 25 pairs improve). Adding S to M and H gives 13.4% for total richness, essentially zero for mesograzer richness and 7.2% for their difference. The latter is a derived contrast. H comes from the same samples and could mediate the association. This is neither rarefaction nor a plant-only forecast.
* Selection and multiple comparisons make the interval descriptive. Test the ratio independently with measured leaf area and sample-level counts.

To reproduce the additional deletion sensitivity after running the script with python -i, use

```python
for k in 'FRN':
    for t in ['H+Z','MH+S']:
        print(k,t,np.percentile([check(allpairs[allpairs.code!=c],k,*t.split('+'))['gain'] for c in allpairs.code],[0,50,100]))
```

For total richness the MH+S gain spans 7.6–20.2% when any one region is removed and cross-validation repeated.

## Independent tether survey

[ZEN 2015](https://www.bco-dmo.org/dataset/724015). Average repeated losses at nominal site × edge position category × shoot treatment × tether number (692 positions with adjusted data). These keys may pool repeats. Center within site × edge category × treatment. Average site-specific slopes equally across 17 sites. Per within-site SD of post-trial epibiont biomass, loss changes by +0.86 percentage points (site bootstrap 95% interval −1.01 to +2.71), or +0.62 (−1.03 to +2.29) adjusting for log starting density and crustacean biomass. Post-trial epibionts and survey periphyton differ. This does not establish a concealment mechanism.
