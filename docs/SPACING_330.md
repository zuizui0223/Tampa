# 330 | Shoot spacing and animal size classes in eelgrass

[ZEN 2014 data](https://www.bco-dmo.org/dataset/712069) · [Analysis](../analysis/330_spacing.py) · [Estimates](../results/spacing330.json) · [Replay](https://github.com/zuizui0223/Tampa/actions/runs/49987959177)

![Paired sieve size and spacing contrasts](../results/spacing330.svg)

## Measurement and geometric assumptions

The archive reports sieve sizes in mm. Neither body width nor passage through vegetation was measured. We retain 24 complete regional pairs for animal contrasts. CR.A has missing sizes. The plant summaries use all 50 meadows.

For density D per square metre and mean maximum sheath width W in mm, approximate the gap between neighboring shoots on a square grid as 1000 / sqrt(D) minus W. Estimated gaps ranged from 20.09 to 160.81 mm (median 49.30). As an alternative, model shoot centres as a spatial Poisson process with circular obstacles. The probability that a disk of diameter d placed at a random point touches no obstacle is exp(−πD[(W+d)/2000]²). The median ratio of this probability at 8 and 1 mm was 0.966. These illustrative diameters span reported sieve categories. This model allows overlapping obstacles and estimates point clearance only. Leaf bending, clumping, connectivity and animal behavior are unmeasured.

## Paired outcomes

| Wider estimated gap | Larger size class | Smaller | Tied | Two-sided sign p | RMSE reduction |
|---|---:|---:|---:|---:|---:|
| Median epifauna | 13 | 5 | 6 | 0.096 | −2.25% |
| Median mesograzers | 14 | 5 | 5 | 0.064 | −2.78% |
| Maximum epifauna | 2 | 3 | 19 | 1 | −3.49% |
| Maximum mesograzers | 3 | 3 | 18 | 1 | −5.69% |

Sign tests omit ties and are exploratory. Mesograzers are a subset of epifauna. Analyze paired log2 differences without intercept, comparing aboveground eelgrass dry mass alone with mass plus modeled gap. Hold out each region, then compare pooled root mean squared errors. The grid slope for median mesograzer sieve size was 0.137 (9,999 pair bootstrap interval −0.293 to 0.523). The random-centre proxy worsened error by 3.72%. The 16 complete pairs within 25 km also showed no predictive gain.

## Decision

Spacing after subtracting width and the density-only pitch have paired log contrasts correlated at 0.9987 and identical directions in all pairs. Adding grid gap beyond biomass and pitch worsened median mesograzer RMSE by 4.20%. Only four pairs had biomass within a factor of 1.25. In the exploratory half with larger gap ratios, seven medians increased, four decreased and one tied. A systematic physical size filter remains unverified. A discriminating test needs measured spacing distributions at comparable shoot densities, positions along the canopy and animal cross-sectional dimensions.

Run python analysis/330_spacing.py from the repository root. Run python analysis/plot330.py to redraw the archived figure.