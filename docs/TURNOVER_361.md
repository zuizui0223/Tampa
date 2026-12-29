# 361 | Who occurs and how numerous are they?

Run OPENBLAS_NUM_THREADS=1 python analysis/361_turnover.py using eelgrass361.yml. See data/361/additions.csv, results/contrasts361.csv and results/turnover361.json. Source matrices and prior species coding follow 356 and 360. The new screen adds nine tube taxa and separately flags two burrowers and one facultative user. A. agassizi has a vertical tube record and conflicting diet codes, so its diet is excluded from exact matching. Treat tube records as a functional classification with uneven evidence for self-construction. Photis is sensitivity only.

## Matched traits

Seven ZEN binary codes must be complete. Compare equal profiles across different structures, or differing profiles within a structure. Structure means either documented attachment context or broad material class, evaluated separately. Particle tubes can incorporate mud, sand or debris. Blade includes mixed use. No equivalence of fine construction or realized diet is assumed. Absence of a record is unknown. Dixon & Moore (1997) coding follows the species list and material account in [Appadoo & Myers](https://doi.org/10.1080/00222930210147368).

59 unique pairs (63 pair-by-axis rows), including 9 equal-food and 50 equal-structure pairs. Only 1 and 2 respectively co-occur in NE Pacific environmental units, 3 and 15 in ZEN before predator filtering. NE Pacific A. lacertosa vs A. valida co-occurred in 9 transects at four sites and zero survived both matching filters. A. valida vs M. insidiosum had 28 transects, 23 matched in only 3 Bodega sites. No direct replicated trait reversal estimate. One nonzero co-occurrence is insufficient.

## Fixed composition counterfactual

For each guild separately, assign each species its mean positive count in the eligible survey sample. At each unit let A be the observed arithmetic mean among present species and C the arithmetic mean of their assigned counts. Log2(A) equals log2(C) plus log2(A/C). Subtract the nonbuilder terms from the builder terms, then fit identical least squares designs. bc and fc are signed composition contributions, ba and fa signed abundance contributions. This partition is exact in both data and coefficients. It separates changes in identity weighted by typical abundance from deviations in local numbers, including identity-by-abundance interactions. It cannot identify individual resource use, recruitment, or survival. Rare species have little support for deviations. Survey medians and region-specific means are alternate baselines. Each site jackknife refits baseline values with the remaining observations.

Within site-year-tide blocks and between sites within regions use the same matched transects. Density doubling × one SD epiphytes at mean transformed macroalgae with all lower-order terms as in 360. Adjust for shrimp detection in NE Pacific and tether removal in ZEN. Site deletion intervals use a t reference. Same-pair analyses additionally condition on species pair in both strata and reselect eligible units. The feeding model adds difference in log1p epiphyte feeding rates from [Best and Stachowicz supplement](https://doi.org/10.1371/journal.pone.0057550.s001) interacted with density, epiphytes and their product. Pair intercepts absorb its main effect. Missing CI indicates rank or replication failure on deletion.

| Panel | Total | Composition | Abundance |
|---|---:|---:|---:|
| NE Pacific within | 0.55 | −0.01 | 0.56 |
| NE Pacific between | −6.03 | −0.11 | −5.92 |
| Within minus between | 6.58 | 0.10 | 6.49 |
| ZEN between | −0.50 | −0.73 | 0.23 |

Rounding applies. The NE Pacific gap (95% CI 0.06 to 13.11) has contributions 0.10 (−3.10 to 3.30) and 6.49 (−0.56 to 13.53). The latter includes +1.85 from builders and +4.63 from the signed nonbuilder term. Both uncertain. Region baselines give 1.67 and 4.91. Additive-only macroalgae gives total gap −0.02. Holding both identities fixed gives a gap of 2.84 (−2.80 to 8.49) from 17 pairs. Feeding data cover 10 matched pairs at eight sites and do not support stable deletion inference. ZEN has only site means, and all its component intervals include zero. No established mechanism or replicated reversal.

## Additional Mediterranean check (descriptive, outside the workflow)

[Michel et al.](https://epic.awi.de/id/eprint/39287/1/Michel_et_al-2015-Marine_Ecology.pdf) grouped Aora spinicornis and Apherusa chiereghinii by leaf/litter epiphyte use. In data/353/axiom.csv they co-occur in 147 of 172 units (60 Corsica, 87 Sardinia). Aora construction is documented, Apherusa construction remains unresolved here. Do not count this as a verified contrasting pair. The raw site grouping explains 43.1% of log ratio sample variance, including year and sampling differences. Missing matched environmental covariates preclude interpreting it as the interaction.

```python
import pandas as pd, numpy as np
d=pd.read_csv('data/353/axiom.csv')
a,b='Aora spinicornis','Apherusa chiereghinii'
d=d[(d[a]>0)&(d[b]>0)].copy()
d['y']=np.log2(d[a]/d[b])
print(d.basin.value_counts(),1-d.groupby('site').y.transform(lambda x:x-x.mean()).var()/d.y.var())
```
