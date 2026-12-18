# 336 | What drives the Alaska contrast?

[Code](../analysis/336_alaska.py) · [Counts and results](../results/alaska336.json) · [Replay](https://github.com/zuizui0223/Tampa/actions/runs/50246483301) · [Source and screening](SIEVE_335.md)

The apparent gap response in 335 is sensitive to sparse sampling. A clearer local association involves the size distribution of amphipods and the blade-area proxy. All comparisons are exploratory on the same survey.

## Matched comparison

Retain both orders on each transect and at least two transects per meadow × year × tidal band. Regress within-band deviations on both log2 blade area × density (S, log of the product) and log2 estimated gap (G). Subtract the amphipod log2 large/small ratio slope from the isopod slope. Add 0.5 per count before taking logs. Intervals use 9,999 whole-meadow resamples. The regional comparison independently resamples each side. Alaska has only six meadows.

| Sample | Transects | S contrast | G contrast |
|---|---:|---:|---:|
| Alaska | 52 | 2.069 | 2.259 |
| Other four regions | 140 | 0.005 | 0.209 |
| Alaska minus others | | 2.064 [0.969, 3.931] | 2.050 [−0.895, 7.048] |

## Sparsity and null model

In Alaska only 11/246 isopods were small versus 764/1,730 amphipods. Small isopods were absent on 46/52 transects, so corrected odds can track abundance alone. For each order separately, randomly allocate its observed large animals across transects in each stratum preserving transect totals and stratum size margins (19,999 multivariate hypergeometric draws). This tests exchangeable size labels, a stronger assumption than identical slopes. It does not account for aggregation of related animals.

The pooled G contrast was 1.485 versus a null mean of 0.651 (two-tailed p = 0.104). In Alaska G gave p = 0.165, versus 0.0001 for S. Using uncorrected fractions instead gives p = 0.088 and 0.0001 respectively in Alaska. These are unadjusted diagnostic tests following selection of the region and orders.

## Decomposition

The Alaska S slopes for log2 large/small were +0.705 in isopods and −1.364 in amphipods. The latter remained negative after dropping any Alaska meadow (−2.228 to −1.127) and differed from the other regions by −1.328 [−3.167, −0.417]. On a fraction scale the large amphipod share changed by −24.3 percentage points per doubling [−56.4, −11.8]. Treat this as a fitted local slope.

| Alaska S slope | Large amphipods | Small amphipods | Log ratio |
|---|---:|---:|---:|
| Corrected counts per quadrat | −0.003 | 1.361 | −1.364 |
| 2019 | −1.212 | 1.481 | −2.693 |
| 2021 | 1.045 | 1.276 | −0.232 |
| Per combined macrophyte wet mass | −0.656 | 0.709 | −1.364 |

Small counts rise on both annual fits, but their pooled wet-mass-adjusted interval spans zero [−0.085, 1.923]. Replacing mean blade area with length × width weakens the amphipod ratio slope to −0.537 [−2.358, 0.018]. No direct inference about morphology, recruitment, or size-selective refuge follows. Mesh differences, species turnover and conditioning on co-occurrence remain limitations.
