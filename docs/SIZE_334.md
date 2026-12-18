# 334 | Does animal size modify associations with eelgrass surface and intershoot space?

**The direct size-class interaction is unresolved.** The [ZEN 2014 site summaries](https://www.bco-dmo.org/dataset/712069) support a check of sieve-size distributions. The [Dryad plot counts](https://doi.org/10.5061/dryad.np5hqc00p) were documented but download returned HTTP 403 locally and on Actions. No synthetic counts enter the reported results.

[Analysis](../analysis/334_size.py) · [Summary estimates and paired values](../results/size334.json) · [Replay](https://github.com/zuizui0223/Tampa/actions/runs/50210168222)

## Observed summaries

CR.A lacks size, leaving 49 sites and 24 complete regional pairs. Within each region subtract the first subsite from the second after log2 transformation. Regress through the origin on M (aboveground eelgrass biomass), S (longest leaf length × sheath width × shoot density) and G (1000 / sqrt(shoots per square metre) minus sheath width in mm). S omits leaf number and G assumes a square grid. Both use shoot density. Neither measures actual blade area or traversable space.

| Response | S slope [95% interval] | G slope [95% interval] |
|---|---:|---:|
| Median sieve | 0.169 [−0.320, 0.722] | 0.276 [−0.240, 0.712] |
| Maximum sieve | 0.057 [−0.114, 0.350] | −0.095 [−0.380, 0.469] |
| Maximum / median | −0.111 [−0.668, 0.418] | −0.371 [−0.839, 0.384] |

Intervals use 9,999 paired regional bootstrap samples. The third row contrasts slopes directly, preserving dependence. It describes spread, not the ratio of large to small counts. Restricting separation to 25 km reverses both third-row signs. The maximum reached 8 mm at 25/49 sites. Just 4/24 pairs differed in presence at 8 mm. Mesograzer-only spread slopes also span zero. Sensitivities include pitch I, aspect J and sample count H.

## What could the summaries hide?

Assuming the median and maximum summarize the same set of known-size animals, a median below 2 mm bounds the fraction at or above 2 mm to [0, 0.5], a higher or equal median implies [0.5, 1], and a maximum below 2 mm fixes it at zero. Propagate the possible within-pair differences through each row of the regression pseudoinverse. Conservative sample slope ranges per doubling are −0.51 to +0.83 for S and −0.65 to +0.91 for G. These are outer bounds, not confidence intervals. Neither sign is identified.

## Direct analysis pending the count table

Run python analysis/334_size.py Code_and_data.zip with the published archive or pass plot_data.csv. Only the summary analysis is replayed in CI. The optional count path was smoke-tested on artificial data only. Inspect plot coverage, site labels, omitted size classes and sieve protocols before interpretation.

Pool known-size counts by site, splitting at 2 mm (sensitivity 1.4, 2.8, 4). Regress paired log2((large + 0.5)/(small + 0.5)) differences on M,S,G. This is the large-minus-small slope contrast for log counts per plot. The proposed mechanism predicts negative S and positive G. Compare with individual class slopes, fraction large, a +1 correction and pitch. Retention depends on body shape. This observational contrast combines species turnover and within-species size shifts.
