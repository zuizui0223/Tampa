# What accounts for the larger gain under irregular forcing?

## S49. Crossing velocity distribution and temporal order

For the initial experiment we used the first profile assigned to each of the 178 records in S46, at the same upper-bin amplitude, period, geometry and four taxa. We repeated the full crossover with the second profile from S48, averaging the two within each transect before summarizing. S50 uses only the first profile. We evaluated a six-period block for an upright rigid and a moving flexible blade using the same flow. The endpoint is the share of geometrically accessible positions and start phases that both retain the animal throughout the block and permit one second with at least half its modeled grip capacity in reserve. Gains are flexible minus rigid in percentage points (pp).

For each comparison of regular (R) with swash or flume fluctuations (X), the first letter denotes the source of all signed velocity values and the second the source of the rank order at the solver time step. RR and XX use the original signals. RX sorts the regular values into X temporal order. XR sorts X values into regular temporal order. We verified equality of the sorted arrays, preserving mean, RMS, extrema, every threshold exceedance duration and cumulative speed-based exposure. Local loads on a moving blade are responses and are free to change. The hybrid signals are numerical controls. Rank matching may alter accelerations and does not preserve the donor spectrum.

For an endpoint G we used the symmetric contributions

* Distribution = [(XR − RR) + (XX − RX)] / 2.
* Order = [(RX − RR) + (XX − XR)] / 2.

The two terms sum to XX − RR. We also recorded XX − XR − RX + RR to quantify dependence on swap direction. Contributions may have opposite signs. Only records with identical time steps across a comparison enter its estimate. The diagnostic subset additionally requires no bed contact and cycle-state drift below 0.01 throughout the comparison. We resampled whole meadows within each of the four regions 3,000 times, keeping all associated records and species together. Percentile intervals describe sampled-meadow variation conditional on these four regions, waveforms and assumed grip laws.

## S50. Controls for phase and extremes

Reversing the time series exactly preserves signed values and Fourier amplitudes. As a second check we iterated Fourier amplitude replacement and rank remapping 100 times with a reproducible seed, ending on the exact velocity histogram. This yields one approximately spectrum-matched surrogate per record. The spectral discrepancy is the Euclidean norm of the amplitude difference divided by the original norm. Finally we capped absolute speeds at the within-record 95th percentile and then recentered and rescaled to the initial RMS. This last intervention also changes the center of the distribution and the spectrum. It tests sensitivity to attenuating the upper tail, without identifying a pure effect of maxima.


## S51. Relative buffering versus absolute opportunity

![Effects of changing velocity distribution and temporal order](matched601.svg)

**Figure S20.** Changes in the flexible minus rigid opportunity gap, relative to regular waves. Means weight each transect equally after averaging four species and two paired waveform assignments. Whiskers show the 2.5th and 97.5th percentiles of the meadow bootstrap.

|Forcing|Flexible (%)|Rigid (%)|Gap (pp)|Change from regular (pp)|Distribution (pp)|Order (pp)|
|---|---:|---:|---:|---:|---:|---:|
|Regular|97.68|65.04|32.64|0|–|–|
|Irregular swash|89.17|28.14|61.03|28.39 [24.16, 31.99]|32.94 [29.45, 35.91]|−4.54 [−5.36, −3.80]|
|Flume fluctuations|89.24|28.12|61.12|28.48 [24.38, 31.99]|32.65 [29.27, 35.54]|−4.17 [−4.97, −3.41]|

Both blades lost opportunity. The rigid blade lost about 37 points, compared with 8–9 on the flexible blade. The larger gap under each fluctuating input thus reflects buffering of lost opportunity. In each contrast the gap grew in 163 of 178 transects. All four species showed this pattern on average, with the smallest increase in *Ampithoe lacertosa* (18.50 and 18.27 pp). Removing any one of 19 meadows left increases of 27.56–30.45 and 27.68–30.64 pp. The diagnostic subsets retained 95 and 105 transects with increases of 35.65 and 35.18 pp.

At fixed swash or turbulent velocities, moving from regular to measured rank order lowered flexible opportunity by 3.23 or 3.78 pp and raised rigid opportunity by 3.55 or 4.45 pp. The paired gap narrowed by 6.77 or 8.22 pp. With regular velocities these differences in the gap were only −2.31 and −0.12 pp. The corresponding interactions were −4.47 and −8.10 pp. Rank matching can introduce high frequencies, so the order effect includes changes in spectral content.

The order penalty was larger at Ca ≥ 1,000 (−5.55 and −5.02 pp, n = 108) than at Ca < 100 (−2.85 and −2.74 pp, n = 39). Ca and period ratio covary across records. This comparison does not identify a resonance threshold. Oregon (n = 8) showed a smaller gap under swash and flume fluctuations (65.32 and 60.86 pp) than under regular forcing (69.97 pp). Rigid opportunity was already near zero under the two fluctuating inputs (2.29% and 1.17%). The gap remained positive. The other three regional means increased in both comparisons.

In the first assignment alone the net changes were 28.16 and 28.49 pp. Capping and renormalizing increased rigid opportunity by 19.74 and 18.62 pp versus 4.79 and 3.75 pp on flexible blades. This reduced the gap by 14.95 and 14.87 pp. Time reversal changed the gap by +0.66 and +0.40 pp, with intervals spanning zero. The approximate spectrum controls changed it by +0.21 and +1.33 pp (median amplitude discrepancy about 1%). These controls support sensitivity to the speed distribution and its tails. They cannot rule out specific phase effects. A six-period retention requirement makes even one peak consequential. Actual activity, attachment and foraging require independent observations.

### Reproduction

[Initial calculations and controls](../results/matched599.json) · [Replication and pooled contrasts](../results/matched601.json)

[Run 597](https://github.com/zuizui0223/Tampa/actions/runs/53030101833) · [Run 598](https://github.com/zuizui0223/Tampa/actions/runs/53030143802) · [Run 599](https://github.com/zuizui0223/Tampa/actions/runs/53030370731) · [Run 600](https://github.com/zuizui0223/Tampa/actions/runs/53030490721) · [Run 601](https://github.com/zuizui0223/Tampa/actions/runs/53030731302)

Run 601 exports two transect tables. Class 1 denotes swash and 2 denotes flume fluctuations. Contrast vectors list net, distribution, order and interaction. Arm indices 0–3 correspond to RR, RX, XR and XX. The first three arm entries are flexible opportunity, rigid opportunity and their difference. Rebuild expired artifacts in dependency order and update workflow run IDs.
