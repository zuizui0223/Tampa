# Back Sound fish length decision, 2026-12-15

Yarnall et al., [BCO-DMO 891779.1](https://doi.org/10.26008/1912/bco-dmo.891779.1), CC BY 4.0. Reader labels anonymized by sorted index. [320 run](https://github.com/zuizui0223/Tampa/actions/runs/49067279578) and [321 run](https://github.com/zuizui0223/Tampa/actions/runs/49437346016). Run python analysis/321_asu_support.py then python analysis/322_asu_reader_agreement.py from repository root using the 321 workflow dependencies. The archived reader.json was calculated from the 210 GROUP321 lines (4,035 ordinary rows).

## Stop the habitat size contrast

320 returned zero eligible length pairs in all panels. Of 174 July/September groups, 99 failed frame or length quality control. Across all three rounds 402/4035 ordinary measurements exceeded the five-frame offset, including 397 positive measurements. Relaxing offset alone cannot repair reader overlap. All 51 near-patch (NP) groups use reader 0. Even before offset, timestamp and mixed-zero exclusions the same-day LP vs NP same-reader ceiling is five sites each in July and September. Requiring three fish-positive sampled frames in each habitat reduces this to zero and four respectively. The minimum was ten sites. Do not merge the A/B sites.

## Exploratory reader check

For each site/date/campaign/habitat compare reader 0 with each other reader on identical sets of ten FrameSample labels. Include October for this diagnostic only. Exclude differing sets, within-reader time spans above 120 seconds and mixed zero/positive labels. Offsets unrestricted here to diagnose the source, without relaxing 320. Presence agreement counts all labels. Positive agreement is twice joint positives divided by the sum of positives for both readers. Among groups with at least three joint positive labels, average the differences of frame means in cm (0 minus other) and report the median across groups.

|Habitat and readers|Groups|Presence agreement|Positive agreement|Size groups|Median difference (cm)|
|---|---:|---:|---:|---:|---:|
|Largest patch 0 vs 1|15|90.7%|86.5%|8|+10.20|
|Largest patch 0 vs 2|14|86.4%|78.7%|5|+7.28|
|Inter-patch 0 vs 2|11|87.3%|87.7%|8|+3.62|

All 21 contrasts were positive across 13 site IDs, with repeated sites, shared readings and only three July contrasts. This can mimic smaller fish in patches when mixing readers. There are no duplicate NP readings to test transportability of a correction. A tighter exploratory comparison across all 40 retained pairs requires one positive record each, identical actual Frame and offset within five. Only nine frame comparisons survive, seven positive. Even these lack fish identity. Measurement, detection and fish selection differences cannot be isolated. Do not estimate an additive correction or infer size filtering. A blinded common-reader reread of original paired recordings or an independent length dataset would address this limitation.
