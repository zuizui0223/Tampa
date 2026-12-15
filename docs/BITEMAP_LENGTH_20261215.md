# 323 | Do seagrass catches contain smaller fish? 2026-12-15 JST

Exploratory independent sampling method following the Back Sound reader audit. Whalen et al. [Dryad documentation](https://doi.org/10.5061/dryad.8cz8w9gnm), author's [source repository](https://github.com/mawhal/Bitemap_Whalen/tree/2c1a72275ff781613067b3a27457b0ca5156ea60). Run `python analysis/323_bitemap.py` with pandas and numpy in a clean working directory. The two files are pinned by SHA256. [Replay](https://github.com/zuizui0223/Tampa/actions/runs/49439986925). [Contrasts](../results/bitemap323.json).

## Estimand

Ratio of geometric mean measured lengths, seagrass divided by unvegetated, among fish caught and measured in both habitats. Partners were asked to measure the first 25 per taxon then count remaining animals. Relative lengths avoid a shared multiplicative unit conversion within site-days. Different units between habitats would still bias the estimate.

8,939 raw rows, 7,789 single quantified positive-length Chordata rows, 6,327 after excluding all notes and size flags to avoid ambiguous IDs and expanded observations. This conservative exclusion also drops innocuous comments. Trim whitespace and harmonize habitat labels. Use exact recorded binomial-like labels, without synonym resolution. Require three records per habitat per site-day-taxon. Pool measured rows across hauls within a cell. Average log contrasts equally across shared taxa, then dates within site, sites within source Country label, then labels. Each label denotes a field group proxy such as Australia (VIC). Resample 15 labels with replacement 19,999 times for descriptive percentile intervals. Regional dependence remains possible. No individual or species treated as independent replicate for uncertainty.

## Estimates

3,122 measurements, 94 comparisons, 45 named taxa, 44 site-days, 18 sites, 15 groups. Ratio 1.089 (0.964–1.263), 7/15 groups below one. Leave-one-group range 1.030–1.121. Minimum one per side 1.058 (0.967–1.178), five 1.036 (0.903–1.224). Median-based 1.110 (0.974–1.294). Excluding both NC labels 1.100 (0.968–1.288). Removing five groups with unusually low median numerical lengths 1.066 (0.940–1.255). Collapsing site averages to seven national labels 1.077 (0.967–1.211). Pooled measured catch across taxa on the same 44 site-days 1.030 (0.930–1.147). Sampling caps preclude abundance-weighted community interpretation.

## Decision

No consistent shift toward smaller fish in measured catches. No equivalence conclusion. Gear selectivity, depth, timing, identity of measurers and species-specific responses remain unresolved. This does not directly test the earlier Zanzibar abundance result or local gaps between shoots. Matching Country plus site name after case, whitespace and underscore normalization gave 11 sites (9 groups) with a unique canopy height class and 10 (8 groups) with unambiguous density and cover classes. The provider includes estimates as well as measured values. Do not fit a multivariable mechanism model to this sparse overlap.
