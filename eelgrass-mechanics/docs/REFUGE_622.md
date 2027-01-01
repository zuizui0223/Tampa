# Does intact eelgrass preferentially shelter small amphipods?

The [Chesapeake counts](SIZE_620.md) point to greater accumulation of small Ampithoe longimana relative to Cymadusa compta as grass biomass increases. An independent test of one potential mechanism asks whether intact shoots especially improve 24 h survival of small tethered amphipods. The average size advantage was weak and varied in sign across locations.

## Experimental contrast

[Hovel, Duffy & Stachowicz, ZEN2 v2](https://doi.org/10.26008/1912/bco-dmo.724015.2), CC BY 4.0. This reanalysis uses the amphipod subset of the experiment studied by [Hovel et al. 2021](https://doi.org/10.1002/ecy.3316). The published edge comparison includes other prey. Status 0 denotes survival, with missing prey classified as eaten under the original protocol. Each site receives equal weight. Intervals are 95% t intervals across site estimates. Repeated tethers do not count as independent sites.

Across 2,341 amphipods at 15 sites, survival averaged 19.59% in ambient vegetation, 19.62% after 50% shoot removal and 21.34% after 80% removal, weighting edge and interior equally. The ambient minus 80% removal contrast was −1.74 percentage points [−6.09, 2.60]. Averaging all three treatments gave an edge minus interior contrast of −0.78 [−3.50, 1.94].

## Size selectivity

Twelve sites had complete, variable lengths (1,894 animals). VA had no lengths, WA had a single value and BB had 18 of 122. Small means at or below the local median. Effects in percentage points are ambient minus thinned survival. A positive difference favors small animals.

| Shoots removed | Small | Large | Small minus large (95% interval) | Edge difference | Interior difference |
|---|---:|---:|---:|---:|---:|
| 50% | 1.01 | −2.57 | 3.58 [−5.22, 12.38] | 4.25 | 2.91 |
| 80% | −1.55 | −3.71 | 2.16 [−7.57, 11.89] | 3.18 | 1.14 |

For 80% removal the positive difference reflects a more negative large-animal estimate. Small animals themselves had no apparent survival gain. Six sites had positive differences, three negative and three zero with no survivors.

We also fitted separate linear probability models per site using all interactions of standardized length, position (±0.5) and assigned shoot retention scaled from 0 at 80% removal to 1 at ambient. Comparing −1 and +1 SD, the estimated small-animal advantage was −0.52 [−9.76, 8.73]. Edge minus interior modification was −0.48 [−16.97, 16.01]. Omitting one site at a time gave −2.63 to 2.74. Removing the three sites without survivors gave −0.69 [−13.81, 12.43]. On matched rows this was −0.67 before and −0.77 after adding log1p initial shoot density and leaf epibiont biomass. The latter is a post-treatment measure including sessile fauna, so this is descriptive.

The data allow local refuge effects. They give little support for a general size-selective predation refuge explaining the Chesapeake contrast. Tethering constrains movement, shoot removal differs from variation in biomass, and these records lack species IDs. Local length classes cannot be equated with Chesapeake sieve fractions. A strong discriminator would track arrival, survival and molt transitions separately for both focal species in the same vegetation treatments with predator access manipulated.

[Run 621](https://github.com/zuizui0223/Tampa/actions/runs/53082522289) · [Run 622](https://github.com/zuizui0223/Tampa/actions/runs/53082671916) · [Summary logs](../results/refuge622.json). Numeric summary arrays give mean, lower and upper bounds, and number of positive site estimates. Site CSVs are attached to the runs.
