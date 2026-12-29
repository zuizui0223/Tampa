# 357 · Algal food and construction

**No replicated species-level test of the material trait yet.** Only Ampithoe lacertosa among the analyzed species met the direct dual-use rule. The method estimates its local dominance conditional on detection. Other builders with algal diets cannot be assumed to avoid algae in construction.

## Source audit

data/357/catalog.csv contains 331 unique lower-case identifiers from DataCite, Dryad and GBIF title discovery. Versions, overlapping studies, unrelated hits and protocols remain. These are not 331 studies. Search topics included seagrass, Zostera, eelgrass, Posidonia combined with epifauna, amphipods, mesograzers, invertebrates, macrofauna, algae and macroalgae. [Additional file checks](https://github.com/zuizui0223/Tampa/actions/runs/52466813857) identified family-level counts and algal presence at Nantucket. The detritus study had taxa but no matched density and algal mass in the natural matrix header. Some Zenodo requests timed out and Dryad Denmark returned 401. No new independent survey qualified for a species-level dual-use contrast.

Derived data in data/357 from analysis/357_collect.py, CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/). Reuse the original MarineGEO archive from analysis/353_sources.py as b7d6.zip.

* Moreira-Saporiti, Teichberg & O'Sullivan (2026), PANGAEA [992557](https://doi.org/10.1594/PANGAEA.992557), [992558](https://doi.org/10.1594/PANGAEA.992558), [992559](https://doi.org/10.1594/PANGAEA.992559). Changuu shoot density summed across three seagrasses, macroalgal dry mass and order-level Amphipoda density joined by event at day 63. 24 plots, 8 positive. Ancillary log1p abundance analysis with cage × enrichment blocks only.
* Moreira-Saporiti & Teichberg (2022), [942686](https://doi.org/10.1594/PANGAEA.942686). Chwaka, summed two seagrass densities and retained benthic macroalgal cover. 189 rows, 63 combinations of event, treatment and block. Repeated rows are not independent sites. No species counts.
* MarineGEO [monitoring data](https://doi.org/10.15468/mt7ggd). Average cover per recorded algal taxon by transect visit, sum available taxa only. Coverage varies by survey. Three US transect visits matched the existing structure and fauna panel, all at one site and no confirmed species. No biomass conversion.
* ZEN and NE Pacific provenance in [356](DENSITY_356.md). ZEN MA.A lacks macroalgal biomass. NE Pacific primary expansion removes disease and leaf filters, retains pairs with macroalgal wet mass and unique quadrat IDs and positive density. 488 transects at 32 sites, including the previous 481. These surveys can overlap geographically.

## Trait evidence and model

[McDonald & Bingham](https://doi.org/10.1007/s00227-010-1425-5) report feeding and rolling algal tissue into tubes by A. lacertosa and Peramphithoe humeralis. [Cymadusa filosa](https://doi.org/10.1080/00222930210147368) also uses macroalgae for both purposes. Only the first is represented in the fitted contrasts. The plant sensitivity includes A. longimana and A. valida based on [Duffy & Hay 1994](https://repository.gatech.edu/server/api/core/bitstreams/da66e0d7-b92f-4ff5-b5e7-0e02b36ce673/content), which mentions plant material. The feeding-builder sensitivity uses stage 356 diet and construction labels independently.

Run analysis/357_dual.py. Among co-occurring groups use log2 ratio of mean abundance per detected species. Regress on centered log2 density, standardized log1p macroalgal quantity and their product. Slopes are group contrasts. Between-site fits average eligible log ratios and use all paired environmental observations per site, with coastal or regional fixed effects. matched_environment restricts environmental means to the co-occurrence units. Within-site fits use site × year × tide fixed effects and site-level score sign flips. Between-site inference uses reduced-model residual permutations within regions. 9,999 two-sided draws. Holm correction covers density at mean algae and interaction for three main fits. All comparisons are exploratory.

|Panel|n|Density slope (p)|Interaction (p)|
|---|---:|---:|---:|
|ZEN Pacific|13 sites|−1.970 (.0191)|−0.307 (.6439)|
|Expanded NE Pacific|24 sites|+0.568 (.4142)|+0.680 (.0388)|
|Within NE Pacific|106 transects in 20 sites|−0.590 (.2617)|−0.047 (.7158)|

All six Holm p ≥ .1146. ZEN additive density slopes differ in direction across East (−2.46, 7 sites) and West Pacific (+0.96, 6 sites). NE Pacific between-site interaction remains positive in each region deletion, but falls to +0.503 (p=.2259) using only co-occurrence transects for environmental means. With other macroalgae-consuming builders as comparators only two ZEN sites and ten NE Pacific transects co-occurred. Neither supports adjusted inference. This precludes separating construction material from diet and species identity.
