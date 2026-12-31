# External sources for eelgrass mechanics

Research archive only. The prediction panel remains the 178 transects in [the original survey](FIELD_392_393.md). Never sum wave samples, individuals, plots and transects. Match survey, site, year, plot and taxonomic resolution before counting independent observations. Check overlap with previous ZEN analyses.

| Source | What could be tested | Limitation |
|---|---|---|
| [ZEN 2014](https://doi.org/10.5061/dryad.np5hqc00p) | Link plot_data to grass_plots by paired site and plot, verify sampling zeros and species overlap, then compare site-held-out prediction | Sheath width is a proxy for blade width. Check overlap with the 42-site subset. |
| [Akkeshi, Japan](https://doi.org/10.5061/dryad.j86rt6b) | Audit the mobile epifauna, morphology and chlorophyll tables within aquaculture strata | Keep sessile study separate. Confirm species versus grouped amphipods. |
| [Denmark](https://doi.org/10.5061/dryad.4jr00) | Compare exposed and sheltered meadows using epifauna and vegetation workbooks | Two meadows confound exposure with nutrients. Verify common sampling units. |
| [Wang et al.](https://doi.org/10.5281/zenodo.10366932) | Inspect flexible vegetation drag and energy curves | Two MD5-verified workbooks contain 2,001 and 801 data rows. Curve samples do not count as independent trials or animal forces. |
| [Villanueva](https://doi.org/10.25835/33om1uvt) | Validate canopy-scale attenuation and velocity gradients | Artificial vegetation. MATLAB table objects in processed summaries still require decoding. |

Dryad metadata and file lists were available for all three surveys. Download requests returned HTTP 401. No Dryad rows were analyzed.

## Verified experimental coverage

[ZEN2 tethering experiment](https://www.bco-dmo.org/dataset/724015) has 2,666 rows. Amphipods account for 2,341 at 15 sites (1,089 Atlantic and 1,252 Pacific), covering all 90 site × edge/interior × shoot reduction cells. A preliminary numeric screen for size, calculated shoot density, epiphyte biomass and status retains 2,065. The remaining 325 rows are isopods. Species are not identified per row. Treat 24-hour apparent predation as a separate endpoint. Avoid using missing animals as observations of hydrodynamic detachment. Check treatment effects on the full randomized sample before conditioning on post-treatment covariates.

The Villanueva time series archive has 23 MAT files. Two inspected files each contain a 10,000-entry U vector. Different drag coefficient settings may share forcing. Do not treat them as independent runs.

[Audit run](https://github.com/zuizui0223/Tampa/actions/runs/53034096851) · [source audit](../analysis/external602.py). The workflow logs availability failures as data. Its successful exit does not guarantee access to every source.
