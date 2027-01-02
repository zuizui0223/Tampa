# Wave loading and amphipods on eelgrass

## Current paper — v633 (2027-01-02)

**Habitat-forming traits can amplify opposing consumer interactions**

[Manuscript](paper/manuscript_interaction.md) · [Supplementary information](paper/supplement_interaction.md) · [Evidence and integration audit](paper/interaction_audit633.md) · [v632 evidence ledger](paper/interaction_audit632.md)

- R1. Variable forcing makes flexible blades retain more activity opportunities.
- R2. Flexibility preserves both epiphyte removal and host-tissue consumption potential.
- R3. Independent field and feeding experiments establish the importance of both functions.
- R4. Size-resolved mechanical simulations connected to measured *A. valida* consumption show a 1.69-fold greater flexibility-mediated gain in the largest than smallest observed length quartile under strong forcing. Independent Chesapeake surveys establish vegetation-associated size composition and count responses.

The framework separates common mechanical opportunity (both functional gains) from the conditional sign of consumer-mediated host response. See [v633 two-channel result](results/interaction_framework633.json) and [submission preparation](paper/submission_ecology_letters633.md).

**Figures:** [1 — framework](paper/interaction_fig1.svg) · [2 — wave shape](paper/interaction_fig2.svg) · [3 — feeding roles](paper/interaction_fig3.svg) · [4 — independent experiments](paper/interaction_fig4.svg) · [5 — body size](paper/interaction_fig5.svg).

[Actual run 632](https://github.com/zuizui0223/Tampa/actions/runs/53249074351) · [Results](results/size632.json) · [Figure build](paper/figures_interaction.py) · [Historical synthesis through v628](paper/interaction-synthesis.md)

[Earlier mechanics manuscript](paper/manuscript474.md) · [Earlier SI](paper/supplement474.md) · [Research archive](paper/analysis-archive.md) · [Historical workflow definitions](reproducibility/workflows)

## Earlier seven-day experiment

[Start with the seven-day experiment](docs/WAVES_399_402.md) · [Canopy model](docs/CANOPY_394_396.md) · [Recapture](docs/RECAPTURE_397_398.md) · [Field controls](docs/FIELD_392_393.md)

This directory isolates the Northeast Pacific analysis from the Tampa Bay project. The frozen baseline is [source revision 402](https://github.com/zuizui0223/Tampa/tree/4f9759f82479f40a4967067add8760e8284767ae). The six focal taxa, four regions and 178 transects support exploratory geographic transfer tests. Relative to ordinary area, the weekly variable-load model reduced mean squared error by 5.26% for detection and 3.26% for relative abundance. The latter varied substantially by species. Neither measured emigration nor recovery timing can be inferred.

Run the Eelgrass mechanics 402 replay workflow or execute its shell steps here with Python 3.12 and g++. Survey files are downloaded at pinned revisions and verified in analysis/349_scales.py. Buoy records are included in data/399. Some older scripts supply initialization sections only and should not be run as standalone studies from this subset. The workflow validates regional losses against results/history402.json. Broader exploratory analyses and original result files are retained in this directory; their historical workflow definitions are archived separately from active workflows.
