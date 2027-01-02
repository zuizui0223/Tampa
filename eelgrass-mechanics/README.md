# Wave loading and amphipods on eelgrass

## Interaction paper — v636 (2027-01-02)

**Habitat mechanics can amplify and bias opposing consumer interactions**

[Manuscript](paper/manuscript_interaction.md) · [Supporting Information](paper/supplement_interaction.md) · [v636 integration audit](paper/interaction_audit636.md) · [v632 evidence ledger](paper/interaction_audit632.md)

Submission-preparation version derived from v635. [Submission files and reproducible exports](paper/submission/README.md). Not submitted to a journal.

- R1. Variable forcing increases the flexibility advantage in mechanical activity.
- R2. Shared opportunity follows when species gain together; differences in mechanical gain aligned with resource use can bias the two pathways.
- R3. Independent experimental evidence establishes opposite trophic consequences; the tidal-zone sensitivity limits the field mediation claim.
- R4. Under stronger forcing the largest size quartile has 1.69-fold [1.39, 2.07] greater intake-weighted gain than the smallest. Independent vegetation-associated size structure remains in the manuscript and Supporting Information.

[Reassignment and bootstrap results](results/interaction634/README.md) · [v633 framework](results/interaction_framework633.json) · [Editorial assessment and author checklist](paper/submission_ecology_letters636.md) · [Cover letter](paper/cover_letter636.md).

**Figures:** [1 — framework](paper/interaction_fig1.svg) · [2 — wave shape](paper/interaction_fig2.svg) · [3 — common gain and role bias](paper/interaction_fig3.svg) · [4 — independent experiments](paper/interaction_fig4.svg) · [5 — size and forcing](paper/interaction_fig5.svg) · [S9 — natural size composition](paper/interaction_figS9.svg).

[Actual run 632](https://github.com/zuizui0223/Tampa/actions/runs/53249074351) · [Results](results/size632.json) · [Figure build](paper/figures_interaction.py) · [Historical synthesis through v628](paper/interaction-synthesis.md)

[Earlier mechanics manuscript](paper/manuscript474.md) · [Earlier SI](paper/supplement474.md) · [Research archive](paper/analysis-archive.md) · [Historical workflow definitions](reproducibility/workflows)

## Earlier seven-day experiment

[Start with the seven-day experiment](docs/WAVES_399_402.md) · [Canopy model](docs/CANOPY_394_396.md) · [Recapture](docs/RECAPTURE_397_398.md) · [Field controls](docs/FIELD_392_393.md)

This directory isolates the Northeast Pacific analysis from the Tampa Bay project. The frozen baseline is [source revision 402](https://github.com/zuizui0223/Tampa/tree/4f9759f82479f40a4967067add8760e8284767ae). The six focal taxa, four regions and 178 transects support exploratory geographic transfer tests. Relative to ordinary area, the weekly variable-load model reduced mean squared error by 5.26% for detection and 3.26% for relative abundance. The latter varied substantially by species. Neither measured emigration nor recovery timing can be inferred.

Run the Eelgrass mechanics 402 replay workflow or execute its shell steps here with Python 3.12 and g++. Survey files are downloaded at pinned revisions and verified in analysis/349_scales.py. Buoy records are included in data/399. Some older scripts supply initialization sections only and should not be run as standalone studies from this subset. The workflow validates regional losses against results/history402.json. Broader exploratory analyses and original result files are retained in this directory; their historical workflow definitions are archived separately from active workflows.

