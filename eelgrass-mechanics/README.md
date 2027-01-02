# Wave loading and amphipods on eelgrass

## Interaction paper — v637 (2027-01-02)

**The mechanics of living habitats can amplify opposing trophic interactions**

[Manuscript](paper/manuscript_interaction.md) · [Supporting Information](paper/supplement_interaction.md) · [v637 narrative and coverage audit](paper/interaction_audit637.md) · [v632 evidence ledger](paper/interaction_audit632.md)

Submission-preparation version derived from v636. [Submission files and reproducible exports](paper/submission/README.md). Not submitted to a journal.

- R1. Matched fluid–structure interventions isolate the mechanical opportunity to act: substrate responsiveness buffers the effects of extreme velocities.
- R2. Under strong forcing larger consumers recover more activity opportunity despite lower absolute retention; coupling mechanics and intake predicts the 1.69-fold size-dependent gain.
- R3. Resource use allocates the physical gain among opposing feeding pathways. Separate experiments establish their relevance to host ecology, without demonstrating mechanical mediation.

Three results follow one mechanism. Detailed conditional estimates, numerical screens, natural size structure, resource history and field transfer remain in SI.

[Reassignment and bootstrap results](results/interaction634/README.md) · [v633 framework](results/interaction_framework633.json) · [Editorial assessment and author checklist](paper/submission_ecology_letters637.md) · [Cover letter](paper/cover_letter637.md).

**Figures:** [1 — substrate mechanics and trophic pathways](paper/interaction_fig1.svg) · [2 — waveform and activity](paper/interaction_fig2.svg) · [3 — size and intake](paper/interaction_fig3.svg) · [4 — trophic allocation](paper/interaction_fig4.svg) · [5 — independent experiments](paper/interaction_fig5.svg) · [S9 — natural size composition](paper/interaction_figS9.svg) · [S10 — diagnostics and conditional effects](paper/interaction_figS10.svg).

[Actual run 632](https://github.com/zuizui0223/Tampa/actions/runs/53249074351) · [Results](results/size632.json) · [Figure build](paper/figures_interaction.py) · [Historical synthesis through v628](paper/interaction-synthesis.md)

[Earlier mechanics manuscript](paper/manuscript474.md) · [Earlier SI](paper/supplement474.md) · [Research archive](paper/analysis-archive.md) · [Historical workflow definitions](reproducibility/workflows)

## Earlier seven-day experiment

[Start with the seven-day experiment](docs/WAVES_399_402.md) · [Canopy model](docs/CANOPY_394_396.md) · [Recapture](docs/RECAPTURE_397_398.md) · [Field controls](docs/FIELD_392_393.md)

This directory isolates the Northeast Pacific analysis from the Tampa Bay project. The frozen baseline is [source revision 402](https://github.com/zuizui0223/Tampa/tree/4f9759f82479f40a4967067add8760e8284767ae). The six focal taxa, four regions and 178 transects support exploratory geographic transfer tests. Relative to ordinary area, the weekly variable-load model reduced mean squared error by 5.26% for detection and 3.26% for relative abundance. The latter varied substantially by species. Neither measured emigration nor recovery timing can be inferred.

Run the Eelgrass mechanics 402 replay workflow or execute its shell steps here with Python 3.12 and g++. Survey files are downloaded at pinned revisions and verified in analysis/349_scales.py. Buoy records are included in data/399. Some older scripts supply initialization sections only and should not be run as standalone studies from this subset. The workflow validates regional losses against results/history402.json. Broader exploratory analyses and original result files are retained in this directory; their historical workflow definitions are archived separately from active workflows.

