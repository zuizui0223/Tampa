# Wave loading and amphipods on eelgrass

**Current interaction-centred reading order:** [Ecological synthesis through v628](paper/interaction-synthesis.md) — mechanical activity opportunities, both feeding pathways, independent experiments, and size composition. This is the proposed manuscript spine; the earlier mechanics draft and all exploratory analyses remain intact.

[Earlier mechanics manuscript](paper/manuscript474.md) · [Supporting information](paper/supplement474.md) · [Research archive and reproducibility notes](paper/analysis-archive.md)

## Earlier seven-day experiment

[Start with the seven-day experiment](docs/WAVES_399_402.md) · [Canopy model](docs/CANOPY_394_396.md) · [Recapture](docs/RECAPTURE_397_398.md) · [Field controls](docs/FIELD_392_393.md)

This directory isolates the Northeast Pacific analysis from the Tampa Bay project. The frozen baseline is [source revision 402](https://github.com/zuizui0223/Tampa/tree/4f9759f82479f40a4967067add8760e8284767ae). The six focal taxa, four regions and 178 transects support exploratory geographic transfer tests. Relative to ordinary area, the weekly variable-load model reduced mean squared error by 5.26% for detection and 3.26% for relative abundance. The latter varied substantially by species. Neither measured emigration nor recovery timing can be inferred.

Run the Eelgrass mechanics 402 replay workflow or execute its shell steps here with Python 3.12 and g++. Survey files are downloaded at pinned revisions and verified in analysis/349_scales.py. Buoy records are included in data/399. Some older scripts supply initialization sections only and should not be run as standalone studies from this subset. The workflow validates regional losses against results/history402.json. Broader exploratory analyses remain on the source branch.
