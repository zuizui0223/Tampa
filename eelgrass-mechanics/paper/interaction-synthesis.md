# Flexible habitat can preserve both beneficial and damaging consumer functions

**Historical v628 working synthesis (2027-01-02), retained for provenance.** The v636 submission-preparation version is the [interaction-centred manuscript](manuscript_interaction.md), [SI](supplement_interaction.md), and [v636 integration audit](interaction_audit636.md). The v633 baseline and its [audit](interaction_audit633.md) remain in repository history. The [v632 evidence audit](interaction_audit632.md) remains the detailed family-level ledger. The proposed additional size calculation below is complete: [v632 results](../results/size632.json). This is the reading order for the interaction-centred paper, not a new analysis or a claim of a measured causal chain. It reorganizes the evidence in the existing wave-mechanics branch. Keep the original numbered analysis files and their provenance. v629 was still running at this checkpoint and is not included.

## Ecological question

Sessile foundation species are both living tissue and habitat for consumers. Can the mechanical response of a host to waves change the opportunity for consumers to act, without preferentially preserving the consumers that help the host?

Eelgrass blades bend with the flow. This may preserve the opportunity for small resident animals to remain attached and move or feed in conditions that would constrain animals on a rigid surface. Epiphyte removal can reduce the fouling burden on the host, while consumption of live eelgrass can damage it. Both roles can occur in the same taxon. Thus biomechanical buffering need not be protective for the plant: it can preserve both potential interaction pathways. The realized net plant effect also depends on resource identity and availability, actual consumption, plant responses, and consumer composition. It is not determined by flexibility alone.

**Working title:** Flexible eelgrass blades preserve opportunities for both beneficial and damaging consumer interactions

**Primary prediction:** At matched exposure, flexibility increases mechanically feasible activity, particularly when speed distributions have large excursions. It does not necessarily select consumers by whether they remove epiphytes or eat the host.

## Proposed Results

### R1. Flexible blades buffer the loss of activity opportunity during variable waves (paired mechanics)

Use [v592](waves592.md) and [v601](matched601.md), not the older selected load-reversal cases as the lead result. The common panel uses 178 Northeast Pacific transect geometries, four modeled taxa, matched forcing inputs and rigid vs flexible blades. The activity endpoint is the share of geometrically accessible blade positions and starting phases that retain the animal throughout the final six-period block and permit one continuous second with at least half of assumed grip capacity in reserve. It is not a measured feeding duration.

| Matched velocity shape | Flexible opportunity | Rigid opportunity | Difference (pp) |
|---|---:|---:|---:|
| Regular wave | 97.68% | 65.04% | 32.64 |
| Irregular swash | 89.17% | 28.14% | 61.03 |
| Flume fluctuations | 89.24% | 28.12% | 61.12 |

The irregular-versus-regular difference in the flexibility gap was +28.39 pp [24.16, 31.99] for swash and +28.48 [24.38, 31.99] for fluctuating flume inputs (meadow bootstrap; v601). The gap grew at 163/178 transects in each comparison. Neither fluctuating input increases absolute opportunity on flexible blades; instead, flexibility buffers its loss. The matched velocity-distribution contribution was +32.94/+32.65 pp and the order contribution −4.54/−4.17 pp. No actual near-blade feeding, attachment force, or field survival is inferred. Use realistic waveform inputs, paired controls and the defined activity metric as the core mechanistic evidence. The six-period opportunity experiment and the 140-hour repeated-holding experiment below are distinct scenarios.

### R2. Flexibility preserves both kinds of feeding potential (paired mechanics × independent assays)

Use [v495](select495.md) and its [feeding table](../results/amphipods356.csv). Eleven size-complete species with assay evidence were applied to the same 178 field templates, with the same initial numbers across species. All had positive epiphyte entries, and four additionally had positive live-eelgrass entries. Zeros do not establish obligate feeding guilds. Under 1.5× nominal waves plus 0.04 m/s aligned current, half-reference versus twice-reference EI retained:

| Assay-normalized function | Flexible | Stiff | Gain (pp; rounded) |
|---|---:|---:|---:|
| Epiphyte removal potential | 50.78% | 44.32% | 6.46 |
| Eelgrass consumption potential | 50.84% | 44.42% | 6.42 |

Both gains were positive for all 36 mechanical assumptions in the region-balanced average. The exact difference of gains was +0.047 pp, with 14 positive and 22 negative scenario differences. There is no supported selective retention by feeding role; this is not a formal proof of equivalence. Each function is normalized by its **own** initial assay-weighted potential; chlorophyll and plant wet-mass losses cannot be subtracted. These are potential functions after modeled repeated redistribution, not absolute realized fluxes or probabilities of survival. The common pool is a simulation design, not the observed local assemblage.

### R3. Independent feeding and grazer-access experiments establish why preserving both roles matters

Use [v490–491](switch491.md), [v505](feeding505.md), and [v516](time516.md) as independent empirical evidence, retaining their original experimental units.

* ZEN 2011 grazer deterrence: untreated versus deterrent plots had a site-balanced geometric chlorophyll ratio of 0.784 (12/15 site directions; paired signed-rank p = 0.0103). The treatment includes several grazer groups; this supports reduced epiphyte load with grazer access, not an amphipod-specific growth benefit or a flexibility effect.
* Best & Stachowicz: 11/12 amphipod taxa with paired measurements had positive epiphyte entries and four had positive epiphyte and live-macrophyte entries. The size-complete modeled comparison uses 11 taxa, all with positive epiphyte entries.
* Independent San Francisco A. valida mesocosms show lower epiphytes per plant mass and lower eelgrass mass simultaneously (approximate first-15-day graphical estimates −47% and −28%, v516). This is coexistence of the two pathways, not a demonstrated sign switch caused by waves.
* Food-specific feeding is biologically credible: A. valida menus rank different offered foods first; the old epiphytized-leaf item combines tissues. A. lacertosa consumed approximately 31% vs 2.5% of diseased vs asymptomatic leaf area. Do not infer preference between epiphyte and live leaf from a mixed item.
* No retrieved experiment crossed blade compliance with grazer access and food identity while observing both tissue-specific ingestion and plant performance. Mutualism requires evidence of a benefit to both partners; use "epiphyte removal" or "potentially beneficial pathway" rather than a demonstrated mutualistic interaction.

### R4. Natural assemblages vary in body-size composition (ecological extension, not mediation)

Use Chesapeake Bay [v620](../docs/SIZE_620.md), [v625](../docs/SIZE_625.md) and latest completed [v628](../docs/SIZE_628.md). The within-location coefficient for log2(1 + count) in the 0.71 and 1 mm sieve classes per doubling of dry eelgrass mass differed between A. longimana and C. compta by +0.303 [0.118, 0.488], at reference 0.4 m wave height. These are different species from the no-choice A. valida trial.

The new v628 comparison includes 14,065 individuals in 859 occupied species-by-sample records from 20 locations, seven taxa overall. In the five taxa supporting the full model (13,921 animals), the mean middle-50% share increased 3.08 pp [0.40, 5.75] per doubling of vegetation biomass conditional on occurrence; the smallest quartile had a negative point estimate in all five. The middle-quartile result using ranks defined in other locations was +2.94 [0.01, 5.87]. Upper-quartile responses differed by species. The wave modification of middle share was −3.46 [−12.90, 5.98] pp per 0.2 m; salinity and whole-class sensitivity intervals included zero. Common mesh sizes are not common developmental stages. Counts and fractions have different denominators; increased counts of small animals may coexist with lower relative shares at the bottom.

Independent ZEN2 [tethering](../docs/REFUGE_622.md) does not establish a general size-selective predation refuge (12 sites with useful lengths; continuous small-versus-large advantage −0.52 pp [−9.76, 8.73]). These findings show that vegetation quantity is associated with consumer size composition, not that wave-driven detachment or growth explains the composition. Keep size as a separate extension or SI unless it becomes quantitatively linked to the modeled interaction opportunity.

## Evidence boundary and disposition of past analyses

| Analysis family | Status in this story |
|---|---|
| 405–474 whole-blade vs local drag/torque reversal, 34→6 selected geometries | Mechanistic context/SI; the selected reversal is not the general opportunity effect and is not the headline. |
| 475–481 retention×grazer count and epiphyte standing stock | Report as an unresolved field link: standardized interaction −0.548, −0.167 after two influential sites, −0.033 when centered within tidal zone; no annual epiphyte reduction predicted by previous potential consumption. [Details](biotic481.md) |
| 482–516 conditional feeding, field sign-switch and time-lag tests | Independent diet/grazer experiments above belong in the paper; the annual abundance/food/holding contrasts and residence-mediated sign reversal are unsupported. v516 found zero matching site/region reversals in 426 and 66 eligible projections for the two focal species. |
| 517–581 departure, food transport, food depletion, exposure duration, interruptions | Archive as exploratory hypotheses. Neither separation nor actual sign switch has been identified. Keep the activity-window definition as a bridge, not a separate prediction contest. [Activity windows](window578.md), [fragmentation](fragment580.md), [transport](transport555.md), [separation](burst574.md) |
| 592–601 paired wave-shape activity experiment | Primary R1. |
| 602–607 external transfer and benchmark comparisons | Context and SI only. In v607, replacing ordinary area with effective area in the simpler taxon-plus-area model gave regional detection −0.25% [−0.96, 0.43] and share +1.57% [−0.52, 4.03]; the paired two-region holdout detection gain was +3.12% [1.57, 5.37]. No general external transfer claim. [Details](../docs/TRANSFER_607.md) |
| 608–628 Chesapeake size, sieve definition, refuge | Independent ecological extension R4; separate cohort and physical mechanisms remain unresolved. |
| 629+ | Not yet included in this checkpoint. |

The original [v474 draft](manuscript474.md) and [SI](supplement474.md) are preserved as the mechanics-centred version; this synthesis is the proposed new reading spine. No archival analysis or result is deleted, and unsupported results are not silently recast as positive evidence.

## Manuscript concept and figures

**Introduction:** Foundation species create physical habitat for consumers that can both remove competitors/fouling organisms and damage living tissue. Morphological flexibility affects how organisms experience the same wave regime. Ask whether the host's mechanical response buffers potential interaction strength rather than sorting consumers by feeding role.

**Figure 1 (concept plus design):** Paired rigid/flexible blade, same waveform and geometry; define retained accessible position × start phase and distinguish independent evidence for epiphyte vs host consumption. Clearly mark model and empirical panels.
**Figure 2 (R1):** Paired activity opportunity under regular, irregular swash and flume fluctuations, all 178 geometries; show absolute opportunity and the flexible-minus-rigid gap. Show distribution vs order contribution as a secondary panel.
**Figure 3 (R2):** Assay-normalized retained epiphyte and live-tissue feeding potential under soft and stiff EI and strong waves/current. Show both positive gains and their near-zero difference with all mechanical alternatives, not a net plant benefit.
**Figure 4 (R3):** Independent grazer-access effects on epiphytes across 15 ZEN sites and experimental dual epiphyte/tissue consumption in A. valida. Separate scale, species, system, and treatment labels; do not pool effect sizes.
**Optional Fig. 5 (R4 or SI):** Species-relative size composition and count slopes in Chesapeake; show five taxa and rank-quartile effects, distinguish within-location grass biomass association from wave interaction. Keep raw mesh comparisons and tethering in SI.

**Discussion:** Flexibility can buffer the mechanical opportunity for consumers without guaranteeing a benefit to the host. The biological consequences depend on consumer identities and actual diets plus host response. This distinguishes mechanical facilitation of resident consumers from the sign of their net effect on the habitat-forming organism. Evidence from different scales is complementary, not a single joint experiment. A direct test would cross compliance (matched geometry), wave shape, grazer access and offered foods, measuring attachment, actual diet/feeding and plant growth/loss.

## One next calculation, after consolidation

A size-resolved mechanical opportunity × consumption comparison could connect R1–R2 with size, but do not execute it in this documentation checkpoint. [v505](feeding505.md) identifies 702 matched A. valida records across Figshare and BCO-DMO (one experiment, one consumer population; 664 complete dry conversion rates). The food is **Gracilaria vermiculophylla**, not eelgrass tissue or epiphytes. It can calibrate body-size association with no-choice macroalgal consumption only. Retain negative control-corrected rates, account for thallus size and source-prefix groups, and distinguish total rate from rate per unit length. Couple predicted total consumption to size-specific mechanical opportunity under a predeclared common grip-law set; report extrapolation and uncertainty. Do not transfer the relation to A. longimana or C. compta, estimate a net host benefit, or claim size-specific epiphyte vs eelgrass feeding without matched assays. The current R2 evidence uses independent species-level assay weights and hypothetical grip, not this size-resolved calculation.

## Reproducibility entry points

* Frozen wave/opportunity outputs: [wave587](../results/wave587.json), [local591](../results/local591.json), [matched601](../results/matched601.json); run IDs and exact definitions in [v592](waves592.md) and [v601](matched601.md).
* Feeding role and independent experimental outputs: [select495](../results/select495.json), [experiments489](../results/experiments489.csv), [joint491](../results/joint491.json), [feeding505](../results/feeding505.json), [time516](../results/time516.json).
* Field limitations: [grazing481](../results/grazing481.json), [transfer607](../results/transfer607.json).
* Size outputs: [size625](../results/size625.json), [size628](../results/size628.json), [refuge622](../results/refuge622.json).

