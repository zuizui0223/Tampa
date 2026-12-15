# 324 | Paired catch and bait disappearance in BiteMap

Exploratory analysis of [Whalen et al.](https://doi.org/10.5061/dryad.8cz8w9gnm) using the [authors' archive](https://github.com/mawhal/Bitemap_Whalen/tree/2c1a72275ff781613067b3a27457b0ca5156ea60/Data/raw). Run python analysis/324_bitemap_joint.py in a clean directory. [Structured results](../results/joint324.json) and [replay](https://github.com/zuizui0223/Tampa/actions/runs/49454046156).

## Design

198 haul groups by source Country label, cleaned site name, habitat, date and time. Interpret five-digit Quebec dates as Excel serials. Sum Chordata Abundance across quantified and count-only records, retaining observed hauls without fish. Pool catch and distance before calculating catch per 20 distance units. Compare seagrass with sand, mud or other explicit unvegetated labels. Of 271 eligible bait deployment rows, 226 had a unique regional label, date and habitat combination. Require matched region, date and habitat within 500 m of deployment, one unambiguous seine site per side, shared site name and deployment separation at most 1 km. Location metadata may be shared survey coordinates. Matching does not ensure simultaneous sampling.

Compute grass minus bare contrasts by site-day, averaging dates per site then sites per source regional label. Equal weights across labels. Use 19,999 label bootstrap draws for descriptive 95% intervals. Log(1 + catch per 20) retains zero catches. Bait missing at 24 hours divided by recovered stakes, at one hour divided by deployed stakes. Repeated catches and baits are not independent units.

## Findings

34 paired site-days, 15 sites, 14 regional labels. Log catch difference +1.196 [0.735, 1.692], positive in 13/14. Across 76 paired seine site-days without requiring bait assays, 19/22 regional labels were positive with a smaller mean (+0.571). Avoid extrapolating the magnitude from the overlap subset.

Among 33 positive-catch pairs on both sides, geometric mean catch ratio 3.28 [2.03, 5.52]. Excluding rates >=1000 per 20 on either side gives 2.51 [1.67, 3.85]. These are supplementary checks. National grouping and a 100 m match retained positive mean log contrasts.

24 h bait disappearance difference +13.54 percentage points [−6.48, 34.86]. One hour +3.88 [−2.10, 10.36]. Of 13 regional labels with higher grass catch, 6 showed lower disappearance, 5 higher and 2 tied at 24 h. Spearman rho across all 14 labels 0.007. Five site-days had no missing bait in both habitats and eight had complete disappearance in both. These bounds limit sensitivity. Results with complete stake recovery also span both signs.

## Interpretation

The recurring contrast is higher catch per distance. Net efficiency, depth, schooling and species composition could all affect catches. Tethered bait disappearance cannot identify predators or quantify survival of live fish. Neither a general refuge effect nor independence of consumption and catch is established. A stronger test would identify bait consumers on video and distinguish encounter from successful removal.
