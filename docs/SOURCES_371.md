# v371 | Detecting amphipods again across eelgrass transects

The distribution of conspecifics elsewhere in the focal meadow helps predict next-year detection. There is less consistent incremental information in the sampled external meadow network. This pattern also occurs outside recent regional wave extremes.

## Design and data

Use the v349–370 pinned Northeast Pacific animal and habitat inputs. The [transect survey](https://github.com/lillian-aoki/EelgrassEpifaunaDisease/tree/3bed8c8ac81ed2ab6a13e1ddab45b3c5c682f517/data/input) and [epifaunal counts](https://github.com/kskoehler10/Epifauna-group/tree/feaa0d661a244987dc9a890685e6508856e17a7b) are linked by transect code. A line is a matched survey code and tidal band. Exact quadrats and marked animals were not tracked. Site-level detection elsewhere means at least one individual in a different line at the same site in the previous survey.

Rebuild data/371/routes.csv with analysis/371_routes.py and the eight US Census TIGER 2020 water layers from v370. The workflow consumes the frozen route table. The table contains 45 unordered pairs at two grid resolutions. Use 50 m eight-neighbour shortest water paths, no diagonal corner cutting and a 6 km buffer. Exclude SD.C because its snap exceeds 250 m. Oregon routes between estuaries exit the mapped domain, so infinite paths contribute zero to the proxy. They are not proof of isolation. External supply is the sum over other sampled regional meadows of previous-year mean conspecific counts times exp(−water distance / 5 km). The 2 and 10 km scales and 100 m grid are sensitivity checks. No transport velocity is inferred. A separate unweighted mean comparison adds BC. Alaska lacked a 2020 survey.

Fit 2019 → 2020 and forecast 2020 → 2021. Exclude the evaluation meadow from training responses, training regional species eligibility and donor counts. At prediction time use only prior counts for each eligible species, defined by detection in the region the previous year among the 23 taxa in V. No threshold based on 2021 counts. The test comprises 93 transect codes × region-specific species pools, 810 records at 19 meadows and 17 eligible species (16 detected in 2021). Sampled meadows are the available proxy for potential external sources. Unobserved neighbouring habitat is omitted.

Ridge logistic detection and linear log(1 + abundance) models include species, region, tidal band, prior focal abundance and presence, prior sampling effort and habitat (shoot density, macroalgae, epiphytes, blade measure). Use training medians and missing indicators, a standard deviation floor of 0.5 and penalty 5. For each source add its log(1 + mean or weighted count) and detection indicator. Score mean squared errors within meadow and give each meadow equal weight. The 4,999 resamples of held-out meadow losses describe variability conditional on fitted folds. Shared regional histories limit independence. The predictive test is a single temporal split.

## Results

| 2020 target line zero | Detected elsewhere in meadow | Undetected elsewhere |
|---|---:|---:|
| All | 67/183 | 25/334 |
| Bodega area | 32/111 | 16/222 |
| Oregon | 7/14 | 4/24 |
| San Diego | 18/34 | 5/67 |
| Washington | 10/24 | 0/21 |
| Following a wave-window extreme | 31/92 | 14/168 |
| Neither window extreme | 18/47 | 7/91 |
| Target also zero in 2019 | 40/117 | 20/280 |
| Entire sampled meadow zero in 2019, target zero in 2020 | 25/80 | 19/241 |

The descriptive linear probability contrast adjusts for transect and region × species fixed effects and log external supply, weighting each meadow × species equally among prior zeros. It is +18.2 percentage points (+11.9 to +23.7 across site omissions), +16.4 after requiring two target zeros and +18.4 in the following-year subset. These are associations. Variables shared by a species and a meadow, including habitat suitability and imperfect detection, can generate the same pattern.

| Held-out Brier score | Constant training prevalence | External | Within | Both |
|---|---:|---:|---:|---:|
| All | .232 | .243 | .217 | .213 |
| Prior zero | .182 | .210 | .186 | .178 |
| Following year | .226 | .297 | .262 | .259 |
| Reduced covariates, all | .232 | .206 | .183 | .186 |
| Reduced covariates, following year | .226 | .248 | .216 | .223 |

Adding within-meadow observations to external predictions lowers Brier loss by 12.4% (18/19 sites, mean difference .0302, site bootstrap .0182–.0441). Conversely adding external observations to within-meadow predictions lowers loss by 1.8% (9/19, difference .0040, −.0011 to .0094). The within addition remains useful with a whole region withheld from training (15.8%) and after excluding Caprella from scoring (11.7%). With BC included and external supply unweighted, 24 meadows and 118 lines give 7.3% improvement over the external model. Log abundance error in the full joint model exceeds constant prediction, so the result is stronger for detection than counts.

Within-source improvements were similar for swimmer and crawler test rows (13.1% and 12.9%). The adjusted swimmer-only association is unidentified without Bodega. No evidence here identifies a specific advantage of swimming. The following-year subset spans only Bodega and Oregon and includes 8 meadows. Its full model performs worse than constant prevalence and a reduced model omitting habitat and sampling effort performs better. The subset cannot establish a wave-specific recovery mechanism. The recorded wave windows cover only the 14 days before each survey, with the same rules as v370.

Outputs are results/sources371.json and forecast371.csv in the [workflow artifact](https://github.com/zuizui0223/Tampa/actions/runs/52552059096). In tests, each pair gives [eligible rows, positive outcomes], first without local detection then with it. Loss comparison arrays give [mean reduction, sites improved, lower and upper bootstrap quantiles].