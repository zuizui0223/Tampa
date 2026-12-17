# 331 | Size dependence of mesograzer loss under experimental eelgrass thinning

[Source](https://www.bco-dmo.org/dataset/724015) · [Original study](https://doi.org/10.1002/ecy.3316) · [Code](../analysis/331_size_risk.py) · [Results](../results/risk331.json) · [Replay](https://github.com/zuizui0223/Tampa/actions/runs/49990046148)

![Size slopes and treatment contrast](../results/risk331.svg)

## Question and scope

Does thinning change how 24-hour loss varies with tethered prey size? The experiment manipulated shoot density. Prey size was observational. The archive labels size in mm without a separate measurement timestamp. Missing animals count as consumed under the source protocol. Tethering restricts escape and cannot establish free habitat choice.

Of 2,666 records, 2,395 have size, including 641 survivors and 1,754 losses. Require at least two size values per position and treatment combination. BB lacks interior size measurements, VA lacks all sizes and WA has constant size. Retain 2,213 records at 14 sites. OR lacks six sizes. CR, FR and NC have 100% loss, so they contribute zero observed gradients and little information about underlying size variation.

## Analysis

Standardize measured size within each site. For each site, position and treatment, regress the loss indicator multiplied by 100 on standardized size with an intercept. Average the edge and interior slopes with equal weights and take treatment differences within site. Summaries weight sites equally. Use 49,999 whole-site bootstrap draws. Units are percentage points per local SD. These linear gradients describe associations across the sampled size range.

| Contrast | Mean | 95% interval |
|---|---:|---:|
| Ambient slope | −2.48 | −4.95 to −0.44 |
| 50% slope | −2.68 | −6.58 to 0.81 |
| 80% slope | −0.67 | −4.61 to 3.45 |
| 50% minus ambient | −0.20 | −4.86 to 4.68 |
| 80% minus ambient | +1.80 | −2.56 to 6.56 |

Treatment-specific gradients predicted held-out site slopes worse than a common gradient (RMSE 7.04 versus 6.75, improved at 3/14 sites). This evaluates transfer of slopes. The response for validation is an estimated site slope, with sampling noise.

## Sensitivity and decision

The pooled estimate of −1.94 [−3.87, −0.15] is tentative. Exact two-sided site sign flips under a symmetric null gave p = 0.072. Excluding OR gave −1.53 [−3.45, 0.19]. Demeaning within nominal tether keys and pooling size variation gave −1.53 [−3.64, 0.47]. Tether keys may not uniquely identify plots across trials. For the 80% contrast, restricting the reported range to 2–20 mm reduced the estimate to +0.22 [−4.12, 4.87]. All are exploratory checks.

The experiment gives no reliable evidence that thinning modifies the size gradient. A general size association is uncertain. The 2014 sieve medians in 330 and these experimental outcomes concern different years, organisms and processes. Avoid combining them into a causal mechanism.

Run python analysis/331_size_risk.py from the repository root. The script checks the published MD5. Run python analysis/plot331.py to draw the figure from the archived results.