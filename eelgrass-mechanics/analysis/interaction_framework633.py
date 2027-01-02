"""Derive descriptive two-channel contrasts from frozen v495 results.
No new data, fitted models or inference about realized host fitness.
Run from eelgrass-mechanics with python analysis/interaction_framework633.py.
"""
import json
from pathlib import Path

p=Path("results")
s=json.loads((p/"select495.json").read_text())["495"]
rows=[]
for panel in ("all","BB","OR","SD","WA","clean"):
    e=next(r[2] for r in s if r[:2]==[panel,"soft_minus_stiff_epi"])
    l=next(r[2] for r in s if r[:2]==[panel,"soft_minus_stiff_eel"])
    for forcing,(x,y) in enumerate(zip(e,l)):
        rows.append(dict(panel=panel,forcing=forcing,epiphyte_pp=x,leaf_pp=y,
                         common_pp=(x+y)/2,selective_pp=(x-y)/2,
                         normalized_cost_threshold=x/y if x>0 and y>0 else None))
r=next(r for r in rows if r["panel"]=="all" and r["forcing"]==3)
regions=[r for r in rows if r["panel"] in ("BB","OR","SD","WA") and r["forcing"]==3]
result={"source":"results/select495.json, v495 paired half-minus-twice EI contrasts; percentage points",
        "definition":"A=(delta_E+delta_L)/2; S=(delta_E-delta_L)/2; threshold=delta_E/delta_L only where both gains positive. These are descriptive indices, not net host effects.",
        "rows":rows,
        "strong_forcing":r,
        "strong_region_threshold_range":[min(x["normalized_cost_threshold"] for x in regions),max(x["normalized_cost_threshold"] for x in regions)],
        "strong_region_max_abs_role_difference_pp":max(abs(x["epiphyte_pp"]-x["leaf_pp"]) for x in regions)}
(p/"interaction_framework633.json").write_text(json.dumps(result,indent=2)+"\n")
print(json.dumps({k:result[k] for k in ("strong_forcing","strong_region_threshold_range","strong_region_max_abs_role_difference_pp")},indent=2))
