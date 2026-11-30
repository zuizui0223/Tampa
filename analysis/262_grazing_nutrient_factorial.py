#!/usr/bin/env python3
"""Published treatment-summary contrasts: no manufactured raw data or covariance."""
import json,math,sys
from pathlib import Path
O=Path('grazer_nutrient');O.mkdir(exist_ok=True)
# Shaughnessy 2021 Results, Exp1, mean treatment beta relative to CO; 90% marginal intervals.
B={'shoot_density':{'clip':[.076,-.048,.199],'feces':[-.053,-.176,.070],'both':[.259,.135,.382]},'flower_density':{'clip':[-.001,-.122,.103],'feces':[.070,-.036,.175],'both':[.135,.035,.235]},'aboveground_mass':{'clip':[-.004,-.116,.108],'feces':[-.035,-.146,.077],'both':[.096,-.016,.208]},'belowground_mass':{'clip':[.139,-.002,.280],'feces':[.007,-.134,.148],'both':[.125,-.016,.265]}}
# Qin et al 2021 Table1. Treatment order control,N,P,N+P.
Q={'vegetative_density':[126,198,154,206],'peak_reproductive_density':[5.5,19.0,11.8,8.8],'peak_flowering_frequency_pct':[3.9,6.5,6.0,3.0],'total_areal_biomass':[226.8,391.9,242.6,388.5],'total_areal_productivity':[3.5,5.8,4.1,5.8],'per_plant_productivity':[30.2,29.8,27.8,30.7]}
def brant(a):
    c,f,b=(a[k] for k in ('clip','feces','both'))
    return {'joint_minus_sum':b[0]-c[0]-f[0],'feces_increment_with_clip':b[0]-c[0],'clip_increment_with_feces':b[0]-f[0],'rectangular_marginal_interval_envelope':[b[1]-c[2]-f[2],b[2]-c[1]-f[1]]}
def qin(x):
    c,n,p,b=x
    return {'relative_to_control':[v/c for v in x],'NP_over_N':b/n,'P_increment_without_N':p-c,'P_increment_with_N':b-n,'additive_interaction':b-n-p+c,'multiplicative_interaction_ratio':b*c/(n*p),'log_interaction':math.log(b*c/(n*p))}
out={'brant_source':'10.1002/ecs2.3690 Results Experiment 1, Fig3 model coefficients','brant_inputs':B,'brant':{k:brant(v) for k,v in B.items()},'qin_source':'10.1093/icesjms/fsab031 Table1 and Results','qin_inputs':Q,'qin':{k:qin(v) for k,v in Q.items()},'potential_seed_N':4109,'potential_seed_other_treatments_range':[919,1191],'other_over_N_seed_range':[919/4109,1191/4109],'limits':['Published summary arithmetic only. Brant coefficients standardized within endpoint and based on additive treatment/time model, not newly estimated factorial model. Difference of three coefficients is a contrast on fitted scale, not significance, not natural feedback mediation. Rectangle of marginal 90% intervals is not a confidence interval. Covariance unknown. Different outcome standardizations prohibit cross-endpoint effect magnitude comparisons.','Qin whole-period vegetative means versus peak reproductive densities/frequencies are different estimands, not concurrent allocation or realized seeds. Factorial contrasts are descriptive treatment summaries; no covariance or raw replicate data, no new significance test. Potential seed production is not measured released viable seed or recruitment. N/P experiment is not animal feces intervention.','Prior studies already documented combined grazing/feces response and N versus N+P reproductive differences. Added arithmetic isolates interaction contrast; do not claim novel mechanism or pool the studies.']}
(O/'summary.json').write_text(json.dumps(out,indent=2)+'\n');print('FACTOR_JSON '+json.dumps(out))
