#!/usr/bin/env python3
"""294: exact observed source-frequency balance and directional change.
Response-open stricter support diagnostic of 293, not a new independent test.
"""
import collections as C,importlib.util,itertools,json
from pathlib import Path
import numpy as np
sp=importlib.util.spec_from_file_location('m293',Path(__file__).with_name('293_continuous_life_history_dynamics.py'));m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m)
O=Path('exact_frequency_life_history');O.mkdir(exist_ok=True)
def feature(n,c,n1,c1):
    u=c/n;v=c1/n1;d=v-u
    g,l=m.null_amp(n,n1,c+c1)
    return np.array([u,max(d,0),max(-d,0),max(d,0)-g,max(-d,0)-l,d*d-u*(1-u)/(n-1)-v*(1-v)/(n1-1),d])
def collect(seg,traits,tol):
    rows=[]
    for s in seg:
        n=s['n'];c=s['counts'];tax=s['taxa']
        for i in range(len(n)-1):
            n0,n1=int(n[i]),int(n[i+1])
            if min(n0,n1)<10:continue
            # Eligibility uses current observed counts only; both species recorded,
            # neither saturated, shared location/year/point count and matched baseline.
            ff={j:feature(n0,int(c[i,j]),n1,int(c[i+1,j])) for j,t in enumerate(tax) if t in traits and 0<c[i,j]<n0}
            for a,b in itertools.combinations(ff,2):
                if traits[tax[a]]==traits[tax[b]]:continue
                if traits[tax[a]]>traits[tax[b]]:a,b=b,a
                if abs(ff[a][0]-ff[b][0])>tol+1e-12:continue
                rows.append({'region':s['region'],'station':str(s['station']),'year':int(s['years'][i+1]),'pair':tax[a]+' | '+tax[b],
                 'distance':traits[tax[b]]-traits[tax[a]],'mass':1.,'fast':ff[a],'slow':ff[b],'diff':ff[a]-ff[b]})
    return rows
def main():
    jj,ja=m.m.japan();tm,ta=m.m.tampa();out={}
    for name,sets,traits in [('Japan',{'primary':jj['primary'],'exact':jj['exact']},m.JP),('Tampa',{'primary':tm(10,45),'season90':tm(10,90)},m.TB)]:
        out[name]={}
        for label,seg in sets.items():
            for tol in (0.,.05,.10):
                z=collect(seg,traits,tol)
                out[name][label+'_'+str(tol)]={'all':m.summaries(z),'pair_specific':{p:m.summaries([r for r in z if r['pair']==p]) for p in sorted({r['pair'] for r in z})}}
    data={'source_audit':{'Japan':ja,'Tampa':ta},'panels':out,'limits':['Response-open stricter follow-up to 293, not independent confirmation. Match full source survey frequency within 0/5/10 percentage points; both taxa actually detected and neither saturated, same station and year, source and target >=10 sampled points. No source-anchor subsampling. Source eligibility outcome blind. Exact count balance does not guarantee latent-frequency balance, and conditioning on observed frequency can induce regression to the mean.','Same n for co-sampled species in each year. Sampling-only hypergeometric exchangeability reference and binomial squared-change correction assume independent exchangeable placements; actual spatial autocorrelation and protocol differences unresolved. These are descriptive observed-frequency increments and conditional station-bootstrap contrasts, not demographic rates or recovery after known disturbances.','Retain all matching species pairs, equal pair/year/station/region weights, report support and source balance. Species classifications imported from 293; no genus extrapolation. No protected manuscript changes.']}
    (O/'results.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    summary={d:{k:{'all':v['all'],'pair_specific':{p:{x:y for x,y in z.items() if x in ('pair_year_rows','stations','regions','fast_minus_slow','sampling_adjusted_amplitude_difference','conditional_amplitude_bootstrap95')} for p,z in v['pair_specific'].items()}} for k,v in ps.items()} for d,ps in out.items()}
    print('EXACT_LIFE_JSON '+json.dumps(data|{'panels':summary},allow_nan=False),flush=True)
if __name__=='__main__':main()
