#!/usr/bin/env python3
"""Japan: disjoint adjacent-year panels, coherent station-level time-shift null,
and locality heterogeneity. Exploratory follow-up of 282, not causal compensation."""
import collections as C,importlib.util,itertools,json,math
from pathlib import Path
import numpy as np
sp=importlib.util.spec_from_file_location('m282',Path(__file__).with_name('282_japan_station_turnover.py'));m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m)
O=Path('japan_compensation');O.mkdir(exist_ok=True)
R=3999
REG={'Aininkappu, Akkeshi':'Akkeshi','Lake Akkeshi-ko, Akkeshi':'Akkeshi','Kirikiri, Otsuchi':'Otsuchi','Nebama, Otsuchi':'Otsuchi'}
def reg(s):return REG.get(s,s)
def balanced(d):return np.minimum(np.maximum(d,0).sum(-1),np.maximum(-d,0).sum(-1))
def delta(a,b):return b['x'].mean(0)-a['x'].mean(0)
def eligible(a,b,exact=False):
    return b['year']-a['year']==1 and a['panel']==b['panel'] and m.dist(a,b)<=(0 if exact else 100) and m.season(a,b)<=45 and abs(a['dep']-b['dep'])<=1
def pairs(v,exact=False):
    g=C.defaultdict(list)
    for x in v:g[(x['site'],x['station'],x['year'])].append(x)
    s=C.defaultdict(list)
    for k,z in g.items():
        if len(z)==1:s[k[:2]].append(z[0])
    out=[];segments=[]
    for k,z in sorted(s.items()):
        z=sorted(z,key=lambda x:x['year']);cur=[z[0]]
        for a,b in zip(z,z[1:]):
            if eligible(a,b,exact):
                out.append((a,b));cur.append(b)
            else:
                if len(cur)>=5:segments.append(cur)
                cur=[b]
        if len(cur)>=5:segments.append(cur)
    return out,segments
def qtile(x):return np.quantile(x,[.025,.975]).tolist()
def weighted_panels(rows):
    # Equal regional weight, equal station weight within region, then equal contrasts.
    groups=C.defaultdict(lambda:C.defaultdict(list))
    for a,b,obs,null in rows:groups[reg(a['site'])][(a['site'],a['station'])].append((obs,null))
    out={};A=[];B=[]
    for k,st in sorted(groups.items()):
        obs=np.array([np.mean([x[0] for x in v]) for v in st.values()])
        z=np.array([np.mean([x[1] for x in v],axis=0) for v in st.values()])
        v=float(obs.mean());n=z.mean(0)
        out[k]={'stations':len(st),'pairs':sum(map(len,st.values())),'observed':v,'null_mean':float(n.mean()),'null95':qtile(n),'excess':float(v-n.mean()),'conditional_p':float((1+(n>=v-1e-12).sum())/(len(n)+1))}
        A.append(v);B.append(n)
    if not A:return {'regions':{}}
    a=float(np.mean(A));b=np.mean(B,axis=0)
    return {'regions':out,'equal_region_observed':a,'equal_region_null_mean':float(b.mean()),'equal_region_excess':float(a-b.mean()),'conditional_p':float((1+(b>=a-1e-12).sum())/(len(b)+1)),'null95':qtile(b),'leave_one_region_excess':[float(np.mean([A[i]-B[i].mean() for i in range(len(A)) if i!=j])) for j in range(len(A))] if len(A)>1 else []}
def sampling_null(ps,seed):
    rng=np.random.default_rng(seed);rows=[]
    for a,b in ps:
        x=a['x'];y=b['x'];z=np.r_[x,y];tot=z.sum(0);n=len(x)
        obs=float(balanced(delta(a,b)))
        pick=np.argsort(rng.random((R,len(z))),axis=1)[:,:n]
        s=z[pick].sum(1);null=balanced((tot-2*s)/n)
        rows.append((a,b,obs,null))
    return weighted_panels(rows)
def shift_null(seg,seed):
    # Each species' annual increments independently circular-shifted in a segment.
    # Retain marginal temporal increment distribution and cyclic ordering, erase alignment.
    # Center increments; negative covariance means temporal cancellation of deviations.
    rng=np.random.default_rng(seed);rows=[];details=[]
    for z in seg:
        d=np.diff(np.array([x['x'].mean(0) for x in z]),axis=0)
        d=d-d.mean(0);var=float(np.sum(d*d))
        if var<=1e-10 or sum(np.sum(d*d,axis=0)>1e-10)<2:continue
        T,S=d.shape
        obs=float(1-np.sum(d.sum(1)**2)/var)
        shifts=rng.integers(0,T,size=(R,S))
        a=d[(np.arange(T)[None,:,None]+shifts[:,None,:])%T,np.arange(S)[None,None,:]]
        null=1-(a.sum(2)**2).sum(1)/var
        rows.append((z[0],z[-1],obs,null))
        details.append({'site':z[0]['site'],'station':z[0]['station'],'years':[x['year'] for x in z],'varying_species':int(sum(np.sum(d*d,axis=0)>1e-10)),'cancellation_index':obs,'null_mean':float(null.mean())})
    return weighted_panels(rows)|{'segments':len(rows),'details':details}
def locality(ps,names):
    out={}
    for site in sorted({a['site'] for a,b in ps}):
        z=[(a,b) for a,b in ps if a['site']==site];led=C.defaultdict(lambda:[0.,0.,0,0])
        for a,b in z:
            d=delta(a,b);p=a['x'].mean(0);q=b['x'].mean(0)
            for i,t in enumerate(a['panel']):
                led[t][0]+=max(d[i],0);led[t][1]+=max(-d[i],0)
                led[t][2]+=int(p[i]>0);led[t][3]+=int(q[i]>0)
        out[site]={'pairs':len(z),'species':{names[t]:{'gross_gain':v[0],'gross_loss':v[1],'occupied_station_year_before':v[2],'occupied_station_year_after':v[3]} for t,v in led.items() if v[2]+v[3]>0}}
    return out
if __name__=='__main__':
    a,q,names=m.load();v=m.visits(a,q);assert len(v)==640
    ps,segs=pairs(v);assert len(ps)==476
    out={'source_sha256':m.HASH,'disjoint_sampling_null':{},'time_shift':{},'locality_species':locality(ps,names),'limits':['Disjoint parity panels within station avoid reusing a station visit in the same simulation; the two panels are not independent confirmation. Whole-quadrat label exchangeability and independent randomization across disjoint pairs assume sampling-only no change; spatially correlated sampling and simultaneous regional shocks are not modeled. Conditional p is not a population-level independent-sites test. Equal region then station weighting; Akkeshi and Otsuchi combine their two localities.','Circular shifts of centered annual increments within >=5 contiguous visits preserve marginal increments but assume cyclic stationarity; shared environmental drivers and observation errors can induce covariance. Cancellation index >0 means summed fluctuations smaller than independent-species variance, not causal interaction or direct evidence of stability in actual union occupancy.','Response-open after prior outcomes, no correction for all historical exploratory decisions. Species gain/loss by locality is descriptive, not direct replacements or causal effects. No species trait inferred from these outcomes.']}
    for exact in [False,True]:
        p,s=pairs(v,exact);label='exact' if exact else 'primary'
        out['disjoint_sampling_null'][label]={str(parity):sampling_null([(a,b) for a,b in p if a['year']%2==parity],20261202+parity) for parity in [0,1]}
        out['time_shift'][label]=shift_null(s,20261203)
    (O/'results.json').write_text(json.dumps(out,indent=2,ensure_ascii=False,allow_nan=False)+'\n')
    summary=out|{'time_shift':{k:{x:y for x,y in z.items() if x!='details'} for k,z in out['time_shift'].items()}}
    print('JAPAN_COMP_JSON '+json.dumps(summary,ensure_ascii=False,allow_nan=False),flush=True)
