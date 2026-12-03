#!/usr/bin/env python3
"""291: matched sampling effort, within-station taxon annual transitions.
Compare a single detection in k sampled units vs zero, beyond fixed local
frequency distribution under joint year-order permutation with endpoints fixed.
Not a causal remnant, demographic or detection-corrected occupancy model.
"""
import collections as C,datetime as D,importlib.util,itertools,json,math,sys
from pathlib import Path
import numpy as np
ROOT=Path(__file__).parent
def loadmod(name,path):
    s=importlib.util.spec_from_file_location(name,ROOT/path);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
jp=loadmod('j291','283_japan_compensation_nulls.py')
tb=loadmod('t291','05_community_compensation.py')
O=Path('cross_region_low_frequency');O.mkdir(exist_ok=True)
R=3999
def comb(n,k):return math.comb(n,k) if 0<=k<=n else 0
def hprob(n,c,k):
    assert 0<=c<=n and 2<=k<=n
    den=comb(n,k)
    a=comb(n-c,k)/den;b=c*comb(n-c,k-1)/den
    return a,b,max(0.,1-a-b)
def selftest():
    assert hprob(20,0,10)==(1.,0.,0.)
    assert hprob(20,1,10)==(.5,.5,0.)
    assert hprob(20,20,10)==(0.,0.,1.)
    for n in (5,10,20):
        for c in range(n+1):
            a,b,d=hprob(n,c,5)
            assert abs(a+b+d-1)<1e-12 and min(a,b,d)>=0
def japan():
    a,q,names=jp.m.load();v=jp.m.visits(a,q);assert len(v)==640
    out={}
    for ex in (False,True):
        _,seg=jp.pairs(v,ex);rows=[]
        for s in seg:
            rows.append({'region':jp.reg(s[0]['site']),'station':(s[0]['site'],s[0]['station']),
              'taxa':[names[t] for t in s[0]['panel']],'years':[z['year'] for z in s],
              'n':[20]*len(s),'counts':np.array([z['x'].sum(0) for z in s],int)})
        out['exact' if ex else 'primary']=rows
    return out,{'station_visits':len(v),'source_sha256':jp.m.HASH}
def tampa():
    raw={n:tb.fetch(tb.FILES[n]) for n in ('event','occurrence')}
    candidates,children,child_to_parent=tb.parse_event(raw['event'])
    _,occ=tb.parse_occurrence(raw['occurrence'],child_to_parent)
    groups=C.defaultdict(list)
    for pid,p in candidates.items():
        ids=children[pid];assert len(set(ids))==len(ids)
        c=[sum(bool(occ[x].get(k,[])) for x in ids) for k in tb.SPECIES]
        groups[(p['node_id'],p['year'])].append(dict(p,n=len(ids),c=c))
    assert len(candidates)==1497 and len(groups)==1480
    by=C.defaultdict(list)
    for (node,year),v in groups.items():
        if len(v)==1:by[node].append(v[0])
    def eligible(a,b,k,season):
        if b['year']-a['year']!=1 or a['water_body']!=b['water_body'] or min(a['n'],b['n'])<k:return False
        def day(r):
            d=D.date.fromisoformat(r['date']);return D.date(2000,d.month,d.day).timetuple().tm_yday
        d=abs(day(a)-day(b));return min(d,366-d)<=season
    def make(k,season):
        seg=[]
        for node,v in sorted(by.items()):
            v=sorted(v,key=lambda a:a['year']);s=[v[0]]
            def append(s):
                if len(s)>=5 and min(z['n'] for z in s)>=k:
                    seg.append({'region':s[0]['water_body'],'station':node,'taxa':list(tb.SPECIES.values()),
                        'years':[z['year'] for z in s],'n':[z['n'] for z in s],'counts':np.array([z['c'] for z in s],int)})
            for a,b in zip(v,v[1:]):
                if eligible(a,b,k,season):s.append(b)
                else:append(s);s=[b]
            append(s)
        return seg
    return make,{'visits':len(candidates),'annual_units':len(groups),'single_visit_annual_units':sum(map(len,by.values())),
        'sample_size_histogram':dict(C.Counter(str(v[0]['n']) for v in groups.values() if len(v)==1)),
        'source_commit':tb.COMMIT,'source_blobs':{n:tb.FILES[n]['blob'] for n in raw}}
def panel(s,k,mode,rng,block):
    n=np.array(s['n']);c=s['counts'];T,S=c.shape
    if min(n)<k:return []
    f=c/n[:,None]
    probs=np.array([[hprob(int(n[i]),int(c[i,j]),k) for j in range(S)] for i in range(T)])
    if mode=='rarefy':
        w=probs[:,:,:2]  # zero / exactly one of k
    elif mode=='full':
        w=np.stack((c==0,(c>0)&(f<=.10+1e-12)),axis=-1).astype(float)
    else:raise ValueError(mode)
    # Fix both endpoints, ensuring denominator support remains exactly invariant.
    mass=w[:-1].sum(0);use=(mass[:,0]>=1-1e-12)&(mass[:,1]>=1-1e-12)
    if not use.any():return []
    w=w[:,use];mass=mass[use];p=probs[:,use]
    y=np.stack((f[:,use],1-p[:,:,0],p[:,:,2]),axis=-1)
    pidx=np.tile(np.arange(T),(R+1,1))
    if block==0:pidx[1:,1:-1]=1+np.argsort(rng.random((R,T-2)),axis=1)
    else:
        for i in range(1,T-1,block):
            j=min(i+block,T-1);pidx[1:,i:j]=i+np.argsort(rng.random((R,j-i)),axis=1)
    # same annual permutations for all taxa, preserving within-year assemblages.
    ww=w[pidx[:,:-1]];yy=y[pidx[:,1:]]
    assert np.allclose(ww.sum(1),mass[None,:,:])
    rates=np.einsum('rtsc,rtsd->rscd',ww,yy)/mass[None,:,:,None]
    obs=rates[0];diff=rates[:,:,1,:]-rates[:,:,0,:]
    return [{'region':s['region'],'station':s['station'],'taxon':t,'T':T,'years':[s['years'][0],s['years'][-1]],'mass':mass[j].tolist(),
          'actual_source_zero_years':int((c[:-1,i]==0).sum()),
          'actual_source_positive_low_years':int(((c[:-1,i]>0)&(f[:-1,i]<=.10+1e-12)).sum()),
          'observed_rates':obs[j],'contrast':diff[:,j,:]}
          for j,(i,t) in enumerate((i,t) for i,t in enumerate(s['taxa']) if use[i])]
def summarize(z):
    if not z:return {'status':'no_common_support'}
    g=C.defaultdict(lambda:C.defaultdict(list))
    for r in z:g[r['region']][str(r['station'])].append(r)
    reg={};obs={}
    for r,stations in sorted(g.items()):
        reg[r]=np.mean([np.mean([x['contrast'] for x in v],axis=0) for v in stations.values()],axis=0)
        obs[r]=np.mean([np.mean([x['observed_rates'] for x in v],axis=0) for v in stations.values()],axis=0)
    a=np.mean(list(reg.values()),axis=0);mu=a[1:].mean(0);d=a[0]-mu
    def f(x):
        mu=x[1:].mean(0)
        return {'observed_contrast':x[0].tolist(),'null_mean':mu.tolist(),'excess':(x[0]-mu).tolist(),
         'null95':np.quantile(x[1:],[.025,.975],axis=0).tolist()}
    return {'taxon_segments':len(z),'stations':sum(len(s) for s in g.values()),'regions':len(g),'source_effective_mass':np.sum([r['mass'] for r in z],axis=0).tolist(),
        'taxon_segments_with_actual_source_zero':sum(r['actual_source_zero_years']>0 for r in z),
        'taxon_segments_with_actual_source_low':sum(r['actual_source_positive_low_years']>0 for r in z),
        'taxa':dict(C.Counter(r['taxon'] for r in z)),'equal_region_observed_rates_zero_low':np.mean(list(obs.values()),axis=0).tolist(),
        **f(a),'p_primary_positive_excess':float((1+np.count_nonzero(a[1:,0]>=a[0,0]-1e-12))/(R+1)),
        'p_primary_two_sided':float((1+np.count_nonzero(abs(a[1:,0]-mu[0])>=abs(d[0])-1e-12))/(R+1)),
        'by_region':{k:f(v)|{'stations':len(g[k]),'taxon_segments':sum(len(t) for t in g[k].values()),'observed_rates_zero_low':obs[k].tolist()} for k,v in reg.items()},
        'leave_region_out_primary_excess':{k:float(np.mean([v[0,0]-v[1:,0].mean() for r,v in reg.items() if r!=k])) for k in reg if len(reg)>1}}
def analyze(seg,k,mode,block):
    rng=np.random.default_rng(291)
    z=[r for s in seg for r in panel(s,k,mode,rng,block)]
    return summarize(z)|{'available_segments':len(seg),'k':k,'mode':mode,'block':block}
def main():
    selftest()
    jj,ja=japan();tm,ta=tampa()
    out={'source_audit':{'Japan':ja,'Tampa':ta},'endpoint_order':['next_full_frequency','next_k_sample_detection','next_k_sample_ge2'],
        'panels':{},'limits':['Tampa uses source convention no recorded target occurrence at a sampled point = recorded zero, four named taxa only; Japan explicit assessments, random quadrats. Different sampling designs and taxa, not equal ecological density. Single survey per Tampa station-year; contiguous >=5 visits, same bay, seasonal gap <=45 days (90 sensitivity); Japanese existing spatial, seasonal, depth and taxon-panel gates.','Exact hypergeometric rarefaction weights condition on observed finite samples; source 0 vs 1 of k, not true absence versus latent survival. Target is observed full frequency or rarefied detection. Full-sample 0 vs >0 to 10% sensitivity uses measured counts, not equal-effort bins.','Condition on fixed endpoints and jointly permute interior annual vectors within station segments. Marginal source/target distributions and annual cooccurrence preserved; excludes changing long-term frequency as sole explanation only in blocked sensitivity. Spatial sampling and common environmental shocks are not modeled; reference p conditional, not independent regional inference.','All taxon segments with >=1 effective source opportunity in each state; equal region/station/segment-taxon weighting. Rarefied low category may arise by subsampling a higher-frequency source; report actual source zero/low support and full-count sensitivity. No mechanism, restoration efficacy or true local extinction inference. Exploratory follow-up after earlier results; no protected manuscript changes.']}
    for name in ('Japan','Tampa'):
        d={}
        for lab in ('primary','strict'):
            for k in (5,10,20):
                seg=(jj['exact' if lab=='strict' else 'primary'] if name=='Japan' else tm(k,45 if lab=='primary' else 90))
                for mode,block in [('rarefy',0),('rarefy',3),('full',0)]:
                    if mode=='full' and k!=10:continue
                    if lab=='strict' and k!=10:continue
                    key=f'{("season90" if name=="Tampa" and lab=="strict" else lab)}_k{k}_{mode}_block{block}'
                    d[key]=analyze(seg,k,mode,block)
        out['panels'][name]=d
    (O/'results.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print('LOW_FREQ_JSON '+json.dumps(out,allow_nan=False),flush=True)
if __name__=='__main__':main()
