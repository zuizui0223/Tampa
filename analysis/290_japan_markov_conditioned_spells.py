#!/usr/bin/env python3
"""290: exact first-order transition-conditioned null for observed annual spells.
A stationary two-state Markov model gives equal likelihood to all sequences with
the same initial state and four transition counts, whatever the transition rates.
Condition on these counts, not only on station/taxon prevalence.
"""
import collections as C, functools, importlib.util,itertools,json,math
from pathlib import Path
import numpy as np
sp=importlib.util.spec_from_file_location('m283',Path(__file__).with_name('283_japan_compensation_nulls.py'));m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m)
O=Path('japan_markov_spells');O.mkdir(exist_ok=True)
R=3999
def transitions(x):
    return tuple(int(z) for z in np.bincount(2*x[:-1]+x[1:],minlength=4))
def compositions(n,k):
    if k==0:
        if n==0:yield ()
        return
    if n<k:return
    for cuts in itertools.combinations(range(1,n),k-1):
        yield tuple(b-a for a,b in zip((0,)+cuts,cuts+(n,)))
@functools.lru_cache(maxsize=None)
def space(T,first,tt):
    n00,n01,n10,n11=tt
    end=first+n01-n10;assert end in (0,1)
    ones=n01+n11+first;zeros=T-ones
    r0=n10+1-first;r1=n01+first
    assert r0+r1==n01+n10+1
    # All positive compositions of each state's total across its fixed runs.
    a=list(compositions(zeros,r0));b=list(compositions(ones,r1))
    assert len(a)*len(b)<=200000
    z=[]
    for u,v in itertools.product(a,b):
        q=[iter(u),iter(v)];x=[]
        for i in range(r0+r1):
            s=(first+i)%2;x.extend([s]*next(q[s]))
        assert len(x)==T and x[-1]==end and transitions(np.array(x))==tt
        z.append(tuple(x))
    return np.array(z,dtype=np.int8)
def spell_stats(x):
    # columns: completed zero spells of lengths 1,2,>=3; completed total;
    # at-risk zero intervals since last detection, split 1 vs 2+ years,
    # and corresponding returns. Left-censored runs are excluded.
    obs=False;age=0;v=np.zeros(8,float)
    for i,s in enumerate(x):
        if s==1:obs=True;age=0
        elif obs:
            age+=1
            if i+1<len(x):
                nxt=int(x[i+1]);j=0 if age==1 else 1
                v[4+2*j]+=1;v[5+2*j]+=nxt
                if nxt:v[min(age,3)-1]+=1;v[3]+=1
    return v
def selftest():
    for T in range(5,9):
        allx=C.defaultdict(list)
        for a in itertools.product((0,1),repeat=T):allx[(a[0],transitions(np.array(a)))].append(a)
        for (f,t),v in allx.items():
            z=space(T,f,t)
            assert sorted(map(tuple,z.tolist()))==sorted(v)
    assert spell_stats([0,1,0,0,1,0,1,0,0]).tolist()==[1,1,0,2,3,1,2,1]
def prepare(seg,k):
    a=np.array([z['x'].sum(0)>=k for z in seg],dtype=np.int8)
    out=[]
    for i,t in enumerate(seg[0]['panel']):
        x=a[:,i];D=int(x.sum());T=len(x)
        if D<2 or T-D<2:continue
        o=spell_stats(x)
        if not o[3]:continue
        v=space(T,int(x[0]),transitions(x))
        z=np.array([spell_stats(y) for y in v])
        assert np.all(z[:,3]==o[3])
        if not np.any(np.all(v==x,axis=1)):raise AssertionError('observed not in null')
        out.append({'region':m.reg(seg[0]['site']),'station':(seg[0]['site'],seg[0]['station']),'taxon':t,'years':[seg[0]['year'],seg[-1]['year']],'T':T,'D':D,'tt':transitions(x),'obs':o,'null':z,'support':len(v),'informative':bool(np.ptp(z[:,0])>0)})
    return out
def summary(rows):
    if not rows:return {'status':'no_completed_spells'}
    rng=np.random.default_rng(290)
    g=C.defaultdict(lambda:C.defaultdict(list))
    for x in rows:
        z=x['null'];o=x['obs'];draw=z[rng.integers(len(z),size=R)]
        x['draws']=np.r_[o[None,:],draw]
        g[x['region']][x['station']].append(x)
    def pooled(v):
        z=sum(x['obs'] for x in v);e=sum(x['null'].mean(0) for x in v)
        def rate(s,i,j):return float(s[i]/s[j]) if s[j] else None
        return {'completed_spells':int(z[3]),'observed_length_counts':z[:3].astype(int).tolist(),'expected_length_counts':e[:3].tolist(),
                'observed_return_hazard_age1':rate(z,5,4),'observed_return_hazard_age2plus':rate(z,7,6),'expected_ratio_age1':rate(e,5,4),'expected_ratio_age2plus':rate(e,7,6),'at_risk_intervals':[int(z[4]),int(z[6])]}
    def vec(st):
        # Each taxon-segment weighted equally within station; each station within region.
        return np.mean([x['draws'][:,0]/x['obs'][3] for x in st],axis=0)
    reg={r:np.mean([vec(st) for st in v.values()],axis=0) for r,v in g.items()}
    a=np.mean(list(reg.values()),axis=0);mu=float(a[1:].mean());obs=float(a[0])
    exact_mu=float(np.mean([np.mean([np.mean([x['null'][:,0].mean()/x['obs'][3] for x in st]) for st in v.values()]) for v in g.values()]))
    return {'taxon_segments':len(rows),'stations':sum(len(v) for v in g.values()),'regions':len(g),'informative_taxon_segments':sum(x['informative'] for x in rows),
      'informative_stations':len({x['station'] for x in rows if x['informative']}),'pooled':pooled(rows),
      'equal_region_single_year_completed_gap_fraction':obs,'null_mean':mu,'analytic_expectation':exact_mu,'excess':obs-mu,
      'conditional_null95':np.quantile(a[1:],[.025,.975]).tolist(),'conditional_two_sided_p':float((1+sum(abs(a[1:]-mu)>=abs(obs-mu)-1e-12))/(R+1)),
      'by_region':{r:{'observed':float(z[0]),'expected':float(z[1:].mean()),'excess':float(z[0]-z[1:].mean()),'stations':len(g[r]),'informative_taxon_segments':sum(x['informative'] for st in g[r].values() for x in st)}|pooled([x for st in g[r].values() for x in st]) for r,z in reg.items()},
      'leave_region_out_excess':{r:float(np.mean([z[0]-z[1:].mean() for s,z in reg.items() if s!=r])) for r in reg if len(reg)>1},
      'support_ledger':[{k:v for k,v in x.items() if k not in ('obs','null','draws')}|{'observed':x['obs'].tolist(),'exact_expected':x['null'].mean(0).tolist()} for x in rows]}
def main():
    selftest();a,q,names=m.m.load();v=m.m.visits(a,q);assert len(v)==640
    out={}
    for exact in (False,True):
        _,seg=m.pairs(v,exact);lab='exact' if exact else 'primary';out[lab]={}
        for k in (1,2):
            rows=[x for z in seg for x in prepare(z,k)]
            # Sensitivity one informative taxon per station: choose by maximal
            # null support, then ID/year; all selection invariant under null.
            groups=C.defaultdict(list)
            for x in rows:
                if x['informative']:groups[x['station']].append(x)
            one=[sorted(z,key=lambda x:(-x['support'],x['taxon'],x['years']))[0] for z in groups.values()]
            out[lab][str(k)]={'all':summary(rows),'one_informative_per_station':summary(one)}
    data={'source_sha256':m.m.HASH,'panels':out,'limits':['Conditional first-order homogeneous Markov reference: exact binary sequence space given initial state and all four transition counts. Preserves each taxon station prevalence, endpoints and transition totals, not annual cross-taxon cooccurrence or regional shocks. Uniform conditional draws across taxon-segments are a reference only, not independent ecological inference.','Completed absence spells bounded by recorded presence on both sides; left-censored gaps excluded and right-censored gaps included only in descriptive risk intervals. Analysis conditional on >=2 presence and >=2 absence years and at least one completed gap; fixed by null. Only informative sequences can shift primary statistic.','Annual observed detections at >=1 or >=2 of 20 quadrats, not biological absence or physical regeneration. Null departure could reflect nonstationary environment, detection, or duration dependence; no causal seed-bank or rhizome inference.']}
    (O/'results.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    summary={l:{k:{p:{x:y for x,y in z.items() if x!='support_ledger'} for p,z in ps.items()} for k,ps in ks.items()} for l,ks in out.items()}
    print('MARKOV_SPELL_JSON '+json.dumps(data|{'panels':summary},allow_nan=False),flush=True)
if __name__=='__main__':main()
