#!/usr/bin/env python3
"""Exact random quadrat subsampling: apparent history vs hidden current state."""
import collections as C, importlib.util,json,math
from pathlib import Path
import numpy as np
sp=importlib.util.spec_from_file_location('m286',Path(__file__).with_name('286_japan_recovery_opportunity.py'))
m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m)
O=Path('japan_history_sampling_effort');O.mkdir(exist_ok=True)
def miss(c,k):
    assert 0<=c<=20 and 0<=k<=20
    return math.comb(20-c,k)/math.comb(20,k) if 20-c>=k else 0.
def binp(x):return 0 if x<=0 else 1 if x<=.1+1e-12 else 2
def rows(tr,by,names):
    allowed={m.station(a) for vv in by.values() for a in vv}
    r=[]
    for a,b,c in tr:
        assert a['panel']==b['panel']==c['panel']
        for j,t in enumerate(a['panel']):
            ns=m.neighborhood(b,t,by,allowed);ps=m.neighborhood(a,t,by,allowed)
            u,v,w=[int(z['x'][:,j].sum()) for z in (a,b,c)]
            r.append({'site':b['site'],'station':m.station(b),'region':m.m.m.reg(b['site']),'year':b['year'],
                'taxon':names[t],'prior':u>0,'prior_count':u,'current':v,'next':w,
                'neighbor':binp(ns[1]),'prev_neighbor':binp(ps[1]),'pool':bool(ns[1]>0 or ps[1]>0)})
    return r
def summarize(rr,k,mode,pool_only):
    # Expected risk-set row mass averages all equiprobable k-subsets exactly.
    def stratum(r):
        base=(r['site'],r['taxon'],r['neighbor'])
        if mode=='station':return base+(r['station'],)
        if mode=='year':return base+(r['year'],)
        if mode=='both_pool':return base+(r['prev_neighbor'],)
        return base
    group=C.defaultdict(lambda:{False:[],True:[]})
    allmass={False:0.,True:0.};totals=C.Counter()
    for r in rr:
        if pool_only and not r['pool']:continue
        w=miss(r['current'],k)
        if w==0:continue
        n=20-k if k<20 else 10
        v={'w':w,'hidden_detect':float(r['current']>0) if k<20 else None,
           'hidden_freq':r['current']/(20-k) if k<20 else None,
           'next_detect':1-miss(r['next'],n),'next_freq':r['next']/20,
           'next_full_detect':float(r['next']>0)}
        group[(r['region'],stratum(r))][r['prior']].append((r,v))
        allmass[r['prior']]+=w;totals['rows']+=1
    detail=[];matched={False:0.,True:0.};sts=set()
    names=['next_detect','next_freq','next_full_detect']+(['hidden_detect','hidden_freq'] if k<20 else [])
    for (region,st),g in sorted(group.items(),key=lambda z:repr(z[0])):
        mass={p:sum(v['w'] for r,v in z) for p,z in g.items()}
        if min(mass.values())<=0:continue
        weight=2*mass[False]*mass[True]/(mass[False]+mass[True])
        means={str(p):{n:sum(v['w']*v[n] for r,v in z)/mass[p] for n in names} for p,z in g.items()}
        for p in (False,True):matched[p]+=mass[p];sts.update(r['station'] for r,v in g[p])
        d={n:means['True'][n]-means['False'][n] for n in names}
        if k<20:
            d['future_minus_hidden_detect_contrast']=d['next_detect']-d['hidden_detect']
            d['future_minus_hidden_freq_contrast']=d['next_freq']-d['hidden_freq']
        detail.append({'region':region,'stratum':repr(st),'weight':weight,'mass':{str(p):mass[p] for p in mass},'rows':sum(map(len,g.values())),
                       'means':means,'contrast':d})
    def agg(zz):
        if not zz:return None
        w=sum(x['weight'] for x in zz)
        return {'strata':len(zz),'weight':w,'rows':sum(x['rows'] for x in zz),
            'contrast':{n:sum(x['weight']*x['contrast'][n] for x in zz)/w for n in zz[0]['contrast']},
            'means':{p:{n:sum(x['weight']*x['means'][p][n] for x in zz)/w for n in names} for p in ('False','True')}}
    rg={q:agg([z for z in detail if z['region']==q]) for q in sorted({z['region'] for z in detail})}
    eq={n:float(np.mean([z['contrast'][n] for z in rg.values()])) for n in detail[0]['contrast']} if detail else {}
    means={p:{n:float(np.mean([z['means'][p][n] for z in rg.values()])) for n in names} for p in ('False','True')} if detail else {}
    return {'k':k,'heldout_quadrats':20-k if k<20 else None,'next_sample_size':20-k if k<20 else 10,
            'mode':mode,'pool_only':pool_only,'risk_rows':totals['rows'],'risk_mass':{str(p):allmass[p] for p in allmass},
            'matched_mass':{str(p):matched[p] for p in matched},'matched_stations':len(sts),'regions':rg,
            'pooled_overlap_weighted':agg(detail),'equal_region_contrast':eq,'equal_region_means':means,'detail':detail}
def selftest():
    assert miss(0,20)==1 and miss(1,20)==0 and miss(1,10)==.5
    assert abs(miss(2,10)-math.comb(18,10)/math.comb(20,10))<1e-12
    # Same risk set, no prior effect if both groups contain identical counts.
    z=dict(site='s',station=('s',1),region='r',year=1,taxon='t',neighbor=1,prev_neighbor=1,pool=True,current=2,next=3)
    r=summarize([z|{'prior':False},z|{'prior':True}],10,'locality',True)
    assert all(abs(x)<1e-12 for x in r['equal_region_contrast'].values())
def main():
    selftest();a,q,names=m.m.m.m.load();v=m.m.m.m.visits(a,q);assert len(v)==640
    by=C.defaultdict(list)
    for a in m.unique_visits(v).values():by[(a['site'],a['year'])].append(a)
    out={}
    for exact in (False,True):
        tr=m.m.triples(v,exact);assert len(tr)==(240 if exact else 343)
        rr=rows(tr,by,names);lab='exact' if exact else 'primary';out[lab]={}
        for mode,pool in [('locality',True),('station',True),('year',True),('both_pool',True),('locality',False)]:
            label=mode+('_all' if not pool else '')
            out[lab][label]={str(k):summarize(rr,k,mode,pool) for k in (5,10,15,20)}
    result={'source_sha256':m.m.m.m.HASH,'panels':out,'limits':['Hypergeometric subsampling of observed quadrats, not demographic detection or independent repeated samples. Prior label full prior 20, same current/future risk set and matching weights.','Future-minus-hidden contrast is not causal difference-in-differences; year-specific habitat and detectability differences remain. Repeated station-years and taxa; no p-values.','At k20 there is no hidden current sample; next detection uses ten randomly selected quadrats, full detection also reported. Candidate pool defined from neighboring stations, not focal prior history or future.']}
    (O/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    summary={lab:{mode:{k:{x:y for x,y in p.items() if x not in ('detail','regions')}|{'n_regions':len(p['regions']),'region_contrasts':{r:z['contrast'] for r,z in p['regions'].items()}} for k,p in pp.items()} for mode,pp in modes.items()} for lab,modes in out.items()}
    print('SAMPLING_HISTORY_JSON '+json.dumps(summary,allow_nan=False),flush=True)
if __name__=='__main__':main()
