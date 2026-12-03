#!/usr/bin/env python3
"""Strictly earlier outcomes + held stations, fixed model from 286."""
import collections as C, importlib.util,json
from pathlib import Path
import numpy as np
sp=importlib.util.spec_from_file_location('m286',Path(__file__).with_name('286_japan_recovery_opportunity.py'))
m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m)
O=Path('japan_recovery_forward');O.mkdir(exist_ok=True)
def summarize(rr):
    z={t:m.metrics(rr,t) for t in ('gain','post')}
    by=C.defaultdict(list)
    for r in rr:by[r['event']].append(r)
    observed=expected=total=0.
    for v in by.values():
        s=sum(r['gain'] for r in v);den=sum(r['pred_gain_base'] for r in v)
        if s>0 and den>0:
            total+=s;observed+=sum(r['gain'] for r in v if r['prior'])
            expected+=s*sum(r['pred_gain_base'] for r in v if r['prior'])/den
    z['allocation']={'gain_mass':total,'observed_prior':observed/total if total else None,
        'expected_prior_at_event_total':expected/total if total else None,
        'excess':(observed-expected)/total if total else None}
    return z
def evaluate(tr,h,names,by,lag):
    pred=[];audit=[]
    allstations={m.station(a) for z in by.values() for a in z}
    for k,train_tr,test_tr in m.folds(tr,'station'):
        teststations={m.station(b) for a,b,c in test_tr}
        pool=allstations-teststations
        assert not {m.station(b) for a,b,c in train_tr}&teststations
        train=[r for r in m.make_rows(train_tr,h,names,by,pool) if r['active']]
        full_test=m.make_rows(test_tr,h,names,by,pool)
        for y in sorted({r['year'] for r in full_test}):
            # middle year < target middle year; post survey year <= target middle.
            a=[r for r in train if r['year']<y-lag]
            b=[r for r in full_test if r['year']==y]
            assert all(r['year']+1<=y-lag for r in a)
            support=C.Counter(r['taxon'] for r in a)
            positive=C.Counter(r['taxon'] for r in a if r['post']>0)
            known={t for t in support if support[t]>=5 and positive[t]>=2}
            a=[r for r in a if r['taxon'] in known]
            te=[r for r in b if r['active'] and r['taxon'] in known]
            au={'fold':k,'year':y,'train_rows':len(a),'train_stations':len({r['station'] for r in a}),
                'train_regions':len({r['region'] for r in a}),'assessed':len(b),'candidate':len(te),
                'scored':0,'gain_assessed':sum(r['gain'] for r in b),
                'zero_gain_assessed':sum(r['gain'] for r in b if r['mid']==0 and r['mid_a']==0),
                'decline_gain_assessed':sum(r['gain'] for r in b if r['kind']=='decline')}
            audit.append(au)
            if len(a)<100 or au['train_stations']<12 or au['train_regions']<3 or not te:continue
            valid=True
            for target in ('gain','post'):
                for hist,label in [(False,'base'),(True,'hist')]:
                    p=m.fit_predict(a,te,hist,target)
                    if p is None:valid=False;break
                    assert np.isfinite(p).all()
                    for r,x in zip(te,p):r['pred_'+target+'_'+label]=float(x)
                if not valid:break
            if valid:
                au.update(scored=len(te),gain_scored=sum(r['gain'] for r in te),
                    zero_gain_scored=sum(r['gain'] for r in te if r['mid']==0 and r['mid_a']==0),
                    decline_gain_scored=sum(r['gain'] for r in te if r['kind']=='decline'))
                pred.extend(te)
    assert len({(r['event'],r['taxon']) for r in pred})==len(pred)
    assert not any(r['year'] is None for r in pred)
    panels={'all':pred,'decline':[r for r in pred if r['kind']=='decline'],
        'stable':[r for r in pred if r['kind']=='stable'],
        'current_zero':[r for r in pred if r['mid']==0 and r['mid_a']==0],
        'decline_current_zero':[r for r in pred if r['kind']=='decline' and r['mid']==0 and r['mid_a']==0]}
    return {'audit':audit,'panels':{k:summarize(v) for k,v in panels.items()},
        'current_zero_years':{str(y):summarize([r for r in panels['current_zero'] if r['year']==y]) for y in sorted({r['year'] for r in panels['current_zero']})}}
def compact(res):
    z={}
    for key,rr in res['panels'].items():
        z[key]={t:{x:y for x,y in q.items() if x not in ('regions','calibration_by_prior')} for t,q in rr.items()}
    return {'panels':z,'support':{k:sum(a.get(k,0) for a in res['audit']) for k in
        ('assessed','candidate','scored','gain_assessed','gain_scored','zero_gain_assessed','zero_gain_scored','decline_gain_assessed','decline_gain_scored')},
        'years':{y:{t:q.get('gain_pct') for t,q in a.items() if t!='allocation'} for y,a in res['current_zero_years'].items()}}
def main():
    a,q,names=m.m.m.m.load();v=m.m.m.m.visits(a,q);assert len(v)==640
    by=C.defaultdict(list)
    for x in m.unique_visits(v).values():by[(x['site'],x['year'])].append(x)
    out={}
    for exact in (False,True):
        tr=m.m.triples(v,exact);assert len(tr)==(240 if exact else 343)
        lab='exact' if exact else 'primary';out[lab]={}
        for seed,flip in m.SEEDS:
            if exact and seed!=20261202:continue
            s=str(seed)+('-swap' if flip else '');h=m.m.halves(v,seed,flip)
            out[lab][s]={}
            for lag in (0,1):
                z=evaluate(tr,h,names,by,lag);out[lab][s][str(lag)]=z
                print('FORWARD_PANEL '+lab+' '+s+' '+str(lag)+' '+json.dumps(compact(z),allow_nan=False),flush=True)
    (O/'results.json').write_text(json.dumps({'source_sha256':m.m.m.m.HASH,'panels':out},indent=2,allow_nan=False)+'\n')
    print('FORWARD_JSON '+json.dumps({lab:{s:{l:compact(z) for l,z in a.items()} for s,a in b.items()} for lab,b in out.items()},allow_nan=False),flush=True)
if __name__=='__main__':main()
