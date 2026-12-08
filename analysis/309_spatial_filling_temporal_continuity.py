#!/usr/bin/env python3
"""Cross-region spatial filling and annual continuity, fixed sampled stations."""
import collections as C,datetime as D,importlib.util,itertools,json,math,hashlib
from pathlib import Path
import numpy as np
sp=importlib.util.spec_from_file_location('m293',Path(__file__).with_name('293_continuous_life_history_dynamics.py'))
m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m)
O=Path('spatial_temporal_continuity');O.mkdir(exist_ok=True)
R=999;DRAWS=64
def japan():
    jp=m.m.jp;a,q,names=jp.m.load();v=jp.m.visits(a,q);assert len(v)==640
    result={}
    for exact in (False,True):
        pairs,_=jp.pairs(v,exact);z=[]
        for a,b in pairs:
            z.append(dict(region=jp.reg(a['site']),locality=a['site'],station=str((a['site'],a['station'])),
                year=a['year'],months=(a['day'].month,b['day'].month),taxa=tuple(names[t] for t in a['panel']),
                n0=20,n1=20,c0=a['x'].sum(0),c1=b['x'].sum(0)))
        result['exact' if exact else 'primary']=z
    return result,{'visits':len(v),'source_sha256':jp.m.HASH}
def tampa():
    tb=m.m.tb;raw={n:tb.fetch(tb.FILES[n]) for n in ('event','occurrence')}
    a,b,c=tb.parse_event(raw['event']);_,occ=tb.parse_occurrence(raw['occurrence'],c)
    groups=C.defaultdict(list)
    for pid,p in a.items():
        ids=b[pid];assert len(set(ids))==len(ids)
        counts=[sum(bool(occ[x].get(t,[])) for x in ids) for t in tb.SPECIES]
        groups[p['node_id'],p['year']].append(p|{'n':len(ids),'counts':np.array(counts)})
    assert len(a)==1497 and len(groups)==1480
    by=C.defaultdict(list)
    for (node,y),z in groups.items():
        if len(z)==1:by[node].append(z[0])
    out=[]
    for node,z in sorted(by.items()):
        z.sort(key=lambda q:q['year'])
        for a,b in zip(z,z[1:]):
            if b['year']-a['year']!=1 or a['water_body']!=b['water_body'] or min(a['n'],b['n'])<10:continue
            u,v=[D.date.fromisoformat(x['date']) for x in (a,b)]
            days=[D.date(2000,t.month,t.day).timetuple().tm_yday for t in (u,v)]
            diff=abs(days[0]-days[1]);diff=min(diff,366-diff)
            if diff>45:continue
            out.append(dict(region=a['water_body'],locality=a['water_body'],station=node,year=a['year'],
                months=(u.month,v.month),taxa=tuple(tb.SPECIES.values()),n0=a['n'],n1=b['n'],c0=a['counts'],c1=b['counts']))
    return {'primary':out,'same_month':[r for r in out if r['months'][0]==r['months'][1]]},{'visits':len(a) if False else 1497,'annual_units':len(groups),'source_commit':tb.COMMIT,'blobs':{n:tb.FILES[n]['blob'] for n in raw}}
def qprob(n,c,k):
    p=np.ones_like(c,dtype=float)
    for j in range(k):p*=np.maximum(0,n-c-j)/(n-j)
    return 1-p
def selftest():
    assert np.allclose(qprob(np.array([10,10,10]),np.array([0,1,10]),5),[0,.5,1])
    q=np.array([0.,1.]);assert abs((q*q).mean()-q.mean()**2-.25)<1e-12
def collect(rows,k,minstations=6,months=False):
    groups=C.defaultdict(list)
    for r in rows:
        key=(r['region'],r['locality'],r['year'],r['taxa'])+(r['months'],) if months else (r['region'],r['locality'],r['year'],r['taxa'])
        if min(r['n0'],r['n1'])>=k:groups[key].append(r)
    out=[];audit=C.Counter()
    for key,z in sorted(groups.items()):
        if len(z)<minstations:continue
        assert len({r['station'] for r in z})==len(z)
        z=sorted(z,key=lambda x:x['station'])
        n=np.array([r['n0'] for r in z])[:,None];nn=np.array([r['n1'] for r in z])[:,None]
        c=np.array([r['c0'] for r in z]);cc=np.array([r['c1'] for r in z])
        pre=(c/n).mean(0);post=(cc/nn).mean(0)
        use=(pre>=.05-1e-12)&(pre<=.95+1e-12)&(c.sum(0)>=5)&((n-c).sum(0)>=5)
        if not use.any():continue
        seed=int.from_bytes(hashlib.sha256(repr((key,k,minstations,months)).encode()).digest()[:8],'little')
        rng=np.random.default_rng(seed);Cnum=len(z);N=Cnum*k
        # Independent virtual samples per species for source filling only; marginal estimator.
        c=c[:,use];cc=cc[:,use];pre=pre[use];post=post[use]
        q0=qprob(n,c,k);q1=qprob(nn,cc,k)
        x=rng.hypergeometric(c,n-c,k,size=(DRAWS,*c.shape))
        T=x.sum(1);expected=qprob(N,T,k);actual=(x>0).mean(1)
        deficit=(expected-actual).mean(0)
        perms=np.concatenate([np.arange(Cnum)[None,:],np.argsort(rng.random((R,Cnum)),axis=1)])
        overlap=(q0[None,:,:]*q1[perms]).mean(1)
        baseline=q0.mean(0)*q1.mean(0)
        delta=overlap-baseline[None,:]
        cond=delta/q0.mean(0)[None,:]
        # Correlation is descriptive and requires variation in both profiles.
        denom=q0.std(0)*q1.std(0)
        corr=np.divide(delta[0],denom,out=np.full(len(denom),np.nan),where=denom>1e-10)
        for j,t in enumerate(np.array(key[3])[use]):
            out.append(dict(region=key[0],key=key,year=key[2],taxon=str(t),stations=Cnum,pre=float(pre[j]),post=float(post[j]),
                deficit=float(deficit[j]),filling0=float(q0[:,j].mean()),filling1=float(q1[:,j].mean()),
                overlap=float(overlap[0,j]),expected_overlap=float(baseline[j]),excess=delta[:,j],cond=cond[:,j],
                corr=float(corr[j]) if np.isfinite(corr[j]) else None))
        audit['groups']+=1;audit['station_pairs']+=Cnum
    return out,dict(audit)
def agg(rows,value):
    g=C.defaultdict(lambda:C.defaultdict(lambda:C.defaultdict(list)))
    for r in rows:
        if r[value] is not None:g[r['region']][r['year']][r['key']].append(r[value])
    v={r:np.mean([np.mean([np.mean(x,axis=0) for x in y.values()],axis=0) for y in ys.values()],axis=0) for r,ys in g.items()}
    return (np.mean(list(v.values()),axis=0) if v else None),v
def scalar(rows,field):
    a,b=agg(rows,field)
    return {'mean':float(a) if a is not None else None,'region':{k:float(v) for k,v in b.items()},'regions':len(b),'rows':sum(r[field] is not None for r in rows)}
def nullsummary(rows,field):
    a,b=agg(rows,field)
    if a is None:return {'status':'STOP_no_support'}
    mu=float(a[1:].mean())
    return {'observed':float(a[0]),'null_mean':mu,'conditional_null95':np.quantile(a[1:],[.025,.975]).tolist(),
        'conditional_upper_tail':float((1+np.count_nonzero(a[1:]>=a[0]-1e-12))/(R+1)),
        'regions':len(b),'by_region':{k:{'observed':float(v[0]),'null_mean':float(v[1:].mean())} for k,v in b.items()},
        'leave_region_out':{k:float(np.mean([v[0] for s,v in b.items() if s!=k])) for k in b if len(b)>1}}
def trait(rows,codes,tol,conc=None,omit=None):
    by=C.defaultdict(list)
    for r in rows:
        if r['taxon'] in codes:by[r['key']].append(r)
    out=[]
    for key,z in by.items():
        for a,b in itertools.combinations(z,2):
            t,u=a['taxon'],b['taxon']
            if codes[t]==codes[u] or abs(a['pre']-b['pre'])>tol+1e-12:continue
            if conc is not None and abs(a['deficit']-b['deficit'])>conc+1e-12:continue
            if codes[t]>codes[u]:a,b=b,a;t,u=u,t
            pair=t+' | '+u
            if pair==omit:continue
            out.append({'key':key,'region':a['region'],'year':a['year'],'pair':pair,'balance':a['pre']-b['pre'],
              'deficit':a['deficit']-b['deficit'],'excess':float(a['excess'][0]-b['excess'][0]),
              'cond':float(a['cond'][0]-b['cond'][0]),'corr':a['corr']-b['corr'] if a['corr'] is not None and b['corr'] is not None else None})
    pairs=sorted({r['pair'] for r in out});res={f:scalar(out,f) for f in ('balance','deficit','excess','cond','corr')}
    return {'pairs':len(out),'distinct_pairs':len(pairs),'pair_support':dict(C.Counter(r['pair'] for r in out)),
            'metrics':res,'leave_pair_out_cond':{p:scalar([r for r in out if r['pair']!=p],'cond')['mean'] for p in pairs}}
def summarize(rows,audit,traits):
    return {'audit':audit,'species':len({r['taxon'] for r in rows}),'taxon_groups':len(rows),
        'filling':{f:scalar(rows,f) for f in ('pre','post','deficit','filling0','filling1','overlap','expected_overlap','corr')},
        'continuity':{f:nullsummary(rows,f) for f in ('excess','cond')},
        'traits':{str((tol,conc)):trait(rows,traits,tol,conc) for tol,conc in [(0,None),(.05,None),(.1,None),(.05,.05)]}}
def main():
    selftest();j,ja=japan();t,ta=tampa();out={}
    for name,panel,codes in [('Japan',j,m.JP),('Tampa',t,m.TB)]:
        z={}
        for label,rr in panel.items():
            for k,n,months in [(5,6,False),(10,6,False),(5,4,False),(5,6,True)]:
                if label!='primary' and (k,n,months)!=(5,6,False):continue
                rows,au=collect(rr,k,n,months)
                key=str((label,k,n,months));z[key]=summarize(rows,au,codes)|{'available_pairs':len(rr)}
                print('CONTINUITY_PANEL '+name+' '+key+' '+json.dumps(z[key],allow_nan=False),flush=True)
        out[name]=z
    data={'source_audit':{'Japan':ja,'Tampa':ta},'panels':out,'limits':['Matched annual station profiles, not individual survival or verified recruitment. Japan random quadrats and Tampa sampled transect points with target occurrence convention. Conditional overlap excess preserves observed year-specific regional frequency. Shared stable habitat and detection can produce spatial continuity.','Random target-station permutation preserves annual marginal detection and cooccurrence but not spatial autocorrelation or station properties. No independent regional p-values. Trait comparisons are response-open, ordinal, observed-prevalence matched; concentration difference and outcome support not causal.']}
    (O/'results.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    print('CONTINUITY_JSON '+json.dumps(data,allow_nan=False),flush=True)
if __name__=='__main__':main()
