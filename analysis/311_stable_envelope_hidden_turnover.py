#!/usr/bin/env python3
"""Regional occupancy stability with local and regional composition changes."""
import collections as C,datetime as D,hashlib,importlib.util,itertools,json,math
from pathlib import Path
import numpy as np
sp=importlib.util.spec_from_file_location('j300',Path(__file__).with_name('300_japan_occupancy_cover_bounds.py'))
j=importlib.util.module_from_spec(sp);sp.loader.exec_module(j)
sp=importlib.util.spec_from_file_location('tb05',Path(__file__).with_name('05_community_compensation.py'))
tb=importlib.util.module_from_spec(sp);sp.loader.exec_module(tb)
O=Path('stable_envelope_hidden_turnover');O.mkdir(exist_ok=True)
R=999
def season(a,b):
    d=abs((D.date(2000,a.month,a.day)-D.date(2000,b.month,b.day)).days)
    return min(d,366-d)
def jp_data():
    a,q,names=j.m.m.load();v=j.m.m.visits(a,q);assert len(v)==640
    def conv(x):
        return dict(region=j.m.reg(x['site']),site=x['site'],station=str((x['site'],x['station'])),
            year=x['year'],taxa=tuple(names[t] for t in x['panel']),
            mat=np.c_[x['x'],j.bounds(x['x'],x['cv'])[:,1:3]])
    out={}
    for ex in (False,True):
        ps,_=j.m.pairs(v,ex);assert len(ps)==(369 if ex else 476)
        out['exact' if ex else 'primary']=[(conv(a),conv(b)) for a,b in ps]
    return out,{'visits':len(v),'hash':j.m.m.HASH}
def tb_data():
    raw={k:tb.fetch(tb.FILES[k]) for k in ('event','occurrence','emof')}
    ca,ch,c2p=tb.parse_event(raw['event']);os,occ=tb.parse_occurrence(raw['occurrence'],c2p)
    cover,bad=tb.parse_cover(raw['emof'],os);assert len(ca)==1497
    g=C.defaultdict(list);qc=C.Counter()
    for pid,p in ca.items():
        ids=ch[pid];assert len(ids)==len(set(ids))
        rows=[]
        for i in ids:
            x=[];bb=[];unknown=False
            for t in tb.SPECIES:
                oo=occ[i].get(t,[]);x.append(int(bool(oo)))
                if not oo:bb.append(0.);continue
                vv=[v for o in oo for v in cover.get(o,[])]
                if not vv or any(not 0<=v<=5 for v in vv):unknown=True;bb.append(np.nan)
                else:bb.append(float(np.mean(vv)))
            # Maximum observed taxon ordinal index, not total cover.
            v=np.nan if unknown else max(bb);qc['points']+=1
            qc['points_with_missing_or_invalid_BB']+=int(unknown)
            rows.append(x+[v,v])
        g[p['node_id'],p['year']].append(dict(region=p['water_body'],site=p['water_body'],station=p['node_id'],year=p['year'],
            day=D.date.fromisoformat(p['date']),taxa=tuple(tb.SPECIES.values()),mat=np.array(rows)))
    assert len(g)==1480
    by=C.defaultdict(list)
    for (s,y),z in g.items():
        if len(z)==1:by[s].append(z[0])
    ps=[]
    for s,z in sorted(by.items()):
        z.sort(key=lambda a:a['year'])
        for a,b in zip(z,z[1:]):
            if b['year']==a['year']+1 and a['region']==b['region'] and min(len(a['mat']),len(b['mat']))>=10 and season(a['day'],b['day'])<=45:ps.append((a,b))
    return {'primary':ps,'same_month':[(a,b) for a,b in ps if a['day'].month==b['day'].month]},{
        'visits':len(ca),'unique_station_years':sum(map(len,by.values())),'source_commit':tb.COMMIT,
        'source_blobs':{k:tb.FILES[k]['blob'] for k in raw},'BB_qc':dict(qc),'nonnumeric_BB':bad}
def keyseed(key,seed,k):
    return int.from_bytes(hashlib.sha256(repr((key,seed,k)).encode()).digest()[:8],'little')
def group_draws(z,k,split,seed,key):
    S=len(z[0][0]['taxa']);rng=np.random.default_rng(keyseed(key,seed,k))
    first=k//2 if split else k
    ca=[];cb=[];ea=[];eb=[]
    for a,b in sorted(z,key=lambda r:r[0]['station']):
        # Select actual equal-effort samples once, then condition on pooled selected points.
        x=a['mat'][rng.choice(len(a['mat']),k,replace=False)];y=b['mat'][rng.choice(len(b['mat']),k,replace=False)]
        v=np.concatenate([x,y]);pi=np.r_[np.arange(2*k)[None,:],np.argsort(rng.random((R,2*k)),axis=1)]
        xx=v[pi[:,:k]];yy=v[pi[:,k:]]
        u=lambda q:(q[:,:,:S].sum(2)>0).mean(1)
        ca.append(u(xx[:,:first,:]));cb.append(u(yy[:,:first,:]))
        ea.append(xx[:,first:,:] if split else xx);eb.append(yy[:,first:,:] if split else yy)
    return np.stack(ca,axis=1),np.stack(cb,axis=1),np.stack(ea,axis=1),np.stack(eb,axis=1)
def calc(key,z,k,split,seed,japan,tolerance):
    ca,cb,aa,bb=group_draws(z,k,split,seed,key);S=len(z[0][0]['taxa'])
    x=aa[:,:,:,:S].sum(2);y=bb[:,:,:,:S].sum(2);sx=x.sum(2);sy=y.sum(2)
    ok=(sx>0)&(sy>0);n=ok.sum(1);N=np.maximum(n,1)
    p=np.divide(x,sx[:,:,None],out=np.zeros_like(x,dtype=float),where=sx[:,:,None]>0)
    q=np.divide(y,sy[:,:,None],out=np.zeros_like(y,dtype=float),where=sy[:,:,None]>0)
    dv=(q-p)*ok[:,:,None];tv=.5*np.abs(dv).sum(2)
    L=tv.sum(1)/N;G=.5*np.abs(dv.sum(1)/N[:,None]).sum(1)
    H=L-G;assert H.min()>=-1e-10
    stable=(np.minimum(ca.mean(1),cb.mean(1))>=.3-1e-10)&(np.abs(ca.mean(1)-cb.mean(1))<=.1+1e-10)
    if tolerance is not None:stable&=np.abs(ca-cb).mean(1)<=tolerance+1e-10
    eligible=stable&(n>=3)
    av=np.mean(aa[:,:,:,S:],axis=2);bv=np.mean(bb[:,:,:,S:],axis=2)
    coverok=ok&np.isfinite(av).all(2)&np.isfinite(bv).all(2)
    nc=coverok.sum(1);ce=eligible&(nc>=3)
    if japan:
        lower=bv[:,:,0]-av[:,:,1];upper=bv[:,:,1]-av[:,:,0]
        large=(lower>=10-1e-10)|(upper<=-10+1e-10)
        down=upper<=-10+1e-10;up=lower>=10-1e-10
    else:
        diff=bv[:,:,0]-av[:,:,0];large=np.abs(diff)>=.5-1e-10
        down=diff<=-.5+1e-10;up=diff>=.5-1e-10
    # Equal evaluation stations for composition; cover may use fewer due to missing BB.
    cols=[eligible,eligible*L,eligible*G,eligible*H,eligible*((tv>=.25-1e-10)&ok).sum(1)/N,
          eligible*n,stable,ce,ce*(large&coverok).sum(1)/np.maximum(nc,1),
          ce*(down&coverok).sum(1)/np.maximum(nc,1),ce*(up&coverok).sum(1)/np.maximum(nc,1),ce*nc]
    mat=np.column_stack(cols).astype(float)
    return {'key':key,'n_stations':len(z),'draws':mat}
METRICS={'local_TV':(1,0),'regional_TV':(2,0),'hidden_TV':(3,0),'large_local_TV':(4,0),
         'common_positive_stations':(5,0),'large_cover_change':(8,7),'cover_decline':(9,7),'cover_increase':(10,7),'cover_stations':(11,7)}
def describe(a):
    out={}
    for f,(i,jj) in METRICS.items():
        v=np.divide(a[:,i],a[:,jj],out=np.full(len(a),np.nan),where=a[:,jj]>0)
        n=v[1:][np.isfinite(v[1:])]
        if not np.isfinite(v[0]) or not len(n):out[f]={'status':'STOP_no_conditional_support','valid_draws':len(n)};continue
        out[f]={'observed':float(v[0]),'null_mean':float(n.mean()),'excess':float(v[0]-n.mean()),
            'conditional_null95':np.quantile(n,[.025,.975]).tolist(),'conditional_upper_tail':float((1+sum(n>=v[0]-1e-12))/(len(n)+1)),'valid_draws':len(n)}
    return out
def summarize(rows):
    if not rows:return {'status':'STOP_no_groups'}
    g=C.defaultdict(lambda:C.defaultdict(list))
    for r in rows:g[r['key'][0]][r['key'][2]].append(r['draws'])
    reg={k:np.mean([np.mean(v,axis=0) for v in y.values()],axis=0) for k,y in g.items()}
    a=np.mean(list(reg.values()),axis=0)
    observed_groups=int(sum(r['draws'][0,0]>0 for r in rows));rr={r['key'][0] for r in rows if r['draws'][0,0]>0}
    return {'groups':len(rows),'station_pairs':sum(r['n_stations'] for r in rows),'regions':len(g),
        'observed_stable_groups':int(sum(r['draws'][0,6]>0 for r in rows)),'observed_composition_groups':observed_groups,
        'observed_cover_groups':int(sum(r['draws'][0,7]>0 for r in rows)),'observed_composition_regions':len(rr),
        'adequate_support':len(rr)>=3 and observed_groups>=10,
        'weighted_stable_share':float(a[0,6]),'weighted_composition_share':float(a[0,0]),'weighted_cover_share':float(a[0,7]),
        'metrics':describe(a),'by_region':{k:describe(v) for k,v in reg.items()}}
def groups(ps,k):
    g=C.defaultdict(list)
    for a,b in ps:
        if min(len(a['mat']),len(b['mat']))<k:continue
        g[a['region'],a['site'],a['year'],a['taxa']].append((a,b))
    return {k:z for k,z in sorted(g.items()) if len(z)>=6}
def selftest():
    # Opposing shifts cancel at regional level without implying ecological compensation.
    a=np.array([[1.,0],[0,1]]);b=1-a;d=b-a
    assert .5*np.abs(d).sum(1).mean()==1 and .5*np.abs(d.mean(0)).sum()==0
def main():
    selftest();jp,ja=jp_data();t,ta=tb_data()
    data={'source_audit':{'Japan':ja,'Tampa':ta},'panels':{},'limits':['Stable envelope is an observed tolerance, not equivalence or true habitat extent. Random equal-effort point subsampling and pooled within-station allocation reference, preserving whole plant vectors and missing cover; spatial clustering and fixed marks can violate exchangeability.','TV is on normalized incidence composition within common-positive stations. Local minus regional TV is a cancellation accounting identity, not ecological compensation or function. Region/year/group-weighted conditional ratio, changing support re-evaluated in draws. No independent population p-values.','Japan horizontal cover bounds separate from Tampa mean point-maximum taxon BB ordinal index. No total biomass or cross-dataset cover effect-size pooling.']}
    for name,src in [('Japan',jp),('Tampa',t)]:
        out={}
        for label,ps in src.items():
            configs=[(10,True,31101,.2),(10,True,31102,.2),(10,True,31101,.1),(10,True,31101,.3),
                (10,True,31101,None),(10,False,31101,.2),(20,True,31101,.2)] if label=='primary' else [(10,True,31101,.2)]
            for k,split,seed,tol in configs:
                g=groups(ps,k);rows=[calc(key,z,k,split,seed,name=='Japan',tol) for key,z in g.items()]
                tag=str((label,k,split,seed,tol))
                out[tag]=summarize(rows)
                if label=='primary' and (k,split,seed,tol)==(10,True,31101,.2):
                    out[tag]['parity']={str(i):summarize([r for r in rows if r['key'][2]%2==i]) for i in (0,1)}
                print('ENVELOPE_PANEL '+name+' '+tag+' '+json.dumps({x:y for x,y in out[tag].items() if x!='by_region'},allow_nan=False),flush=True)
        data['panels'][name]=out
        (O/'results.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    compact={k:{i:{x:y for x,y in z.items() if x not in ('by_region','parity')}|({'parity':{p:{x:y for x,y in b.items() if x!='by_region'} for p,b in z['parity'].items()}} if 'parity'in z else {}) for i,z in v.items()} for k,v in data['panels'].items()}
    print('ENVELOPE_JSON '+json.dumps(data|{'panels':compact},allow_nan=False),flush=True)
if __name__=='__main__':main()
