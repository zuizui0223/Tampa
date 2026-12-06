#!/usr/bin/env python3
"""300: Japan cover change hidden by similar observed quadrat occupancy.
Partial identification of horizontal cover of assessed taxa, no species-layer sum
as total cover, no imputation of missing positive cover.
"""
import collections as C,importlib.util,json
from pathlib import Path
import numpy as np
sp=importlib.util.spec_from_file_location('m283',Path(__file__).with_name('283_japan_compensation_nulls.py'));m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m)
O=Path('japan_occupancy_cover_bounds');O.mkdir(exist_ok=True)
R=3999
def bounds(x,cv):
    assert x.shape==cv.shape and np.all(np.isin(x,[0,1]))
    assert np.all(cv[x==0]==0)
    # For horizontal cover fractions of the same quadrat, union lower=max
    # known single-taxon cover; upper=min(100,sum), or 100 if a positive
    # observation lacks cover. Unknown overlap/missing cover arbitrary.
    q=(x.sum(1)>0)
    known=np.nan_to_num(cv,nan=0.)
    lo=known.max(1);hi=np.minimum(100.,known.sum(1))
    hi[np.any(~np.isfinite(cv)&(x>0),axis=1)]=100.
    assert np.all(lo<=hi+1e-10) and np.all(hi[~q]==0)
    return np.column_stack([q.astype(float),lo,hi,np.all(np.isfinite(cv),axis=1).astype(float)])
def endpoints(a,b,threshold=.1,conditional=False):
    # a,b arrays draw x [occupancy proportion, lower cover, upper cover,...]
    stable=(abs(a[:,0]-b[:,0])<=threshold+1e-10)&(np.minimum(a[:,0],b[:,0])>=.3-1e-10)
    if conditional:
        lo=b[:,1]/np.maximum(b[:,0],1e-12)-a[:,2]/np.maximum(a[:,0],1e-12)
        hi=b[:,2]/np.maximum(b[:,0],1e-12)-a[:,1]/np.maximum(a[:,0],1e-12)
    else:
        lo=b[:,1]-a[:,2];hi=b[:,2]-a[:,1]
    assert np.all(lo<=hi+1e-8)
    return stable,lo,hi
def calc(a,b,rng,threshold,conditional,complete=False,split=False):
    x=bounds(a['x'],a['cv']);y=bounds(b['x'],b['cv'])
    if complete and not (x[:,3].min()==y[:,3].min()==1):return None
    z=np.r_[x,y];n=len(x);assert n==len(y)==20
    # Whole quadrat exchangeability under sampling-only null.
    pidx=np.r_[np.arange(40)[None,:],np.argsort(rng.random((R,40)),axis=1)]
    xx=z[pidx[:,:20]];yy=z[pidx[:,20:]]
    if split:
        # Same deterministic random halves for observed and permuted allocations.
        # Stable classification in one half; evaluate independent remainder.
        # Keep conditional occupied-area endpoint only where remainder has >=1
        # occupied quadrat at both visits. Reapply eligibility to every draw.
        i=rng.permutation(20);j=rng.permutation(20)
        ac=xx[:,i[:10],:].mean(1);bc=yy[:,j[:10],:].mean(1)
        st=(abs(ac[:,0]-bc[:,0])<=threshold+1e-10)&(np.minimum(ac[:,0],bc[:,0])>=.3-1e-10)
        u=xx[:,i[10:],:].mean(1);v=yy[:,j[10:],:].mean(1)
        _,lo,hi=endpoints(u,v,threshold,conditional)
        if conditional:st&=(np.minimum(u[:,0],v[:,0])>0)
    else:
        u=xx.mean(1);v=yy.mean(1);st,lo,hi=endpoints(u,v,threshold,conditional)
    # At least ten absolute percentage points of separation even under
    # the most favorable overlap/missing-cover configuration. Report decline
    # separately, not select direction after seeing results.
    dec=st&(hi<-10+1e-10);inc=st&(lo>10-1e-10)
    mat=np.column_stack([st,dec,inc,dec|inc,st*np.maximum(-hi,0),st*np.maximum(lo,0)]).astype(float)
    return {'region':m.reg(a['site']),'station':(a['site'],a['station']),'year':a['year'],'draws':mat,'obs':{'stable':bool(st[0]),'decline':bool(dec[0]),'increase':bool(inc[0]),'lo':float(lo[0]),'hi':float(hi[0]),'occ':[float(u[0,0]),float(v[0,0])],'cover_bounds':[[float(u[0,1]),float(u[0,2])],[float(v[0,1]),float(v[0,2])]],'complete':bool(x[:,3].min()==y[:,3].min()==1)}}
def summary(rows):
    if not rows:return {'status':'no_support'}
    g=C.defaultdict(lambda:C.defaultdict(list))
    for r in rows:g[r['region']][r['station']].append(r)
    reg={k:np.mean([np.mean([r['draws'] for r in v],axis=0) for v in st.values()],axis=0) for k,st in sorted(g.items())}
    a=np.mean(list(reg.values()),axis=0)
    def describe(a):
        # Equal-region weighted rate of separated change conditional on
        # weighted stable occupancy. Joint null recomputes stable selection.
        v=np.divide(a[:,1:],a[:,0,None],out=np.full_like(a[:,1:],np.nan),where=a[:,0,None]>0)
        if not np.isfinite(v[0]).all():return {'status':'no_observed_stable'}
        use=np.isfinite(v[1:]).all(1);d=v[1:][use]
        if not len(d):return {'status':'no_null_stable'}
        mu=d.mean(0);o=v[0]
        return {'status':'estimated','weighted_stable_share':float(a[0,0]),'observed':o.tolist(),'null_mean':mu.tolist(),'excess':(o-mu).tolist(),
          'null95':np.quantile(d,[.025,.975],axis=0).tolist(),
          'conditional_upper_p':((1+np.sum(d>=o-1e-12,axis=0))/(len(d)+1)).tolist(),'valid_draws':len(d)}
    o={'pairs':len(rows),'stations':sum(len(st) for st in g.values()),'regions':len(g),
       'complete_pairs':sum(r['obs']['complete'] for r in rows),'stable_pairs':sum(r['obs']['stable'] for r in rows),
       'separated_declines':sum(r['obs']['decline'] for r in rows),'separated_increases':sum(r['obs']['increase'] for r in rows),
       'equal_region':describe(a),'by_region':{k:{'pairs':sum(map(len,g[k].values())),'stations':len(g[k]),'stable':sum(r['obs']['stable'] for v in g[k].values() for r in v),'declines':sum(r['obs']['decline'] for v in g[k].values() for r in v),'increases':sum(r['obs']['increase'] for v in g[k].values() for r in v),'summary':describe(v)} for k,v in reg.items()},
       'separated_ledger':[{'region':r['region'],'station':r['station'],'year':r['year'],**r['obs']} for r in rows if r['obs']['decline'] or r['obs']['increase']]}
    return o
def selftest():
    x=np.array([[1,1],[1,0],[0,0],[1,1]]);cv=np.array([[20.,30.],[np.nan,0],[0,0],[40.,80.]])
    a=bounds(x,cv)
    assert a.tolist()==[[1,30,50,1],[1,0,100,0],[0,0,0,1],[1,80,100,1]]
    st,lo,hi=endpoints(np.array([[.5,20,30,1]]),np.array([[.5,40,45,1]]))
    assert st[0] and lo[0]==10 and hi[0]==25
def main():
    selftest();a,q,names=m.m.load();v=m.m.visits(a,q);assert len(v)==640
    out={}
    for exact in (False,True):
        ps,_=m.pairs(v,exact);assert len(ps)==(369 if exact else 476)
        label='exact' if exact else 'primary';out[label]={}
        for tag,threshold,conditional,complete,split in [('cover',.1,False,False,False),('occupied_cover',.1,True,False,False),('complete_cover',.1,False,True,False),('exact_occupancy',0.,False,False,False),('split_cover',.1,False,False,True),('split_occupied_cover',.1,True,False,True)]:
            if exact and tag not in ('cover','occupied_cover','complete_cover','split_cover'):continue
            out[label][tag]={}
            for parity in (0,1):
                rng=np.random.default_rng(300+parity)
                rows=[z for a,b in ps if a['year']%2==parity and (z:=calc(a,b,rng,threshold,conditional,complete,split)) is not None]
                out[label][tag][str(parity)]=summary(rows)
    data={'source_sha256':m.m.HASH,'endpoint_order':['decline_ge10pp','increase_ge10pp','either_ge10pp','minimum_decline_pp','minimum_increase_pp'],'panels':out,
    'limits':['Bounds apply to horizontal union cover of assessed species within same quadrat, conditional on valid source cover measurements: max known species cover <= union <= min(100,sum of covers) or 100 when any detected taxon has missing cover. No unknown overlap or missing-cover imputation. Not biomass, blade height, seagrass extent or ecosystem function.','Stable observed quadrat occupancy within 10pp with both visits >=30% occupied; not statistical equivalence or latent stable occupancy. Cover contrast lower=target lower-source upper; upper=target upper-source lower. At least 10pp robust separation under all admissible overlap and missingness. Occupied-cover divides by observed positive quadrats, separate estimand.','Disjoint within-station starting-year parity panels, overlapping in overall data but no within-panel repeated visit. Whole-quadrat randomization within pair jointly preserves plant cooccurrences and cover measurements including missingness; stable selection recomputed under null. Equal region then station then pair weighting, conditional ratio. Exchangeability of random quadrats and independent pairs is approximate; spatial clustering and regional shocks unresolved. Conditional p not population-level inference.','Split sensitivity classifies stable occupancy in 10 randomly selected quadrats and evaluates cover on other 10; deterministic split per pair, recomputed under null. Quadrats are random, not same individual positions across years. Selection and outcome halves can still be spatially dependent. Complete-cover and exact coordinates sensitivity may change support; no causal disturbance or direct fauna inference. No main/manuscript changes.']}
    (O/'results.json').write_text(json.dumps(data,indent=2,ensure_ascii=False,allow_nan=False)+'\n')
    compact={l:{k:{p:{x:y for x,y in z.items() if x!='separated_ledger'} for p,z in ps.items()} for k,ps in ks.items()} for l,ks in out.items()}
    print('JAPAN_COVER_JSON '+json.dumps(data|{'panels':compact},allow_nan=False),flush=True)
if __name__=='__main__':main()
