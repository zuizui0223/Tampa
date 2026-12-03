#!/usr/bin/env python3
"""292: common-support diagnostic of apparent low-frequency state advantage.
All three contrasts use the same taxon-segments, endpoints, outcomes and null draws.
Actual low means >0 and <=10% of the full observed survey, not latent abundance.
"""
import collections as C,importlib.util,json
from pathlib import Path
import numpy as np
sp=importlib.util.spec_from_file_location('m291',Path(__file__).with_name('291_cross_region_low_frequency.py'));m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m)
O=Path('low_frequency_common_support');O.mkdir(exist_ok=True)
R=3999
ARMS=['rarefied_all_source_frequencies','rarefied_full_frequency_le10','full_observed_zero_vs_low']
def armweights(c,n):
    f=c/n[:,None];p=np.array([[m.hprob(int(n[i]),int(c[i,j]),10) for j in range(c.shape[1])] for i in range(len(n))])
    raw=p[:,:,:2];keep=f<=.10+1e-12
    cut=raw*keep[:,:,None]
    full=np.stack((c==0,(c>0)&keep),axis=-1).astype(float)
    return np.stack([raw,cut,full],axis=2),f
def analyze_segment(s,rng,block):
    n=np.asarray(s['n']);c=s['counts'];T,S=c.shape
    if min(n)<10:return []
    w,f=armweights(c,n)
    # Same support gate for all arms. Denominator is invariant since final year fixed.
    mass=w[:-1].sum(0) # taxon,arm,state
    use=np.all(mass>=1-1e-12,axis=(1,2))
    if not use.any():return []
    w=w[:,use];mass=mass[use];f=f[:,use]
    # How much weighted source mass of 0/1 rarefied states is supplied by full >10%?
    h=(w[:-1,:,0,:]-w[:-1,:,1,:]).sum(0)/mass[:,0,:]
    pidx=np.tile(np.arange(T),(R+1,1))
    if not block:pidx[1:,1:-1]=1+np.argsort(rng.random((R,T-2)),axis=1)
    else:
        for i in range(1,T-1,block):
            j=min(i+block,T-1);pidx[1:,i:j]=i+np.argsort(rng.random((R,j-i)),axis=1)
    ww=w[pidx[:,:-1]];y=f[pidx[:,1:]]
    assert np.allclose(ww.sum(1),mass[None,:,:,:])
    rates=np.einsum('rtsag,rts->rsag',ww,y)/mass[None,:,:,:]
    dif=rates[:,:,:,1]-rates[:,:,:,0]
    return [{'region':s['region'],'station':str(s['station']),'taxon':t,'mass':mass[j].tolist(),'high_source_share':h[j],
             'observed_rates':rates[0,j],'draws':dif[:,j,:]} for j,t in enumerate(np.asarray(s['taxa'])[use])]
def summary(rows):
    if not rows:return {'status':'no_common_support'}
    g=C.defaultdict(lambda:C.defaultdict(list))
    for x in rows:g[x['region']][x['station']].append(x)
    def reduce(key):
        return {r:np.mean([np.mean([x[key] for x in v],axis=0) for v in st.values()],axis=0) for r,st in sorted(g.items())}
    def test(a):
        mu=a[1:].mean(0);d=a[0]-mu
        p=(1+(np.abs(a[1:]-mu)>=np.abs(d)-1e-12).sum(0))/(R+1)
        return {'observed':a[0].tolist(),'null_mean':mu.tolist(),'excess':d.tolist(),'conditional_p_two_sided':p.tolist(),'null95':np.quantile(a[1:],[.025,.975],axis=0).tolist()}
    reg=reduce('draws');a=np.mean(list(reg.values()),axis=0)
    # Paired contrast of contrasts: all source frequencies minus actual <=10% sources.
    diff=a[:,0]-a[:,1]
    return {'taxon_segments':len(rows),'stations':sum(len(st) for st in g.values()),'regions':len(g),
        'mass':np.sum([x['mass'] for x in rows],axis=0).tolist(),
        'equal_region_high_source_share_zero_one':np.mean(list(reduce('high_source_share').values()),axis=0).tolist(),
        'equal_region_observed_rates':np.mean(list(reduce('observed_rates').values()),axis=0).tolist(),
        'contrasts':test(a),'paired_all_minus_restricted':test(diff),
        'by_region':{r:{'stations':len(g[r]),'taxon_segments':sum(len(v) for v in g[r].values()),'contrasts':test(z),'paired_all_minus_restricted':test(z[:,0]-z[:,1])} for r,z in reg.items()}}
def selftest():
    n=np.array([20,20,20]);c=np.array([[0],[1],[5]]);w,f=armweights(c,n)
    assert np.allclose(w[0,0,:,0],1) and np.allclose(w[0,0,:,1],0)
    assert np.allclose(w[1,0,:2,:],.5) and w[1,0,2,1]==1
    assert np.all(w[2,0,1:,:]==0)
def main():
    selftest();jj,ja=m.japan();tm,ta=m.tampa();out={}
    for name,sets in [('Japan',{'main':jj['primary'],'exact':jj['exact']}),('Tampa',{'main':tm(10,45),'season90':tm(10,90)})]:
        out[name]={}
        for lab,seg in sets.items():
            for b in (0,3):
                rng=np.random.default_rng(292)
                rows=[x for s in seg for x in analyze_segment(s,rng,b)]
                out[name][lab+'_block'+str(b)]=summary(rows)|{'available_segments':len(seg)}
    data={'source_audit':{'Japan':ja,'Tampa':ta},'arms':ARMS,'panels':out,'limits':['Response-open diagnostic after 291. Common support requires >=1 effective source-year opportunity in both source states for all three arms, so narrower than original 291. All arms use full next-year observed frequency, matched segment support, same year permutations with fixed endpoints.','Rarefied 0 and 1 are exact finite-sample weighted expectations. Removing actual >10% source surveys changes the within-segment weighting and target estimand, not a causal mediation adjustment. The paired contrast quantifies sensitivity to source-frequency mixture rather than proving sampling artifact.','Full-count frequency is not latent abundance; spatial autocorrelation, sampling geometry, survey protocol, environmental trends and population structure unresolved. Conditional permutation p-values assume exchangeability of interior annual vectors; block sensitivity preserves some temporal structure. No independent causal inference or true recovery claim.']}
    (O/'results.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    print('LOW_COMMON_JSON '+json.dumps(data,allow_nan=False),flush=True)
if __name__=='__main__':main()
