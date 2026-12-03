#!/usr/bin/env python3
"""Observed annual species motifs vs joint station-level fixed-margin null."""
import collections as C,importlib.util,json
from pathlib import Path
import numpy as np
sp=importlib.util.spec_from_file_location('m283',Path(__file__).with_name('283_japan_compensation_nulls.py'))
m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m)
O=Path('japan_prevalence_motifs');O.mkdir(exist_ok=True)
R=3999
def counts(a):
    # a = (permutation, year, taxon)
    z=4*a[:,:-2]+2*a[:,1:-1]+a[:,2:]
    return np.stack([(z==i).sum((1,2)) for i in range(8)],axis=1)
def segment(s,k,rng,block):
    a=np.array([z['x'].sum(0)>=k for z in s],dtype=np.int16)
    T=len(a);D=a.sum(0);use=(D>=2)&(T-D>=2)
    if not use.any():return None
    a=a[:,use];D=D[use];n=int(use.sum());N=(T-2)*n
    if block==0:
        p=np.argsort(rng.random((R,T)),axis=1)
    else:
        p=np.tile(np.arange(T),(R,1))
        for start in range(0,T,block):
            end=min(T,start+block)
            p[:,start:end]=start+np.argsort(rng.random((R,end-start)),axis=1)
    z=np.concatenate((a[None,:,:],a[p]),axis=0)
    ct=counts(z);assert np.all(ct.sum(1)==N)
    ex=float(np.sum(D*(D-1)*(T-D)/(T*(T-1)))/N)
    return {'region':m.reg(s[0]['site']),'station':(s[0]['site'],s[0]['station']),
        'years':[s[0]['year'],s[-1]['year']],'taxa':n,'N':N,'counts':ct,'analytic101':ex}
def stat(arr):
    # arr [draw,motif], probabilities or counts: rates with undefined denominator as NaN
    a=arr[:,5]+arr[:,4];b=arr[:,1]+arr[:,0]
    return np.divide(arr[:,5],a,out=np.full(len(a),np.nan),where=a>0)-np.divide(arr[:,1],b,out=np.full(len(b),np.nan),where=b>0)
def summary(zz,block):
    if not zz:return {'segments':0}
    g=C.defaultdict(lambda:C.defaultdict(list))
    for z in zz:g[z['region']][z['station']].append(z)
    reg={};exp={}
    for key,st in sorted(g.items()):
        reg[key]=np.mean([np.mean([x['counts']/x['N'] for x in v],axis=0) for v in st.values()],axis=0)
        exp[key]=float(np.mean([np.mean([x['analytic101'] for x in v]) for v in st.values()]))
    a=np.mean(list(reg.values()),axis=0)
    pool=sum(x['counts'] for x in zz)
    def contrast(x,analytic=None,pval=False):
        mu=x[1:].mean(0);o=x[0];d=o-mu
        z={'observed':o.tolist(),'null_mean':mu.tolist(),'excess':d.tolist(),
           'null95':np.quantile(x[1:],[.025,.975],axis=0).tolist(),
           'persistence_excess':float(d[0]+d[7]),'alternating_excess':float(d[2]+d[5])}
        if analytic is not None:z['analytic101']=analytic
        if pval:
            z['p101_two_sided_conditional']=float((1+sum(abs(x[1:,5]-mu[5])>=abs(d[5])-1e-12))/(R+1))
        return z
    obs=stat(pool)
    finite=obs[1:][np.isfinite(obs[1:])]
    return {'segments':len(zz),'stations':sum(len(v) for v in g.values()),'regions':len(g),'taxon_segments':sum(z['taxa'] for z in zz),
        'triple_opportunities':sum(z['N'] for z in zz),
        'equal_region':contrast(a,float(np.mean(list(exp.values()))) if block==0 else None,True),
        'region':{r:contrast(v,exp[r] if block==0 else None) for r,v in reg.items()},
        'leave_region_101_excess':{r:float(np.mean([v[0,5]-v[1:,5].mean() for s,v in reg.items() if s!=r])) for r in reg if len(reg)>1},
        'pooled_counts':pool[0].tolist(),'pooled_expected_counts':pool[1:].mean(0).tolist(),
        'pooled_history_contrast':{'observed':float(obs[0]) if np.isfinite(obs[0]) else None,
            'null_mean':float(finite.mean()) if len(finite) else None,'null95':np.quantile(finite,[.025,.975]).tolist() if len(finite) else None,'valid_draws':len(finite)},
        'segment_support':[{x:y for x,y in z.items() if x!='counts'}|{'observed':z['counts'][0].tolist(),'expected':z['counts'][1:].mean(0).tolist()} for z in zz]}
def selftest():
    x=np.array([[[1],[0],[1],[1],[0]]]);assert counts(x)[0,5]==1 and counts(x).sum()==3
    import itertools
    arr=np.array(list(itertools.permutations([1,1,0,0,0])),dtype=np.int16)[:,:,None]
    assert abs(counts(arr)[:,5].mean()-2*1*3/(5*4))<1e-12
def main():
    selftest();a,q,names=m.m.load();v=m.m.visits(a,q);assert len(v)==640
    out={}
    for exact in (False,True):
        _,seg=m.pairs(v,exact);lab='exact' if exact else 'primary';out[lab]={}
        for k in (1,2):
            out[lab][str(k)]={}
            for b in (0,3,4):
                rng=np.random.default_rng(289)
                zz=[x for s in seg if (x:=segment(s,k,rng,b)) is not None]
                out[lab][str(k)][str(b)]=summary(zz,b)
    data={'source_sha256':m.m.HASH,'motif_order':['000','001','010','011','100','101','110','111'],'panels':out,'limits':['Whole-year permutations within observed contiguous station segments preserve species margins and cooccurrence but assume exchangeable temporal order. Block sensitivities preserve coarse temporal order, not all environment. Conditional p not independent population-level significance.','Taxa with >=2 positive and >=2 negative years define fixed support. Annual detection at threshold not actual extinction or regeneration. Within-station contrast can be negative even under random ordering. No candidate pool adjustment in this test.']}
    (O/'results.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    print('MOTIFS_JSON '+json.dumps({**data,'panels':{l:{k:{b:{x:y for x,y in z.items() if x!='segment_support'} for b,z in bs.items()} for k,bs in ks.items()} for l,ks in out.items()}},allow_nan=False),flush=True)
if __name__=='__main__':main()
