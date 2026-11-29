#!/usr/bin/env python3
"""Matched-size split-photo references, not a direct measurement-error correction."""
import collections as C, importlib.util, json, sys
from pathlib import Path
import numpy as np
spec=importlib.util.spec_from_file_location('m230',Path(__file__).with_name('230_moreton_fixed_support_masking.py'))
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
N=399
METRICS=['named_L1','named_squared_L2','provider_cover_abs','provider_cover_squared','coordinate_distance']
def vector_groups(a,coarse,shift,fine):
    d=C.defaultdict(lambda:C.defaultdict(list))
    for x,y,v in a:
        k=(int((x+shift)//coarse),int((y+shift)//coarse))
        j=(int((x+shift)//fine),int((y+shift)//fine))
        d[k][j].append(np.r_[v,x,y])
    return d
def distances(a,b):
    d=a-b
    return np.stack([abs(d[...,1:7]).sum(axis=-1),(d[...,1:7]**2).sum(axis=-1),abs(d[...,0]),d[...,0]**2,np.sqrt((d[...,7:]**2).sum(axis=-1))],axis=-1)
def split(a,k,rng,mode):
    a=np.asarray(a,float)
    if mode=='random':
        idx=rng.random((N,len(a))).argsort(axis=1)[:,:2*k]
        return a[idx[:,:k]].mean(axis=1),a[idx[:,k:]].mean(axis=1)
    # Deliberately spatially separated halves: not an exchangeable noise null.
    xy=a[:,7:];ax=int(np.argmax(np.ptp(xy,axis=0)))
    idx=np.argsort(xy[:,ax],kind='stable')
    return a[idx[:k]].mean(axis=0)[None,:],a[idx[-k:]].mean(axis=0)[None,:]
def evaluate(a,b,rng,mode):
    k=min(len(a)//2,len(b)//2);assert k>=2
    p,q=split(a,k,rng,mode);r,s=split(b,k,rng,mode)
    within=(distances(p,q)+distances(r,s))/2
    cross=(distances(p,r)+distances(p,s)+distances(q,r)+distances(q,s))/4
    aa=np.asarray(a);bb=np.asarray(b)
    # Full-size iid photo sampling reference: trace of sample covariance divided by n.
    # Does not account for spatial dependence or systematic sampling shift.
    d=aa[:,1:7].mean(axis=0)-bb[:,1:7].mean(axis=0)
    raw=float(d@d)
    var=float(aa[:,1:7].var(axis=0,ddof=1).sum()/len(aa)+bb[:,1:7].var(axis=0,ddof=1).sum()/len(bb))
    return cross.mean(axis=0),within.mean(axis=0),k,[raw,var,raw-var]
def panel(ds,labels,balanced,minimum,mode,seed=20261130):
    rng=np.random.default_rng(seed);rows=[]
    allkeys=set.intersection(*(set(d) for d in ds)) if balanced else set.union(*(set(d) for d in ds))
    for c in sorted(allkeys):
        if balanced:
            common=set.intersection(*(set(d[c]) for d in ds))
            common=sorted(j for j in common if min(len(d[c][j]) for d in ds)>=minimum)
            if not common:continue
        for t in range(len(ds)-1):
            if not balanced:
                if c not in ds[t] or c not in ds[t+1]:continue
                common=sorted(j for j in set(ds[t][c])&set(ds[t+1][c]) if min(len(ds[t][c][j]),len(ds[t+1][c][j]))>=minimum)
            for j in common:
                a=ds[t][c][j];b=ds[t+1][c][j]
                cross,within,k,iid=evaluate(a,b,rng,mode)
                rows.append({'cell':c,'fine':j,'period':labels[t]+'__'+labels[t+1],'n':[len(a),len(b)],'k':k,'cross':cross.tolist(),'within':within.tolist(),'iid':iid})
    def summarize(rr):
        if not rr:return {'n':0}
        # Equal subcells within transition and coarse cell, equal transitions within cell, then equal cells.
        groups=C.defaultdict(lambda:C.defaultdict(list))
        for x in rr:groups[tuple(x['cell'])][x['period']].append(x)
        ca=[];wa=[];ia=[]
        for c,ts in sorted(groups.items()):
            ca.append(np.mean([np.mean([x['cross'] for x in z],axis=0) for z in ts.values()],axis=0))
            wa.append(np.mean([np.mean([x['within'] for x in z],axis=0) for z in ts.values()],axis=0))
            ia.append(np.mean([np.mean([x['iid'] for x in z],axis=0) for z in ts.values()],axis=0))
        ca=np.array(ca);wa=np.array(wa);ia=np.array(ia)
        out={}
        for i,name in enumerate(METRICS):
            c=float(ca[:,i].mean());w=float(wa[:,i].mean())
            out[name]={'between':c,'within':w,'ratio':c/w if w>0 else None,'difference':c-w,'cells_between_gt_within':int((ca[:,i]>wa[:,i]).sum()),
                       'loo_difference_range':[float(np.min([(ca[:,i]-wa[:,i]).sum()/(len(ca)-1)-(ca[j,i]-wa[j,i])/(len(ca)-1) for j in range(len(ca))])),float(np.max([(ca[:,i]-wa[:,i]).sum()/(len(ca)-1)-(ca[j,i]-wa[j,i])/(len(ca)-1) for j in range(len(ca))]))] if len(ca)>1 else None}
        return {'n':len(rr),'coarse_cells':len(ca),'fine_cells':len({tuple(x['fine']) for x in rr}),'median_split_n':float(np.median([x['k'] for x in rr])),'metrics':out,'full_sample_iid_squared_L2':dict(zip(['raw','variance_reference','signed_difference'],map(float,ia.mean(axis=0))))}
    return {'mode':mode,'balanced':balanced,'minimum_photos_per_date':minimum,'overall':summarize(rows),'per_period':{k:summarize([x for x in rows if x['period']==k]) for k in sorted({x['period'] for x in rows})},'rows':rows}
def selftest():
    a=np.array([[20,20,0,0,0,0,0,1,1]]*4,float);b=a.copy();b[:,1]=0;b[:,2]=20
    c,w,k,i=evaluate(a,b,np.random.default_rng(1),'random')
    assert k==2 and c[0]==40 and w[0]==0 and i==[800.,0.,800.]
    c,w,k,i=evaluate(a,a,np.random.default_rng(1),'random')
    assert c[0]==w[0]==0
def main():
    selftest();data=m.read(sys.argv[1]);labels=m.WINTER
    res={'archive':m.ARCHIVE,'split_draws':N,'panels':{},'limits':['Same-campaign split photographs capture sampling variability and within-subcell heterogeneity, not repeat measurements of identical quadrats or pure observer error.','Across-date contrasts use the same per-split sample size and same named cover fields. Random splits do not correct systematic shifts of sampled habitat, season, spatial dependence or observer effects. Squared-L2 iid variance reference is conditional on independent sampling and cannot isolate true change here.','Spatially separated halves are a stress test, not a statistical null. Coarse cells and transitions overlap; no p-values. Balanced and pairwise supports are separate, not interchangeable.','Response-open descriptive diagnostic. No subtraction from earlier Shapley/L1 losses or inference of true biological variation.']}
    for coarse,shift,fine in [(200,0,50),(200,100,50),(200,0,100),(200,0,25)]:
        ds=[vector_groups(data[k],coarse,shift,fine) for k in labels]
        for balanced,minimum,mode in [(True,4,'random'),(False,4,'random'),(False,6,'random'),(False,4,'separated')]:
            key=str((coarse,shift,fine,balanced,minimum,mode));res['panels'][key]=panel(ds,labels,balanced,minimum,mode)
    Path(sys.argv[2]).write_text(json.dumps(res,indent=2,allow_nan=False)+'\n')
    compact={**res,'panels':{k:{j:x for j,x in v.items() if j!='rows'} for k,v in res['panels'].items()}}
    print('SPLIT_JSON '+json.dumps(compact,allow_nan=False))
if __name__=='__main__':main()
