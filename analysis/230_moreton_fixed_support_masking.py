#!/usr/bin/env python3
"""Exact-support observation coarsening, descriptive not a causal or latent-state model."""
import collections as C, hashlib, importlib.util, itertools as I, json, math, sys, zipfile
from pathlib import Path
import numpy as np
p=Path(__file__).with_name('229_moreton_long_trajectories.py')
spec=importlib.util.spec_from_file_location('m229',p);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
ARCHIVE='4b8a1611df7d86fca733fb457f3578c0ae4a88e3da7f2a53720045cde571199c'
LABELS=['2011-06','2012-02','2012-06','2013-02','2013-05','2014-07','2015-06']
WINTER=['2011-06','2012-06','2013-05','2014-07','2015-06']
COUNTS=dict(zip(LABELS,[4720,2953,3668,3104,4262,3579,4169]))
PANELS={'winter5':WINTER,'winter4':WINTER[:-1],'all7':LABELS,'endpoints2':[WINTER[0],WINTER[-1]]}
FACTORS=['space','time','taxon']
MASKS=list(I.product((0,1),repeat=3))

def read(path):
    b=Path(path).read_bytes();assert hashlib.sha256(b).hexdigest()==ARCHIVE
    raw={}
    with zipfile.ZipFile(path) as z:
        for info in z.infolist():
            if info.is_dir() or not info.filename.endswith('.tsv'):continue
            d=z.read(info);h=hashlib.sha256(d).hexdigest()
            for k in LABELS:
                if h==(m.PIN|m.RAW_PINS)[k]:
                    assert k not in raw;raw[k]=d
    assert set(raw)==set(LABELS)
    m.archived_bytes=lambda label:raw[label]
    out={}
    for k in LABELS:
        _,a,audit=m.get((k,m.SPECS[k]))
        assert audit['state']=='ACQUIRED' and len(a)==COUNTS[k],(k,audit)
        out[k]=a
    return out

def q(v):return list(map(float,np.quantile(v,[.25,.5,.75]))) if len(v) else None

def path(v,space,time,taxon):
    # v time x fine cells x six named cover values in percentage points.
    # Mean over equally weighted shared fine cells. Species collapse uses named sum, not the provider aggregate.
    if time:v=v[[0,-1]]
    if space:v=v.mean(axis=1,keepdims=True)
    if taxon:v=v.sum(axis=2,keepdims=True)
    return float(np.abs(np.diff(v,axis=0)).sum(axis=(0,2)).mean())

def decomposition(v):
    vals={x:path(v,*x) for x in MASKS};base=vals[(0,0,0)];end=vals[(1,1,1)]
    phi=np.zeros(3)
    for order in I.permutations(range(3)):
        state=[0,0,0]
        for i in order:
            a=vals[tuple(state)];state[i]=1;b=vals[tuple(state)]
            assert a+1e-8>=b,(a,b)
            phi[i]+=(a-b)/6
    assert abs(phi.sum()-(base-end))<1e-7
    return base,end,phi,vals

def common_arrays(ms,min_per=2,min_sub=2):
    for k in sorted(set.intersection(*(set(x) for x in ms))):
        ds=[x[k] for x in ms]
        js=sorted(j for j in set.intersection(*(set(d) for d in ds)) if min(len(d[j]) for d in ds)>=min_per)
        if len(js)<min_sub:continue
        vs=np.array([[np.mean(d[j],axis=0) for j in js] for d in ds])
        assert vs.shape==(len(ms),len(js),7) and np.isfinite(vs).all()
        yield k,js,vs,[[len(d[j]) for j in js] for d in ds]

def spatial(ms,min_per=2,min_sub=2):
    rr=[]
    for k,js,v,n in common_arrays(ms,min_per,min_sub):
        b,e,phi,vals=decomposition(v[:,:,1:])
        rr.append({'cell':k,'subcells':len(js),'photos':n,'base':b,'end':e,'phi':dict(zip(FACTORS,map(float,phi))),'mask_values':{''.join(map(str,k)):x for k,x in vals.items()},'source_cover_fine_path':float(np.abs(np.diff(v[:,:,0],axis=0)).sum(axis=0).mean()),'source_cover_coarse_end':float(abs(v[-1,:,0].mean()-v[0,:,0].mean()))})
    z=[r for r in rr if r['base']>1e-10]
    total=sum(r['base'] for r in z)
    end=sum(r['end'] for r in z)
    totals={f:sum(r['phi'][f] for r in z) for f in FACTORS}
    def ratio(k):return sum(r['mask_values'][k] for r in z)/total if total else None
    return {'n':len(rr),'nonzero':len(z),'fine_subcells':sum(r['subcells'] for r in rr),'baseline_total':total,'gross_path_q':q([r['base'] for r in rr]),'remaining_fraction':end/total if total else None,'cell_remaining_q':q([r['end']/r['base'] for r in z]),'shapley_share_of_base':{k:x/total if total else None for k,x in totals.items()},'single_operation_remaining':{f:ratio(k) for f,k in zip(FACTORS,['100','010','001'])},'all_operator_remaining':{''.join(map(str,k)):ratio(''.join(map(str,k))) for k in MASKS},'rows':rr}

def temporal(rows,labels):
    # Same fixed cells in every schedule, including same endpoints.
    arr=np.array([r['cover'] for r in rows]);comp=np.array([r['composition'] for r in rows])
    if not len(rows):return {'n':0}
    n,t=arr.shape;assert t==len(labels)
    d=np.abs(comp-comp[:,0:1,:]).sum(axis=2)/2
    ref_range=np.ptp(arr,axis=1);ref_path=np.abs(np.diff(comp,axis=1)).sum(axis=(1,2))/2
    ref_cpath=np.abs(np.diff(arr,axis=1)).sum(axis=1)
    dynamic_cover=ref_range>10;dynamic_comp=d.max(axis=1)>=.25
    full_path=ref_path.sum();full_cpath=ref_cpath.sum()
    records=[]
    for k in range(2,t+1):
        for mid in I.combinations(range(1,t-1),k-2):
            idx=[0,*mid,t-1];ac=arr[:,idx];cc=comp[:,idx,:]
            cp=np.abs(np.diff(cc,axis=1)).sum(axis=(1,2))/2
            vp=np.abs(np.diff(ac,axis=1)).sum(axis=1)
            st=np.ptp(ac,axis=1)<=10
            stable_comp=d[:,idx].max(axis=1)<.25
            assert np.all(cp<=ref_path+1e-9) and np.all(vp<=ref_cpath+1e-9)
            records.append({'dates':[labels[i] for i in idx],'visits':k,'cover_looks_stable':int(st.sum()),'cover_hidden_dynamic':int((st&dynamic_cover).sum()),'comp_looks_stable':int(stable_comp.sum()),'comp_hidden_dynamic':int((stable_comp&dynamic_comp).sum()),'comp_path_fraction':float(cp.sum()/full_path) if full_path>0 else None,'cover_path_fraction':float(vp.sum()/full_cpath) if full_cpath>0 else None})
    by={}
    for k in range(2,t+1):
        z=[r for r in records if r['visits']==k]
        by[str(k)]={'schedules':len(z),**{field:[float(min(r[field] for r in z)),float(np.mean([r[field] for r in z])),float(max(r[field] for r in z))] for field in ['cover_looks_stable','cover_hidden_dynamic','comp_looks_stable','comp_hidden_dynamic','comp_path_fraction','cover_path_fraction'] if all(r[field] is not None for r in z)}}
    return {'n':n,'labels':labels,'full_cover_dynamic':int(dynamic_cover.sum()),'full_comp_dynamic':int(dynamic_comp.sum()),'full_comp_path_sum':float(full_path),'full_cover_path_sum':float(full_cpath),'by_visits':by,'records':records}

def selftest():
    a=np.array([[[10,0],[0,10]],[[0,10],[10,0]],[[10,0],[0,10]]],float)
    b,e,phi,vals=decomposition(a)
    assert b==40 and e==0 and abs(phi.sum()-40)<1e-9
    assert vals[(1,0,0)]==vals[(0,1,0)]==vals[(0,0,1)]==0
    rows=[{'cover':[10,30,10],'composition':[[1,0],[0,1],[1,0]]}]
    r=temporal(rows,['a','b','c'])
    assert r['full_cover_dynamic']==1 and r['full_comp_dynamic']==1
    assert r['records'][0]['cover_hidden_dynamic']==1 and r['records'][0]['comp_hidden_dynamic']==1

def main():
    selftest();data=read(sys.argv[1]);res={'archive_sha256':ARCHIVE,'source_counts':COUNTS,'temporal':{},'spatial':{},'limits':['Descriptive transformation of the same sampled observations. Triangle inequality ensures non-increase of path under each aggregation; empirical magnitude, not sign, is the estimand. Neither fine observations nor full dates are biological ground truth.','Temporal schedules share cells, first/last date and positive named composition; full observed schedule is the reference, no extrapolation to unobserved dates. Stable cutoffs are descriptive and chosen after previous work.','Spatial comparison uses identical common subcells and equal subcell weights before/after, so no changing spatial footprint between operators. Raw named cover (six taxa) is additive; named-sum cover is not necessarily the provider aggregate.','Shapley shares are order-averaged arithmetic attribution, not causal biological variance decomposition. Coarse-cell replicates and overlapping grid panels not independent; no inferential p-values.','Non-permanent photographs, within-cell patchiness and observation error may inflate apparent fine-scale paths. Small multi-date shared-support sample; endpoint panel is not a temporal replication.']}
    for pname,labels in PANELS.items():
        for w,shift in [(200,0),(200,100),(100,0),(500,0)]:
            ms=[m.maps(data[k],w,shift,None) for k in labels]
            tr=m.trajectory(ms,3,None,labels)
            res['temporal'][pname+'|'+str((w,shift))]=temporal(tr['rows'],labels)
        for w,shift,fine in [(200,0,50),(200,100,50),(200,0,25),(500,0,50)]:
            ms=[m.maps(data[k],w,shift,fine) for k in labels]
            for min_per in [2,3]:
                res['spatial'][pname+'|'+str((w,shift,fine,min_per))]=spatial(ms,min_per,2)
    Path(sys.argv[2]).write_text(json.dumps(res,indent=2,allow_nan=False)+'\n')
    compact={**res,'spatial':{k:{j:x for j,x in v.items() if j!='rows'} for k,v in res['spatial'].items()},'temporal':{k:{j:x for j,x in v.items() if j!='records'} for k,v in res['temporal'].items()}}
    print('MASK_JSON '+json.dumps(compact,allow_nan=False))
if __name__=='__main__':main()
