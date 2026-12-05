#!/usr/bin/env python3
"""298: decompose differential heat timing into component and union responses.
Response-open follow-up to 297; not a new independent confirmation.
Observed union occupancy is not canopy cover, biomass, or true habitat function.
"""
import collections as C,datetime as D,importlib.util,itertools,json,math
from pathlib import Path
import numpy as np
import pandas as pd
sp=importlib.util.spec_from_file_location('m297',Path(__file__).with_name('297_heat_window_decomposition.py'));m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m)
p=m.m;tb=p.tb;O=Path('heat_component_union');O.mkdir(exist_ok=True)
PAIR_LIST=list(itertools.combinations(p.TAXA,2))
OUTCOMES=['signed','first','second','sum','union','overlap','all_three_union']
def source():
    raw={k:tb.fetch(tb.FILES[k]) for k in ('event','occurrence')}
    cand,children,c2p=tb.parse_event(raw['event']);_,occ=tb.parse_occurrence(raw['occurrence'],c2p)
    assert len(cand)==1497
    groups=C.defaultdict(list)
    for pid,r in cand.items():
        ids=children[pid];assert len(ids)==len(set(ids))
        n=len(ids);x=np.array([[bool(occ[i].get(k,[])) for k in p.TAXA] for i in ids],bool)
        f=dict(zip(p.TAXA,x.mean(0).tolist()));u={};o={}
        for i,j in itertools.combinations(range(len(p.TAXA)),2):
            k=p.TAXA[i]+'-'+p.TAXA[j]
            u[k]=float(np.logical_or(x[:,i],x[:,j]).mean());o[k]=float(np.logical_and(x[:,i],x[:,j]).mean())
            assert abs(u[k]+o[k]-f[p.TAXA[i]]-f[p.TAXA[j]])<1e-12
        groups[(r['node_id'],r['year'])].append(dict(r,n=n,f=f,union=u,overlap=o,all3=float(x.any(1).mean())))
    assert len(groups)==1480
    by=C.defaultdict(list)
    for (node,y),v in groups.items():
        if len(v)==1:by[node].append(v[0])
    tr=[];ledger={}
    for node,z in sorted(by.items()):
        z=sorted(z,key=lambda a:a['year'])
        for a,b in zip(z,z[1:]):
            if b['year']!=a['year']+1 or b['water_body']!=a['water_body'] or b['water_body'] not in p.MAP or min(a['n'],b['n'])<10:continue
            da,db=map(D.date.fromisoformat,[a['date'],b['date']])
            dd=(D.date(2000,db.month,db.day)-D.date(2000,da.month,da.day)).days
            dd=(dd+183)%366-183
            if abs(dd)>90:continue
            tr.append((a,b,da,db,abs(dd)))
            for x,y in PAIR_LIST:
                k=x+'-'+y;dx=b['f'][x]-a['f'][x];dy=b['f'][y]-a['f'][y]
                r={'first':dx,'second':dy,'sum':dx+dy,'union':b['union'][k]-a['union'][k],
                   'overlap':b['overlap'][k]-a['overlap'][k],'all_three_union':b['all3']-a['all3'],
                   'date_shift':dd,'same_month':da.month==db.month,
                   'source_union':a['union'][k],'source_overlap':a['overlap'][k],
                   'source_all3':a['all3']}
                assert abs(r['sum']-r['union']-r['overlap'])<1e-12
                ledger[(node,b['year'],k)]=r
    assert len(tr)==942
    return tr,ledger,{'visits':len(cand),'annual_units':len(groups),'eligible_pairs':len(tr),
      'commit':tb.COMMIT,'source_blobs':{k:tb.FILES[k]['blob'] for k in raw}}
def cohort(tr,ledger,an,tol=.10,season=45,omit=(),same_month=False):
    d=m.cohort(tr,an,tol,season,omit)
    q=[ledger[(r.node,r.year,r.pair)] for r in d.itertuples()]
    d=pd.concat([d.reset_index(drop=True),pd.DataFrame(q)],axis=1)
    assert np.allclose(d.signed,d['first']-d['second'])
    assert np.allclose(d['sum'],d.union+d.overlap)
    if same_month:d=d[d.same_month].copy()
    return d
def design(f,extra=False):
    if not extra:return m.fitdesign(f,['early','recent'])
    # Same linear timing model plus signed seasonal shift and source union.
    # This is a distinct sensitivity, not the exact replication.
    A=f[p.CTRL+['fresh','turbid','date_shift','source_union']].to_numpy(float);s=A.std(0)
    A=(A-A.mean(0))[:,s>1e-10]/s[s>1e-10]
    cat=pd.get_dummies(f.bay,dtype=float).to_numpy()[:,1:]
    Z=np.column_stack([np.ones(len(f)),cat,A])
    E=f[['early','recent']].to_numpy(float);E=E-E.mean(0);X=np.column_stack([Z,E])
    if len(f)-np.linalg.matrix_rank(X)<12 or np.linalg.matrix_rank(E-Z@np.linalg.pinv(Z)@E)<2:return None
    return Z,E,X
def beta(f,X):
    Y=f[OUTCOMES].to_numpy(float);b=(np.linalg.pinv(X)@Y)[-2:]
    assert np.allclose(b[:,0],b[:,1]-b[:,2])
    assert np.allclose(b[:,3],b[:,1]+b[:,2])
    assert np.allclose(b[:,3],b[:,4]+b[:,5])
    return {k:{'early':float(b[0,i]),'recent':float(b[1,i])} for i,k in enumerate(OUTCOMES)}
def union_global(parts):
    if len(parts)!=3:return {'status':'incomplete_family'}
    # Global union occupancy heat null only; no claims of equivalence.
    z={}
    for k,(f,Z,E,X) in parts.items():
        f=f.copy();f['signed']=f.union;z[k]=(f,Z,E,X)
    return m.globaltest(z,'heat')
def panel(d,extra=False):
    pairs={};parts={}
    for key in m.PAIRS:
        z=d[d.pair==key].copy();f,a=m.support(z)
        if f is None:pairs[key]=a;continue
        a['same_calendar_month_rows']=int(z.same_month.sum())
        a['date_shift_mean']=float(z.date_shift.mean())
        q=design(f,extra)
        if q is None:pairs[key]=a|{'status':'insufficient_rank'};continue
        Z,E,X=q;parts[key]=(f,Z,E,X)
        b=beta(f,X);loo={}
        for bay in sorted(f.bay.unique()):
            k=f[f.bay!=bay];u=design(k,extra)
            if u is not None:loo[str(bay)]=beta(k,u[2])
        pairs[key]=a|{'status':'estimated','slopes':b,'leave_bay_out':loo,
          'early_opposite_component_signs':bool(b['first']['early']*b['second']['early']<0),
          'recent_opposite_component_signs':bool(b['first']['recent']*b['second']['recent']<0)}
    return {'matched_rows':len(d),'pairs':pairs,'global_union_heat':union_global(parts)}
def main():
    tr,led,a=source();an,b=p.monthly()
    d=cohort(tr,led,an);assert len(d)==331
    out={'main':panel(d),'additional_timing_union_controls':panel(d,True),
         'same_month':panel(cohort(tr,led,an,same_month=True)),
         'freq5':panel(cohort(tr,led,an,tol=.05)),
         'season90':panel(cohort(tr,led,an,season=90)),
         'omit2016_17':panel(cohort(tr,led,an,omit=(2016,2017)))}
    # Assert exact recovery of known main slopes from 297.
    known={'Halodule-Syringodium':(.021169298209840103,-.02016507287622797),
           'Halodule-Thalassia':(.06109476490992939,-.017608929425479793),
           'Syringodium-Thalassia':(.03952392152173307,-.01207352717224629)}
    for k,v in known.items():assert np.allclose(list(out['main']['pairs'][k]['slopes']['signed'].values()),v,atol=1e-10)
    data={'audit':{'seagrass':a,'water_quality':b},'panels':out,'limits':['Post-result decomposition of 297 on identical pair-specific matched rows, same exposure units and regression design. Actual co-detected species point incidence from pinned source, source convention missing target taxon record = recorded zero. Union is proportion of sampled points containing at least one of the two named species; overlap both, and sum counts shared points twice. All-three union includes all three named taxa only. Union+overlap=sum exactly.','Components share same regression design and cohort; coefficient identities checked. Coefficients describe associations with monthly standardized heat anomalies, not causal absolute thermal tolerance, demographic recovery, or replacement. Opposite signs do not prove compensation, small union slope does not establish equivalence. No independent perturbation or total canopy/biomass measure.','Global union heat null exploratory synchronized 3-year restricted residual reference across all three pairs. Same support gate as 297, leave-one-bay diagnostics. Additional date shift/source union controls and same-month support sensitivity; 5pp, season90 and protocol-year exclusion as before. Small and changing support. All tests response-open, not independent replication; no manuscript or main changes.']}
    (O/'results.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    print('HEAT_COMPONENT_JSON '+json.dumps(data,allow_nan=False),flush=True)
if __name__=='__main__':main()
