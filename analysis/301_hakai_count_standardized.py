#!/usr/bin/env python3
"""301: separate fish numbers from taxonomic richness at fixed recorded count.
Response-open sensitivity of 299. Not true abundance, independent fish, or causal habitat use.
"""
import collections as C,datetime as D,importlib.util,itertools,json,math
from pathlib import Path
import numpy as np
import pandas as pd
sp=importlib.util.spec_from_file_location('m299',Path(__file__).with_name('299_hakai_structure_fauna.py'));m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m)
O=Path('hakai_count_standardized');O.mkdir(exist_ok=True)
def expected_richness(profile,k):
    counts=np.array(list(profile.values()),float)
    assert np.allclose(counts,np.round(counts)) and np.all(counts>0)
    counts=counts.astype(int);n=int(counts.sum())
    if n<k:return None
    den=math.comb(n,k)
    return float(sum(1-(math.comb(n-int(c),k)/den if n-int(c)>=k else 0.) for c in counts))
def swaths(raw,valid):
    out={}
    for key,z in m.group(raw):
        if key not in valid:continue
        records=[]
        for (observer,start),g in z.groupby(['surveyor','collected_start'],sort=True):
            prof=C.Counter()
            for tax,q in zip(g.species,m.num(g.quantity)):
                if tax.strip()!='no_obs':prof[tax.strip()]+=int(q)
            records.append({'observer':observer,'profile':dict(prof),'n':int(sum(prof.values()))})
        assert len(records)==2
        assert abs(np.mean([r['n'] for r in records])-valid[key]['abundance'])<1e-10
        out[(key[3],key[4],key[5])]=records
    return out
def enriched(rows,sw):
    out=[]
    for r in rows:
        z=sw[(r['meadow'],r['transect'],r['date'])]
        q={k:int(round(2*v)) for k,v in r['profile'].items()}
        assert sum(q.values())==sum(v['n'] for v in z)
        r=r.copy()
        for k in (5,10,20):
            # Two swaths may encounter the same individuals. This is exact
            # rarefaction of pooled recorded counts, not unique fish.
            r['pooled_r'+str(k)]=expected_richness(q,k)
            v=[expected_richness(a['profile'],k) for a in z]
            r['swath_r'+str(k)]=float(np.mean(v)) if all(x is not None for x in v) else None
        out.append(r)
    return out
def annual(rows,sw,full=True):
    a=m.annual(rows,True)
    by={(r['meadow'],r['transect'],r['date']):r for r in rows}
    out=[]
    for r in a:
        if full and not r['both_full_occupancy']:continue
        if not full and not r['exact_occupancy']:continue
        u=by[(r['meadow'],r['transect'],r['source_date'])];v=by[(r['meadow'],r['transect'],r['target_date'])]
        da,db=map(D.date.fromisoformat,[u['date'],v['date']])
        dd=(D.date(2000,db.month,db.day)-D.date(2000,da.month,da.day)).days;dd=(dd+183)%366-183
        r=r.copy();r.update(d_depth=v['depth']-u['depth'],date_shift=dd,observer_changed=int(u['observers']!=v['observers']),same_month=da.month==db.month,
           flagged=int(u['flagged_abundance_rows']+v['flagged_abundance_rows']>0),known_estimate=int(u['estimated_rows']+v['estimated_rows']>0))
        for k in ('pooled_r5','pooled_r10','pooled_r20','swath_r5','swath_r10','swath_r20'):
            r['d_'+k]=math.log1p(v[k])-math.log1p(u[k]) if u[k] is not None and v[k] is not None else None
        sa=sw[(r['meadow'],r['transect'],r['source_date'])];sb=sw[(r['meadow'],r['transect'],r['target_date'])]
        ca=C.defaultdict(list);cb=C.defaultdict(list)
        for z in sa:ca[z['observer']].append(z['n'])
        for z in sb:cb[z['observer']].append(z['n'])
        common=set(ca)&set(cb)
        # Same observer(s) observed at both dates, averaged per observer.
        r['d_same_observer_abundance']=float(np.mean([math.log1p(np.mean(cb[k]))-math.log1p(np.mean(ca[k])) for k in common])) if common else None
        r['common_observers']=len(common)
        out.append(r)
    return out
def slopes(rows,y,kind='single',controls='simple',loo=True):
    if not rows:return {'status':'empty'}
    d=pd.DataFrame(rows);xcols=['d_density','d_height'] if kind=='joint' else [kind] if kind!='single' else ['d_structure_proxy']
    d=d.dropna(subset=[y,*xcols])
    a={'pairs':len(d),'meadows':int(d.meadow.nunique()),'transects':int(d.transect.nunique())}
    if len(d)<15 or d.meadow.nunique()<3:return a|{'status':'insufficient_support'}
    Z=pd.get_dummies(d[['meadow','year']].astype(str),drop_first=True,dtype=float).to_numpy()
    if controls=='augmented':Z=np.column_stack([Z,d[['d_depth','date_shift','observer_changed']].to_numpy(float)])
    Z=np.column_stack([np.ones(len(d)),Z]);x=d[xcols].to_numpy(float);t=d[y].to_numpy(float)
    x=x-Z@np.linalg.pinv(Z)@x;t=t-Z@np.linalg.pinv(Z)@t
    X=np.column_stack([Z,d[xcols].to_numpy(float)])
    if len(d)-np.linalg.matrix_rank(X)<6 or np.linalg.matrix_rank(x)<len(xcols):return a|{'status':'insufficient_rank'}
    b=np.linalg.pinv(x)@t
    o=a|{'status':'estimated','slopes':dict(zip(xcols,b.tolist())),'residual_df':int(len(d)-np.linalg.matrix_rank(X))}
    if loo:o['leave_meadow_out']={str(k):slopes(d[d.meadow!=k].to_dict('records'),y,kind,controls,False) for k in sorted(d.meadow.unique())}
    return o
def panel(rows):
    o={'pairs':len(rows),'meadows':len({r['meadow'] for r in rows}),'same_month_pairs':sum(r['same_month'] for r in rows),'same_observer_pairs':sum(r['common_observers']>0 for r in rows),'flagged_pairs':sum(r['flagged'] for r in rows),'known_estimate_pairs':sum(r['known_estimate'] for r in rows),'tests':{}}
    for y in ['d_abundance','d_richness','d_pooled_r5','d_pooled_r10','d_pooled_r20','d_swath_r5','d_swath_r10','d_same_observer_abundance']:
        o['tests'][y]={k+'_'+c:slopes(rows,y,k,c) for k,c in [('single','simple'),('single','augmented'),('joint','simple'),('joint','augmented')]}
    # Fair abundance-versus-count-standardized richness comparison on identical supported rows.
    o['common_support']={}
    for y in ['d_pooled_r5','d_pooled_r10','d_swath_r5']:
        z=[r for r in rows if r[y] is not None]
        o['common_support'][y]={k:slopes(z,k) for k in ['d_abundance','d_richness',y]}
    return o
def main():
    assert expected_richness({'a':4,'b':6},1)==1
    assert expected_richness({'a':4,'b':6},10)==2
    raw,meta=m.load();d,qc=m.density(raw['density']);f,fqc=m.animal(raw['fish'],'fish');sw=swaths(raw['fish'],f)
    rows=enriched(m.join(d,f),sw);assert len(rows)==109
    a=annual(rows,sw);assert len(a)==32
    # Area canopy height may be positive next to a zero-count quadrat;
    # 299 rejected such events. In sensitivity only, ignore canopy height at
    # zero-density quadrats (their density*height term is zero); do not impute
    # a positive-plant height. All full occupancy rows should remain unchanged.
    alt=raw['density'].copy();mask=(pd.to_numeric(alt.density,errors='coerce')==0)&(pd.to_numeric(alt.canopy_height_cm,errors='coerce')>0)
    alt.loc[mask,'canopy_height_cm']='0'
    dd,qq=m.density(alt);rr=enriched(m.join(dd,f),sw)
    aa=annual(rr,sw)
    # Relaxation can add alternative visits in a previously unique year.
    # Audit resulting support rather than assert unchanged pair eligibility.
    old={(x['transect'],x['year']) for x in a};new={(x['transect'],x['year']) for x in aa}
    panels={'full_occupancy':panel(a),'same_month':panel([r for r in a if r['same_month']]),
         'no_known_estimate':panel([r for r in a if not r['known_estimate']]),'no_SVD':panel([r for r in a if not r['flagged']]),
         'relaxed_zero_density_height_exact_occupancy':panel(annual(rr,sw,False))}
    pred={y:{k:m.predict(rr,k,y) for k in ('meadow','year','transect')} for y in ('abundance','richness')}
    out={'source':meta,'audit':{'primary_rows':len(rows),'relaxed_rows':len(rr),'relaxed_density_events':len(dd),'zero_density_positive_height_rows':int(mask.sum()),'relaxed_density_exclusions':qq,'full_occupancy_pairs':len(a),'relaxed_full_occupancy_pairs':len(aa),'shared_full_pairs':len(old&new)},'panels':panels,'relaxed_cross_section_prediction':pred,
         'limits':['Response-open follow-up of 299. All complete-occupancy primary annual pairs reproduced, 32, not an independent confirmation. Fish provider categories, including mixed taxonomic ranks, not true species richness. Exact individual rarefaction pools two recorded swath profiles or averages rarefied per-swath profiles; same fish may occur in both swaths. Eligibility requires at least k recorded individuals at both years, changes support; compare raw and standardized richness on identical support.','Joint density/height slopes are separate adjusted associations; augmented nuisance adds depth change, signed date shift, observer group change to meadow/year fixed effects. Same observer subset is recorded-count sensitivity, not calibrated detectability. Leave-meadow-out conditional diagnostic, not independent inference. No p-values, causal use or actual disturbance.','Relaxed density rule accepts positive canopy height at zero density quadrats as area-level height; ignores such height in positive-only height mean and zero-density product. Does not change measurements in original fully occupied quadrats, but may change unique-visit eligibility; audit full-pair overlap. Check broader cross-sectional sample selection. Source data providers request contact/collaboration before manuscript use. No protected main/TNC changes.']}
    (O/'results.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print('HAKAI_RAREFIED_JSON '+json.dumps(out,allow_nan=False),flush=True)
if __name__=='__main__':main()
