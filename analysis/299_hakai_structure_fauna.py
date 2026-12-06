#!/usr/bin/env python3
"""299: independent Hakai Zostera canopy/density and co-sampled fish.
Two fish swaths per event, explicit no_obs only, exact station-date joins.
No disturbance or causal habitat-function claim.
"""
import collections as C,datetime as D,hashlib,io,itertools,json,math,re,urllib.request as U
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.compose import ColumnTransformer
from sklearn.preprocessing import OneHotEncoder,StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.linear_model import Ridge
O=Path('hakai_structure_fauna');O.mkdir(exist_ok=True)
SRC={
'density':('seagrass-site-production','afa7695b8bce6743016c00e18d36dc66d4da1695','output/seagrass_density_survey.csv','5948ac30898b4b65e9dc9f26a32afa9146eb0e37',1152945),
'fish':('seagrass-fish-inverts','9f46d3d8585395b3e74c09a5106d23fe22170d8a','output/seagrass_fish_survey.csv','9f35ef0ae7049f6eab74ac7861e0a247ae0cdcce',462886),
'inverts':('seagrass-fish-inverts','9f46d3d8585395b3e74c09a5106d23fe22170d8a','output/seagrass_inverts_survey.csv','ec4614ee81b929fd8f3176f47d7a54eec44f19f1',358367)}
KEY=['organization','work_area','project','survey','site_id','date']
def load():
    data={};meta={}
    for k,(r,ref,path,blob,n) in SRC.items():
        url=f'https://raw.githubusercontent.com/HakaiInstitute/{r}/{ref}/{path}'
        with U.urlopen(U.Request(url,headers={'User-Agent':'Seagrass research reproducibility','Accept-Encoding':'identity'}),timeout=90) as f:b=f.read(n+1)
        assert len(b)==n and hashlib.sha1(f'blob {n}\0'.encode()+b).hexdigest()==blob,(k,'source drift')
        d=pd.read_csv(io.BytesIO(b),dtype=str,keep_default_na=False)
        d=d.replace({'NA':'','NaN':''})
        assert set(KEY)<=set(d)
        data[k]=d;meta[k]={'url':url,'git_blob':blob,'sha256':hashlib.sha256(b).hexdigest(),'bytes':n,'rows':len(d),'columns':list(d.columns)}
    return data,meta
def group(d):return d.groupby(KEY,sort=True,dropna=False)
def finite(x):return np.isfinite(x).all()
def num(z):return pd.to_numeric(z,errors='coerce').to_numpy(float)
def density(d):
    a={};qc=C.Counter()
    for key,z in group(d):
        if not all(key) or key[0]!='HAKAI' or key[2]!='MARINEGEO':qc['wrong_or_missing_key']+=1;continue
        if z.sample_type.nunique()!=1 or z.sample_type.iloc[0]!='seagrass_density':qc['type']+=1;continue
        try:dt=D.date.fromisoformat(key[-1])
        except ValueError:qc['date']+=1;continue
        if len(z)<5 or z.hakai_id.eq('').any() or z.hakai_id.duplicated().any():qc['insufficient_or_duplicate_sample']+=1;continue
        x=num(z.transect_dist_m);n=num(z.density);n2=num(z.density__m2_);h=num(z.canopy_height_cm);dep=num(z.depth)
        if not finite(x) or len(np.unique(x))!=len(x) or min(x)<0 or max(x)>30:qc['position']+=1;continue
        if not finite(n) or not finite(n2) or min(n)<0 or np.any(n!=np.round(n)) or not np.allclose(n2,n*16):qc['density']+=1;continue
        if not finite(dep) or min(dep)<0 or max(dep)>30:qc['depth']+=1;continue
        pos=n>0
        if not pos.any():qc['no_detected_grass']+=1;continue
        if not finite(h[pos]) or np.any(h[pos]<=0) or np.any(h[pos]>400):qc['positive_density_missing_or_implausible_height']+=1;continue
        if np.any(np.isfinite(h[~pos])&(h[~pos]>0)):qc['zero_density_positive_height']+=1;continue
        h=np.where(pos,h,0.)
        coords=num(z.decimal_lat);lon=num(z.decimal_long)
        valid=np.isfinite(coords)&np.isfinite(lon)
        a[key]={'date':dt,'n_quadrats':len(z),'positions':tuple(sorted(x.tolist())),'occupancy':float(pos.mean()),
            'density':float(n2.mean()),'height':float(h[pos].mean()),'structure_proxy':float(np.mean(n2*h/100)),
            'depth':float(dep.mean()),'lat':float(coords[valid].mean()) if valid.any() else None,'lon':float(lon[valid].mean()) if valid.any() else None}
    return a,dict(qc)
def animal(d,kind):
    a={};qc=C.Counter();obs=C.Counter();species=C.Counter()
    for key,z in group(d):
        if not all(key) or key[0]!='HAKAI' or key[2]!='MARINEGEO':qc['wrong_or_missing_key']+=1;continue
        if z.sample_type.nunique()!=1 or z.sample_type.iloc[0]!=kind:qc['type']+=1;continue
        if z.hakai_id.eq('').any() or z.hakai_id.duplicated().any():qc['duplicate_or_missing_observation_ID']+=1;continue
        if z.surveyor.eq('').any() or z.collected_start.eq('').any():qc['missing_swath_key']+=1;continue
        sw=list(z.groupby(['surveyor','collected_start'],sort=True));obs[len(sw)]+=1
        if len(sw)!=2:qc['not_two_swaths']+=1;continue
        results=[];valid=True;estimated=0;unknown_est=0;flags=0
        for (observer,start),g in sw:
            sp=g.species.str.strip();q=num(g.quantity);zero=sp.eq('no_obs').to_numpy()
            if zero.any():
                if not zero.all() or np.any(np.isfinite(q)&(q!=0)):valid=False;break
                results.append((observer,{},0.))
            else:
                if sp.eq('').any() or not finite(q) or np.any(q<=0) or np.any(q!=np.round(q)):valid=False;break
                counts=C.Counter()
                for k,v in zip(sp,q):counts[k]+=float(v)
                results.append((observer,dict(counts),sum(counts.values())))
            if 'estimated_quantity' in g:
                estimated+=int(g.estimated_quantity.str.upper().eq('TRUE').sum())
                unknown_est+=int(g.estimated_quantity.eq('').sum())
            if 'qc_flag_abunds' in g:flags+=int(g.qc_flag_abunds.eq('SVD').sum())
        if not valid:qc['invalid_quantity_or_conflicting_zero']+=1;continue
        prof=C.Counter()
        for _,dct,_ in results:prof.update({k:v/2 for k,v in dct.items()});species.update(dct.keys())
        a[key]={'abundance':float(np.mean([v[2] for v in results])),'richness':float(np.mean([len(v[1]) for v in results])),
                'profile':dict(prof),'observers':'|'.join(sorted(v[0] for v in results)),
                'estimated_rows':estimated,'unknown_estimate_rows':unknown_est,'flagged_abundance_rows':flags,
                'swath_counts':[float(v[2]) for v in results]}
    return a,{'exclusions':dict(qc),'swath_count_distribution':dict(obs),'category_counts':dict(species)}
def join(d,a):
    rows=[]
    for key in sorted(set(d)&set(a)):
        x,y=d[key],a[key]
        dt=x['date'];ang=2*math.pi*(dt.timetuple().tm_yday-1)/365.2425
        typ='edge' if 'EDGE' in key[4].upper() else 'interior' if 'INTERIOR' in key[4].upper() else 'other'
        rows.append({'meadow':key[3],'transect':key[4],'date':dt.isoformat(),'year':dt.year,'month':dt.month,'sin_doy':math.sin(ang),'cos_doy':math.cos(ang),'position_type':typ,**{k:v for k,v in x.items() if k!='date'},**y})
    return rows
BASE=['occupancy','depth','n_quadrats','year','sin_doy','cos_doy']
STRUCT=['log_density','log_height']
def predict(rows,mode,endpoint):
    d=pd.DataFrame(rows)
    if len(d)<50:return {'status':'too_few_rows','rows':len(d)}
    d['log_density']=np.log1p(d.density);d['log_height']=np.log1p(d.height)
    # Fixed model, same outcomes/rows; observer/timing/effort plus binary occupancy fraction.
    cats=['position_type','observers'];groupcol={'meadow':'meadow','year':'year','transect':'transect'}[mode]
    if mode=='transect':
        # Within-meadow station holdout, grouped by stable transect and assigned
        # to five folds using deterministic sorted order. No target information.
        mp={}
        for k,v in d.groupby('meadow'):
            for i,t in enumerate(sorted(v.transect.unique())):mp[t]=i%5
        d['fold']=d.transect.map(mp);cats=cats+['meadow'];groupcol='fold'
    g=d.groupby(groupcol).size();eligible=g[g>=5].index;d=d[d[groupcol].isin(eligible)].copy()
    groups=sorted(d[groupcol].unique());o={};total=0
    for k in groups:
        tr=d[d[groupcol]!=k];te=d[d[groupcol]==k]
        if len(tr)<40 or tr.meadow.nunique()<3 or tr.year.nunique()<2:continue
        if mode=='transect':te=te[te.meadow.isin(tr.meadow.unique())]
        if len(te)<5:continue
        y=np.log1p(tr[endpoint].to_numpy(float));yt=np.log1p(te[endpoint].to_numpy(float));err={}
        for name,cols in [('occupancy',BASE),('plus_density',BASE+[STRUCT[0]]),('plus_height',BASE+[STRUCT[1]]),('structure',BASE+STRUCT)]:
            pre=ColumnTransformer([('num',StandardScaler(),cols),('cat',OneHotEncoder(handle_unknown='ignore'),cats)])
            model=make_pipeline(pre,Ridge(alpha=5.,solver='lsqr'))
            model.fit(tr,y);pred=model.predict(te)
            err[name]=float(np.mean((pred-yt)**2))
        o[str(k)]={'n':len(te),'mse':err};total+=len(te)
    if len(o)<3:return {'status':'insufficient_folds','eligible_rows':len(d),'scored_folds':len(o)}
    mse={k:float(np.mean([z['mse'][k] for z in o.values()])) for k in next(iter(o.values()))['mse']}
    return {'status':'estimated','scored_rows':total,'folds':o,'equal_fold_mse':mse,'skill_pct':{k:100*(1-v/mse['occupancy']) for k,v in mse.items()}}
def bc(a,b):
    ks=set(a)|set(b);sa=sum(a.values());sb=sum(b.values())
    if sa<=0 or sb<=0:return None
    return sum(abs(a.get(k,0)/sa-b.get(k,0)/sb) for k in ks)/2
def annual(rows,same_positions=False):
    g=C.defaultdict(list)
    for r in rows:g[(r['meadow'],r['transect'],r['year'])].append(r)
    s=C.defaultdict(list)
    for (m,t,y),z in g.items():
        if len(z)==1:s[(m,t)].append(z[0])
    out=[]
    for (m,t),z in s.items():
        z=sorted(z,key=lambda r:r['year'])
        for a,b in zip(z,z[1:]):
            if b['year']!=a['year']+1:continue
            d0,d1=map(D.date.fromisoformat,[a['date'],b['date']]);dt=abs((D.date(2000,d0.month,d0.day)-D.date(2000,d1.month,d1.day)).days);dt=min(dt,366-dt)
            if dt>45 or abs(a['depth']-b['depth'])>1:continue
            if same_positions and a['positions']!=b['positions']:continue
            if a['n_quadrats']!=b['n_quadrats']:continue
            rec={'meadow':m,'transect':t,'year':b['year'],'source_date':a['date'],'target_date':b['date'],'stable_occupancy':abs(a['occupancy']-b['occupancy'])<=.1+1e-12,
                 'exact_occupancy':abs(a['occupancy']-b['occupancy'])<1e-12,'both_full_occupancy':a['occupancy']==b['occupancy']==1,
                 'fish_bc':bc(a['profile'],b['profile'])}
            for k in ['occupancy','density','height','structure_proxy','abundance','richness']:
                rec['before_'+k]=a[k];rec['after_'+k]=b[k];rec['d_'+k]=math.log1p(b[k])-math.log1p(a[k]) if k!='occupancy' else b[k]-a[k]
            out.append(rec)
    return out
def changes(rows):
    if not rows:return {'pairs':0}
    d=pd.DataFrame(rows);out={'pairs':len(d),'transects':int(d.transect.nunique()),'meadows':int(d.meadow.nunique()),'years':sorted(map(int,d.year.unique()))}
    vars=['density','height','structure_proxy','abundance','richness']
    # Within meadow equal transect weights for magnitude and correlation; raw
    # associations only, report support and leave-meadow-out diagnostics.
    agg=d.groupby(['meadow','transect'])[['d_'+v for v in vars]].mean().reset_index()
    reg=agg.groupby('meadow')[['d_'+v for v in vars]].mean()
    out['equal_meadow_log_change']=reg.mean().to_dict()
    out['pairs_abs_change_ge20pct']={k:int((np.abs(d['d_'+k])>=math.log(1.2)).sum()) for k in vars}
    out['pairs_abs_change_ge50pct']={k:int((np.abs(d['d_'+k])>=math.log(1.5)).sum()) for k in vars}
    out['median_fish_bc']=float(d.fish_bc.dropna().median()) if d.fish_bc.notna().any() else None
    out['association']={}
    for k in ['density','height','structure_proxy']:
      for y in ['abundance','richness']:
        def slope(z):
            # Residualize within meadow and target year (fixed effects).
            if len(z)<15 or z.meadow.nunique()<3:return None
            X=pd.get_dummies(z[['meadow','year']].astype(str),drop_first=True,dtype=float).to_numpy()
            X=np.column_stack([np.ones(len(z)),X]);a=z['d_'+k].to_numpy();b=z['d_'+y].to_numpy()
            a=a-X@np.linalg.pinv(X)@a;b=b-X@np.linalg.pinv(X)@b
            if a@a<1e-10:return None
            return float(a@b/(a@a))
        out['association'][k+'__'+y]={'slope':slope(d),'leave_meadow_out':{m:slope(d[d.meadow!=m]) for m in sorted(d.meadow.unique())}}
    return out
def main():
    data,meta=load();d,dqc=density(data['density']);f,fqc=animal(data['fish'],'fish');iv,iqc=animal(data['inverts'],'invertebrates')
    rows=join(d,f);assert len({(x['transect'],x['date']) for x in rows})==len(rows)
    # Macroinverts are two different protocols per provider; no pooled response
    # without identification of general vs targeted survey. Audit only.
    panels={}
    for lab,z in [('all',rows),('full_occupancy',[r for r in rows if r['occupancy']==1]),('no_SVD',[r for r in rows if r['flagged_abundance_rows']==0]),('no_known_estimate',[r for r in rows if r['estimated_rows']==0])]:
        panels[lab]={'rows':len(z),'meadows':len({r['meadow'] for r in z}),'transects':len({r['transect'] for r in z}),
            'years':dict(C.Counter(r['year'] for r in z)),'meadow_counts':dict(C.Counter(r['meadow'] for r in z)),
            'prediction':{y:{mode:predict(z,mode,y) for mode in ('meadow','year','transect')} for y in ('abundance','richness')}}
    aa={}
    for lab,z in [('same_effort',annual(rows)),('same_positions',annual(rows,True))]:
        aa[lab]={'all':changes(z),'stable':changes([r for r in z if r['stable_occupancy']]),'exact':changes([r for r in z if r['exact_occupancy']]),'both_full':changes([r for r in z if r['both_full_occupancy']])}
    out={'sources':meta,'audit':{'density_valid_events':len(d),'density_exclusions':dqc,'fish_valid_events':len(f),'fish_audit':fqc,'inverts_valid_events':len(iv),'inverts_audit':iqc,'joint_density_fish':len(rows),'joint_density_inverts_audit_only':len(set(d)&set(iv))},'panels':panels,'annual':aa,
      'limits':['Hakai Institute CC BY4.0, DOI 10.21966/ezev-0v96 and 10.21966/NMNG-SF35, pinned output CSV commits and blob IDs. Provider requests communication/collaboration before manuscripts; exploratory analysis only. Zostera marina density (shoots per m2), canopy height (cm); structure_proxy mean density x height in meters, not measured biomass or canopy volume. No survey missingness imputed.','Exact organization/work_area/project/survey/site_id/date join, independent density quadrats and two fish swaths at same transect-day. Fish swath key surveyor + collected_start per provider QC. Explicit no_obs may be zero, absent surveys never zero. Abundance mean recorded fish number per swath; richness mean count of provider taxon categories, not species-level richness. Estimates and flags retained primary, sensitivity shown. Invert protocol mixes general and targeted swaths, only audit, not pooled as abundance.','All primary events positive observed Zostera. Same-effort annual pairs require single visit per transect/year, consecutive years, season gap <=45d, depth difference <=1m, same quadrat count; identical positions sensitivity. Stable within 10pp not equivalence, no actual disturbance identified. Absolute log1p changes thresholds not exact proportional changes when baseline low. Within-meadow/year residual slopes descriptive, correlated transects and years, no p-values.','Held meadow, year, and within-meadow held transect group ridge alpha5, identical fold support and log1p outcome, equal fold MSE. Includes measured contemporaneous plant and fish sampling attributes; not future prediction or causal effects. Habitat and observer/detection confounding unresolved. No generality from one Canadian monitoring program. No protected manuscript changes.']}
    (O/'results.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print('HAKAI_STRUCTURE_JSON '+json.dumps(out,allow_nan=False),flush=True)
if __name__=='__main__':main()
