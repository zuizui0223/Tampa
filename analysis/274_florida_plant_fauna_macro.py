#!/usr/bin/env python3
"""Large-sample, co-sampled foundation-plant composition and associated faunal richness.
McHenry et al. public author tables. Not an estimate of herbivory, pollination or causal diversity.
"""
import collections as C,csv,hashlib,io,json,math,re,sys,urllib.request as U
from pathlib import Path
import numpy as np
from scipy.optimize import linear_sum_assignment
from sklearn.ensemble import HistGradientBoostingRegressor
O=Path('florida_plant_fauna');O.mkdir(exist_ok=True)
REF='79a729cd6acc6fdb8ec16a1254be7cd26baff3f7'
BASE='https://raw.githubusercontent.com/jennmchenry1/Modeling-the-Biodiversity-Enhancement-Value-of-Seagrass-Beds/'+REF+'/final_datasets/'
SRC={'seine':('FWCC_FIM_faunal_richness_seine_survey_data.csv','28a723062633febd246df972fba1b05244e1b529'),'trawl':('FWCC_FIM_faunal_richness_ottertrawl_survey_data.csv','ea6d5b0a2dffda3b1a825a6919476c19592c5ca4'),'plants':('FWCC_FIM_seagrass_data.csv','b5a4680eea6a0cc394f315e0e5660932b716f597')}
SPECIES=['TH_PA','SY_PA','HA_PA']
ENV=['Longitude','Latitude','Depth','Dist_To_Shore','Dist_To_River','Primary.productivity.Max','Temperature.Min','Salinity.Min','Dissolved.oxygen.Min']
SED=['Sand','Mud','Rocks']
def group(a,f):
    d=C.defaultdict(list)
    for x in a:d[f(x)].append(x)
    return d
def mean(v):return float(np.mean(v)) if len(v) else None
def num(v):
    try:x=float(v);return x if math.isfinite(x) else None
    except (ValueError,TypeError):return None
def raw_sources():
    data={};meta={}
    for k,(name,blob) in SRC.items():
        with U.urlopen(U.Request(BASE+name,headers={'User-Agent':'Tampa-seagrass-research/1.0','Accept-Encoding':'identity'}),timeout=60) as f:b=f.read(10_000_001)
        assert len(b)<=10_000_000 and hashlib.sha1(('blob '+str(len(b))+'\0').encode()+b).hexdigest()==blob
        (O/name).write_bytes(b)
        r=csv.DictReader(io.StringIO(b.decode('utf-8-sig')))
        rows=list(r);assert len(rows)>100 and all(None not in x for x in rows)
        data[k]=rows;meta[k]={'url':BASE+name,'git_blob':blob,'sha256':hashlib.sha256(b).hexdigest(),'bytes':len(b),'rows':len(rows),'header':r.fieldnames,'first':{p:rows[0].get(p) for p in ('Reference','Gear_Type','Seagrass_PA','SeagrassCover','TH_PA','SY_PA','HA_PA','Hill0_raw','month','year')}}
    return data,meta
def audit_plant_join(fauna,plants):
    # Do not join by geography or infer time from nearby records. Animal table already includes
    # plant fields; independent exact-event audit against published plant-model subset only.
    if not plants or 'Reference' not in plants[0]:return {'status':'no_source_reference'}
    p=group(plants,lambda x:x['Reference']);shared=0;single=0;disagree=C.Counter();duplicates=0
    for r in fauna:
        k=r['Reference']
        if k not in p:continue
        shared+=1
        if len(p[k])!=1:duplicates+=1;continue
        single+=1;v=p[k][0]
        for f in ['TH_PA','SY_PA','HA_PA','Seagrass_PA','SeagrassCover','Latitude','Longitude','year','month','Gear_Type']:
            if f not in r or f not in v:continue
            a,b=r[f],v[f]
            if f=='Gear_Type':ok=a==b
            else:ok=(num(a)==num(b)) or (num(a) is not None and num(b) is not None and abs(num(a)-num(b))<1e-7)
            if not ok:disagree[f]+=1
    return {'shared_reference':shared,'unique_joined':single,'ambiguous_plant_reference':duplicates,'field_disagreements':dict(disagree),'note':'Different independently thinned source model subsets; no inferred missing plants or fauna.'}
def clean(rows):
    required={'Reference','Gear_Type','year','month','Hill0_raw','SeagrassCover','Seagrass_PA',*SPECIES,*SED,*ENV}
    assert required<=set(rows[0]),required-set(rows[0])
    q=C.Counter();a=[];g=group(rows,lambda r:r['Reference']);repeats=[]
    for k,v in g.items():
        if not k.strip():q['missing_reference']+=len(v);continue
        fields=list(required-{'Reference'})
        if len({tuple(r[f] for f in fields) for r in v})!=1:q['conflicting_event_rows']+=len(v);continue
        q['identical_analysis_field_duplicate']+=len(v)-1
        r=v[0]
        if not re.fullmatch('[A-Za-z]{3}[0-9]+',k):q['invalid_reference_format']+=1;continue
        year=num(r['year']);month=num(r['month']);rich=num(r['Hill0_raw']);cov=num(r['SeagrassCover']);pa=num(r['Seagrass_PA'])
        sp=[num(r[f]) for f in SPECIES];sed=[num(r[f]) for f in SED];env=[num(r[f]) for f in ENV]
        if year is None or month is None or not year.is_integer() or not 1997<=year<=2017 or not month.is_integer() or not 1<=month<=12:q['invalid_calendar']+=1;continue
        if rich is None or rich<0 or not rich.is_integer() or cov is None or not 0<=cov<=100 or pa not in (0,1) or any(x not in (0,1) for x in sp+sed):q['invalid_response_cover_or_binary']+=1;continue
        if any(x is None for x in env):q['incomplete_environment']+=1;continue
        if not -100<=env[0]<=-70 or not 23<=env[1]<=33:q['coordinates_outside_domain']+=1;continue
        n=int(sum(sp));q['presence_cover_mismatch']+=int(bool(cov>0)!=bool(pa));q['named_species_without_seagrass_flag']+=int(n>0 and pa==0)
        # Positive seagrass cover + positive flag + at least one of three recorded taxa.
        # Other species not recorded by the three flags; never equate with full plant richness.
        if not (cov>0 and pa==1 and n>0):
            q['outside_focal_occupied_panel']+=1;continue
        if not r['Gear_Type'].strip():q['gear_missing']+=1;continue
        a.append({'id':k,'prefix':k[:3],'gear':r['Gear_Type'],'year':int(year),'month':int(month),'y':int(rich),'cover':cov,'sp':list(map(int,sp)),'n':n,'sed':list(map(int,sed)),'env':env,'lon':env[0],'lat':env[1],'depth':env[2]})
    return a,dict(q)
def hav(x,y):
    lat1=np.deg2rad(np.array([r['lat'] for r in x]))[:,None];lat2=np.deg2rad(np.array([r['lat'] for r in y]))[None,:]
    lon1=np.deg2rad(np.array([r['lon'] for r in x]))[:,None];lon2=np.deg2rad(np.array([r['lon'] for r in y]))[None,:]
    h=np.sin((lat1-lat2)/2)**2+np.cos(lat1)*np.cos(lat2)*np.sin((lon1-lon2)/2)**2
    return 2*6371.0088*np.arcsin(np.sqrt(np.clip(h,0,1)))
def pair(a,coverlim,depthlim,distlim,anchor=None,exact_sed=True):
    # Distinct contemporaneous events within same observed survey prefix and month/year.
    # Require shared named plant species; optionally require a particular shared taxon.
    out=[]
    key=lambda r:(r['gear'],r['prefix'],r['year'],r['month'],tuple(r['sed']) if exact_sed else ())
    for k,v in group(a,key).items():
        c=[r for r in v if r['n']==1 and (anchor is None or r['sp'][anchor])]
        t=[r for r in v if r['n']>=2 and (anchor is None or r['sp'][anchor])]
        if not c or not t:continue
        dc=np.abs(np.array([r['cover'] for r in c])[:,None]-np.array([r['cover'] for r in t])[None,:])
        dd=np.abs(np.array([r['depth'] for r in c])[:,None]-np.array([r['depth'] for r in t])[None,:])
        di=hav(c,t);same=np.asarray([r['sp'] for r in c])@np.asarray([r['sp'] for r in t]).T>0
        valid=same&(dc<=coverlim)&(dd<=depthlim)&(di<=distlim)
        if not valid.any():continue
        cost=dc/coverlim+dd/depthlim+di/distlim;pen=(len(c)+len(t)+1)*4
        # Maximum cardinality, then minimum standardized covariate gap.
        ii,jj=linear_sum_assignment(np.c_[np.where(valid,cost,2*pen),np.full((len(c),len(c)),pen)])
        for i,j in zip(ii,jj):
            if j>=len(t) or not valid[i,j]:continue
            x,y=c[i],t[j]
            out.append({'prefix':x['prefix'],'year':x['year'],'month':x['month'],'single':x['id'],'mixed':y['id'],'single_species':SPECIES[x['sp'].index(1)],'mix_species':[s for s,z in zip(SPECIES,y['sp']) if z],'single_y':x['y'],'mixed_y':y['y'],'delta':y['y']-x['y'],'log_delta':math.log1p(y['y'])-math.log1p(x['y']),'cover_delta':y['cover']-x['cover'],'depth_delta':y['depth']-x['depth'],'distance_km':float(di[i,j]),'single_cover':x['cover'],'mixed_cover':y['cover']})
    assert len({r['single'] for r in out})==len(out)==len({r['mixed'] for r in out})
    return out
def match_summary(a):
    if not a:return {'pairs':0,'prefixes':0}
    g=group(a,lambda r:r['prefix']);fs=['delta','log_delta','cover_delta','depth_delta','single_y','mixed_y','single_cover','mixed_cover','distance_km']
    X=np.array([[mean([r[f] for r in v]) for f in fs] for _,v in sorted(g.items())])
    m=X.mean(0);o={'pairs':len(a),'prefixes':len(g),'pair_equal':{f:mean([r[f] for r in a]) for f in fs},'prefix_equal':dict(zip(fs,m.tolist())),'prefix_deltas':{k:{'n':len(v),**{f:mean([r[f] for r in v]) for f in fs[:4]}} for k,v in sorted(g.items())},'pairs_by_single_species':dict(C.Counter(r['single_species'] for r in a)),'positive_prefixes':int((X[:,0]>0).sum()),'negative_prefixes':int((X[:,0]<0).sum())}
    if len(g)>=5:
        rng=np.random.default_rng(20261201);v=X[rng.integers(len(g),size=(30000,len(g)))].mean(1);o['conditional_prefix_bootstrap95']=dict(zip(fs,np.quantile(v,[.025,.975],axis=0).T.tolist()))
    if len(g)>1:
        z=(X.sum(0)-X)/(len(g)-1);o['leave_prefix_out_delta_range']=[float(z[:,0].min()),float(z[:,0].max())]
    return o
def features(a):
    # Model inputs from original survey and environmental table; no outcome-derived features.
    return np.array([[*r['env'],*r['sed'],r['cover'],math.sin(2*math.pi*r['month']/12),math.cos(2*math.pi*r['month']/12),r['year'],r['n'],*r['sp']] for r in a],float)
def cv(a,mode):
    if len(a)<300:return {'status':'INSUFFICIENT','n':len(a)}
    # Held survey prefix or contiguous year bins. Only observed focal-occupied samples.
    # Exclude fold prefixes <30 from all models, before looking at outcomes.
    f=(lambda r:r['prefix']) if mode=='prefix' else (lambda r:str((r['year']-1997)//5))
    cnt=C.Counter(f(r) for r in a);a=[r for r in a if cnt[f(r)]>=30]
    labels=np.array([f(r) for r in a]);ks=sorted(set(labels));y=np.array([r['y'] for r in a]);X=features(a);b=X.shape[1]-4
    if len(ks)<4:return {'status':'INSUFFICIENT_GROUPS','n':len(a),'folds':len(ks)}
    masks={'cover_environment':list(range(b)),'plus_named_species_count':list(range(b+1)),'plus_species_identity':list(range(b))+list(range(b+1,b+4))}
    pred={k:np.full(len(a),np.nan) for k in masks};folds={}
    for k in ks:
        te=labels==k;tr=~te
        if tr.sum()<200:return {'status':'INSUFFICIENT_TRAIN','fold':k}
        folds[k]={'n':int(te.sum()),'mean_y':float(y[te].mean()),'mse':{},'poisson_deviance':{}}
        for name,idx in masks.items():
            model=HistGradientBoostingRegressor(loss='poisson',max_iter=160,max_leaf_nodes=15,min_samples_leaf=25,learning_rate=.055,l2_regularization=1,early_stopping=False,random_state=20261201)
            model.fit(X[tr][:,idx],y[tr]);p=np.maximum(model.predict(X[te][:,idx]),1e-6);pred[name][te]=p
            folds[k]['mse'][name]=float(np.mean((p-y[te])**2))
            yy=y[te];dev=2*(p-yy+np.where(yy>0,yy*np.log(np.maximum(yy,1e-12)/p),0))
            folds[k]['poisson_deviance'][name]=float(dev.mean())
    mse={m:mean([f['mse'][m] for f in folds.values()]) for m in masks};dev={m:mean([f['poisson_deviance'][m] for f in folds.values()]) for m in masks}
    return {'status':'EXECUTED','n':len(a),'folds':folds,'equal_fold_mse':mse,'equal_fold_deviance':dev,'mse_gain':{m:1-v/mse['cover_environment'] for m,v in mse.items()},'deviance_gain':{m:1-v/dev['cover_environment'] for m,v in dev.items()}}
def main():
    data,meta=raw_sources();res={'source_commit':REF,'sources':meta,'panels':{},'limits':['Large regional FWC survey observations, not global data, not a pollination/grazing/seed-fate study. Hill0_raw is detected fish plus invertebrate taxon richness per net survey. Plant flags for three dominant taxa only, mixed means >=2 of three recorded, not full plant richness or true monoculture. No interaction of individual animal with a named plant inferred.','Author data are analysis-ready spatially thinned subsets, not all original FWC catches. Use original co-sampled plant fields in fauna tables; exact ID plant-table audit only, no reconstructed observations. Gear types analyzed separately; actual depth variable retained rather than impose nominal bin boundaries.','Matched contemporaneous samples with same survey-ID prefix, month/year, sediment flags, shared named taxon and cover/depth/distance calipers. Prefix is source code, not independently verified geographic estuary. Each sample used once per contrast; anchor-specific panels overlap and are not independent. No randomization, habitat confounding and detectability remain.','Equal prefix mean and conditional prefix bootstrap are exploratory; few regional units, not nationwide probability sample or causal mixture effect. Held-prefix/year fixed models compare same occupied support; predictive information is not mechanism. No new p-value or meta-analysis.','Prior McHenry et al. DOI 10.1111/ddi.13379 established positive effects of cover/presence and spatial heterogeneity. Here conditional mixed/one-named-species contrasts and identity versus count on matched cover are new calculations, not claimed first biodiversity enhancement discovery.']}
    ledger={}
    for gear in ('seine','trawl'):
        a,qc=clean(data[gear]);assert a
        print('FIM_QC '+json.dumps({'gear':gear,'n':len(a),'qc':qc,'gear_labels':dict(C.Counter(r['gear'] for r in a)),'prefixes':dict(C.Counter(r['prefix'] for r in a)),'plant_n':dict(C.Counter(r['n'] for r in a))}),flush=True)
        stats={}
        for k,c,d,l,sed in [('primary',10,.25,10,True),('tight',5,.25,5,True),('broad',20,.5,20,True),('without_sediment',10,.25,10,False)]:
            v=pair(a,c,d,l,exact_sed=sed);stats[k]=match_summary(v);ledger[gear+'|'+k]=v
        for i,s in enumerate(SPECIES):
            v=pair(a,10,.25,10,i,True);stats['anchor_'+s]=match_summary(v);ledger[gear+'|anchor_'+s]=v
        desc={str(k):{'n':len(v),'mean_richness':mean([r['y'] for r in v]),'mean_cover':mean([r['cover'] for r in v])} for k,v in sorted(group(a,lambda r:tuple(r['sp'])).items())}
        res['panels'][gear]={'source_rows':len(data[gear]),'valid_focal_occupied':len(a),'gear_labels':dict(C.Counter(r['gear'] for r in a)),'prefixes':dict(C.Counter(r['prefix'] for r in a)),'year_range':[min(r['year'] for r in a),max(r['year'] for r in a)],'qc':qc,'plant_join_audit':audit_plant_join(data[gear],data['plants']),'composition_descriptive':desc,'matched':stats,'held_group_cv':{k:cv(a,k) for k in ('prefix','year')}}
    (O/'result.json').write_text(json.dumps(res|{'matched_ledger':ledger},indent=2,allow_nan=False)+'\n')
    print('FIM_RESULT '+json.dumps(res,allow_nan=False))
if __name__=='__main__':main()
