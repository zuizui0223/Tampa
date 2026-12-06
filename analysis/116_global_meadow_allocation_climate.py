#!/usr/bin/env python3
"""Global paired above-/belowground biomass at matched thermal geography."""
import collections as C, hashlib, importlib.util, json, math, urllib.request as U
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from netCDF4 import Dataset
sp=importlib.util.spec_from_file_location('src',Path(__file__).with_name('114_global_seagrass_929968_feasibility.py'))
m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m)
O=Path('global_meadow_allocation_climate');O.mkdir(exist_ok=True)
SHA='84e067f41637bc1031ee64487b5cb634500d6507698f0b11c42d25a6985946a5'
SST_SHA='5bcb7c974b5e440466d477d209b02fa538a41f173cebe9611ab6e729c130c346'
URL='https://psl.noaa.gov/thredds/fileServer/Datasets/noaa.oisst.v2.highres/sst.mon.ltm.1991-2020.nc'
def xyz(lat,lon):
    a,b=np.deg2rad(lat),np.deg2rad(lon)
    return np.stack([np.cos(a)*np.cos(b),np.cos(a)*np.sin(b),np.sin(a)],axis=-1)
def climate():
    with U.urlopen(U.Request(URL,headers={'User-Agent':'Tampa-seagrass-macroecology/1.0','Accept-Encoding':'identity'}),timeout=120) as r:b=r.read(100_000_001)
    assert hashlib.sha256(b).hexdigest()==SST_SHA,hashlib.sha256(b).hexdigest()
    with Dataset('memory',memory=b) as nc:
        s=np.ma.filled(nc.variables['sst'][:],np.nan).astype(np.float32)
        lat=np.asarray(nc.variables['lat'][:]);lon=np.asarray(nc.variables['lon'][:])
        assert s.shape==(12,720,1440) and nc.variables['sst'].units.lower() in ('degc','degree_c','degrees_c','degree_celsius','degrees_celsius')
    ok=np.isfinite(s).all(0)&(s>=-3).all(0)&(s<=45).all(0)
    i,j=np.where(ok);v=s[:,i,j];coords=xyz(lat[i],lon[j])
    return cKDTree(coords),v.mean(0),v.max(0)-v.min(0),i,j
def parse(raw,cl):
    rr,k,header=m.tabular(raw);out=[];audit=C.Counter();seen=set()
    for x in rr:
        vals=tuple(x.values());dupe=vals in seen;seen.add(vals)
        a,b=m.parse_num(x[k['ag']]),m.parse_num(x[k['bg']]);lat,lon=m.parse_num(x[k['lat']]),m.parse_num(x[k['lon']])
        if a is None or b is None or a<=0 or b<=0:continue
        audit['paired_positive']+=1
        if dupe:audit['exact_duplicate_extra']+=1
        if lat is None or lon is None or not -90<=lat<=90 or not -180<=lon<=180:
            audit['invalid_coords']+=1;continue
        ref=x[k['ref']].strip();gen=x[k['genus']].strip();reg=x[k['region']].strip()
        if not ref or not gen or not reg:audit['missing_identity']+=1;continue
        out.append({'ref':ref,'genus':gen,'region':reg,'habitat':x[k['habitat']].strip() or 'unknown','lat':lat,'lon':lon,
                    'a':math.log(a),'b':math.log(b),'duplicate':dupe})
    assert audit['paired_positive']==1916,audit
    tree,mean,amp,i,j=cl;d,idx=tree.query(xyz([x['lat'] for x in out],[x['lon'] for x in out]))
    for x,di,p in zip(out,d,idx):
        x.update(km=float(6371.0088*2*np.arcsin(min(1.,di/2))),mean=float(mean[p]),amp=float(amp[p]),cell=(int(i[p]),int(j[p])))
    return out,dict(audit),header
def aggregate(rr,km,duplicate=False,cell=False):
    groups=C.defaultdict(list)
    for x in rr:
        if x['km']>km or (x['duplicate'] and not duplicate):continue
        key=(x['ref'],x['genus'],x['cell'] if cell else (x['lat'],x['lon']))
        groups[key].append(x)
    out=[]
    for key,z in sorted(groups.items(),key=lambda a:repr(a[0])):
        med=lambda k:float(np.median([x[k] for x in z]))
        h={x['habitat'] for x in z};reg={x['region'] for x in z}
        out.append({'ref':key[0],'genus':key[1],'location':repr(key[2]),'habitat':next(iter(h)) if len(h)==1 else 'mixed_recorded',
                    'region':next(iter(reg)) if len(reg)==1 else 'mixed_recorded','a':med('a'),'b':med('b'),'mean':med('mean'),'amp':med('amp'),'km':med('km'),'rows':len(z)})
    return out
def describe(rr):
    return {'locations':len(rr),'source_rows':sum(r['rows'] for r in rr),'refs':len({r['ref'] for r in rr}),'genera':len({r['genus'] for r in rr}),
            'genus_counts':dict(C.Counter(r['genus'] for r in rr)),'region_counts':dict(C.Counter(r['region'] for r in rr)),
            'median_ocean_match_km':float(np.median([r['km'] for r in rr])) if rr else None}
def matrices(rr,within,adjust=True):
    gs=sorted({r['genus'] for r in rr});hs=sorted({r['habitat'] for r in rr})
    # explicit contrasts; effect units: doubling of AGB, 5 C.
    X=np.array([[r['a']/math.log(2),r['mean']/5,r['amp']/5]+
        ([float(r['habitat']==h) for h in hs[1:]] if adjust else [])+
        ([] if within else ([1.]+([float(r['genus']==g) for g in gs[1:]] if adjust else []))) for r in rr])
    y=np.array([r['b'] for r in rr]);refs=sorted({r['ref'] for r in rr})
    ri=np.array([refs.index(r['ref']) for r in rr]);w=1/np.bincount(ri)[ri]
    names=['agb_double','mean_sst_5C','seasonal_amplitude_5C']+(['habitat:'+h for h in hs[1:]] if adjust else [])+([] if within else ['intercept']+(['genus:'+g for g in gs[1:]] if adjust else []))
    if within:
        groups=C.defaultdict(list)
        for i,r in enumerate(rr):groups[(r['ref'],r['genus'])].append(i)
        for idx in groups.values():
            X[idx]-=X[idx].mean(0);y[idx]-=y[idx].mean()
        # Drop only zero/linearly dependent nuisance columns, never a primary term.
        use=list(range(3))
        rank=np.linalg.matrix_rank(X[:,use])
        if rank<3:return None
        for i in range(3,X.shape[1]):
            r=np.linalg.matrix_rank(X[:,use+[i]])
            if r>rank:use.append(i);rank=r
        X=X[:,use];names=[names[i] for i in use]
    return X,y,ri,w,refs,names
def regression(rr,within,adjust=True,boot=999):
    if len(rr)<10:return {'status':'STOP_small_n','support':describe(rr)}
    t=matrices(rr,within,adjust)
    if t is None:return {'status':'STOP_rank','support':describe(rr)}
    X,y,ri,w,refs,names=t
    n=len(refs);support=describe(rr);g=C.defaultdict(list)
    for r in rr:g[(r['ref'],r['genus'])].append(r['amp'])
    informative={k[0] for k,z in g.items() if max(z)-min(z)>=1}
    support['references_with_within_genus_amp_range_ge_1C']=len(informative)
    def fit(weights):
        z=np.sqrt(weights);coef,_,rank,_=np.linalg.lstsq(X*z[:,None],y*z,rcond=1e-10)
        # Rank can fail on nuisance dummies when clusters omitted; require core
        # terms identifiable via residualizing against nuisance.
        if rank<X.shape[1]:
            A=X[:,3:]*z[:,None];B=X[:,:3]*z[:,None]
            if A.size:B=B-A@np.linalg.lstsq(A,B,rcond=1e-10)[0]
            if np.linalg.matrix_rank(B,tol=1e-9)<3:return None
        return coef[:3]
    p=fit(w)
    if p is None:return {'status':'STOP_rank','support':support}
    gate=n>=10 and support['genera']>=3 and len(rr)>=30 and (not within or len(informative)>=10)
    rng=np.random.default_rng(116);bs=[]
    if gate and boot:
        for _ in range(boot):
            k=np.bincount(rng.integers(0,n,n),minlength=n)
            c=fit(w*k[ri])
            if c is not None:bs.append(c)
    ci=np.quantile(bs,[.025,.975],axis=0).T.tolist() if len(bs)>=boot*.8 and len(bs)>0 else [None]*3
    return {'status':'estimated' if gate else 'descriptive_below_gate','support':support,'coefficients':{k:{'log_beta':float(v),'multiplicative_ratio':float(np.exp(np.clip(v,-700,700))),'conditional_ci_log':q} for k,v,q in zip(names[:3],p,ci)},'bootstrap_valid':len(bs)}
def within_rows(rr):
    g=C.defaultdict(list)
    for r in rr:g[(r['ref'],r['genus'])].append(r)
    return [x for z in g.values() if len(z)>=2 and max(x['amp'] for x in z)-min(x['amp'] for x in z)>=1 for x in z]
def predictive(rr):
    if len({r['ref'] for r in rr})<10:return {'status':'STOP'}
    refs=sorted({r['ref'] for r in rr});fold={r:i%5 for i,r in enumerate(sorted(refs,key=lambda x:hashlib.sha256(x.encode()).hexdigest()))}
    gs=sorted({r['genus'] for r in rr});hs=sorted({r['habitat'] for r in rr})
    X=np.array([[r['a']/math.log(2)]+[float(r['genus']==g) for g in gs]+[float(r['habitat']==h) for h in hs] for r in rr])
    Z=np.array([[r['mean']/5,r['amp']/5] for r in rr]);y=np.array([r['b'] for r in rr]);fs=np.array([fold[r['ref']] for r in rr])
    rec=C.defaultdict(list);excluded=0
    for f in range(5):
        tr=fs!=f;te=fs==f
        known={rr[i]['genus'] for i in np.where(tr)[0]};te=te&np.array([r['genus'] in known for r in rr])
        excluded+=int((fs==f).sum()-te.sum())
        if not te.any():continue
        rt=C.Counter(rr[i]['ref'] for i in np.where(tr)[0]);w=np.array([1/rt[rr[i]['ref']] for i in np.where(tr)[0]]);w=w/w.mean()
        pp=[]
        for A in (X,np.c_[X,Z]):
            mu=A[tr].mean(0);sd=A[tr].std(0);sd[sd==0]=1
            B=np.c_[np.ones(len(A)),(A-mu)/sd]
            q=B[tr]*np.sqrt(w[:,None]);target=y[tr]*np.sqrt(w)
            reg=np.eye(q.shape[1]);reg[0,0]=0
            v=np.linalg.solve(q.T@q+reg,q.T@target);pp.append(B[te]@v)
        for i,p0,p1 in zip(np.where(te)[0],*pp):rec[rr[i]['ref']].append(((y[i]-p0)**2,(y[i]-p1)**2))
    e=np.array([np.mean(z,axis=0) for z in rec.values()])
    if not len(e):return {'status':'STOP'}
    a,b=e.mean(0);return {'refs':len(e),'scored_locations':sum(map(len,rec.values())),'excluded_unseen_genus_locations':excluded,'mse_base':float(a),'mse_climate':float(b),'skill_pct':float(100*(a-b)/a),'references_improved':int((e[:,1]<e[:,0]).sum())}
def selftest():
    assert abs(np.linalg.norm(xyz(0,0)-xyz(0,90))-np.sqrt(2))<1e-10
    # exact linear allometry, known slopes.
    rng=np.random.default_rng(1);r=[]
    for j in range(12):
        for k in range(6):
            a,t,s=rng.uniform(1,4),rng.uniform(10,25),rng.uniform(2,10)
            r.append(dict(ref=str(j),genus=str(j%3),habitat='h',region='r',location=str(k),rows=1,km=0.,a=a,b=.8*a/math.log(2)+.2*t/5+.6*s/5+j,mean=t,amp=s))
    x=regression(r,True,boot=0)
    assert abs(x['coefficients']['seasonal_amplitude_5C']['log_beta']-.6)<1e-8
def main():
    selftest();raw=m.download();assert hashlib.sha256(raw).hexdigest()==SHA,hashlib.sha256(raw).hexdigest()
    rr,audit,header=parse(raw,climate());out={}
    for km,dupe,cell in [(100,False,False),(50,False,False),(25,False,False),(100,True,False),(100,False,True)]:
        label=f'{km}km|duplicates={dupe}|cell={cell}';z=aggregate(rr,km,dupe,cell);w=within_rows(z)
        primary=(km==100 and not dupe and not cell)
        out[label]={'across_unadjusted':regression(z,False,False,999 if primary else 0),
            'across_adjusted':regression(z,False,True,999 if primary else 0),
            'within_reference_genus':regression(w,True,True,999 if primary else 0),
            'across_same_support':regression(w,False,True,0),'held_reference':predictive(z),
            'within_leave_genus':{g:regression(within_rows([r for r in z if r['genus']!=g]),True,True,0) for g in sorted({r['genus'] for r in w})}}
        if primary:
            (O/'location_medians.json').write_text(json.dumps(z,ensure_ascii=False,allow_nan=False)+'\n')
    result={'source_sha256':SHA,'sst_sha256':SST_SHA,'audit':audit,'header':header,'panels':out,'limits':['Positive AGB and BGB paired rows, location medians, genus not species; mixed habitat label where source records differ. Reference strings not verified papers. Cross-sectional climatology proxy not disturbance exposure or actual resilience. No causal inference.','Within model uses only reference-genus groups spanning >=1 C seasonal amplitude, so restricted support differs from global pooled analysis. Conditional reference bootstrap, not independent sites. Duplicate/cell/distance sensitivities are not new independent evidence.']}
    (O/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print('GLOBAL_ALLOCATION_JSON '+json.dumps(result,allow_nan=False),flush=True)
if __name__=='__main__':main()
