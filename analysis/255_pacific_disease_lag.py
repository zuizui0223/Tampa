#!/usr/bin/env python3
"""Longitudinal directional check of paired tidal-zone contrasts. Exploratory; no causal identification."""
import collections as C,datetime as D,hashlib,io,json,math,sys,zipfile
from pathlib import Path
import numpy as np
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler
ARCH='e02d92178a19089d3b3fe6d0ff7fa870a4524f5222aa7ccb23b2a3a446312891'
def group(a,f):
    d=C.defaultdict(list)
    for x in a:d[f(x)].append(x)
    return d
def mean(a):return float(np.mean(a)) if len(a) else None
def load(p):
    b=Path(p).read_bytes();assert hashlib.sha256(b).hexdigest()==ARCH
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        ns=[k for k in z.namelist() if Path(k).name=='disease-check.json'];assert len(ns)==1
        r=json.loads(z.read(ns[0]))
    a=r['pairs']['disease_size'];assert len(a)==65 and len({x['site'] for x in a})==26
    return a
def build(a,daytol):
    by=group(a,lambda r:r['site']);out=[];q=C.Counter()
    for s,v in by.items():
        years=group(v,lambda r:int(r['date'][:4]))
        for y,z in sorted(years.items()):
            if y+1 not in years:continue
            # Nearest annual day, one pair per site-year, tie by calendar dates.
            c=[]
            for x in z:
                for b in years[y+1]:
                    d=abs(D.date.fromisoformat(x['date']).timetuple().tm_yday-D.date.fromisoformat(b['date']).timetuple().tm_yday)
                    if d<=daytol:c.append((d,x['date'],b['date'],x,b))
            if not c:q['no_season_match']+=1;continue
            dd,_,__,x,b=min(c,key=lambda z:z[:3])
            if any(r['latitude'] is None for r in (x,b)):q['missing_latitude']+=1;continue
            # Both zone summaries use same site/date and exact linked disease and density. No assertion identical individual/transect over years.
            row={'site':s,'region':x['region'],'start':x['date'],'end':b['date'],'day_difference':dd,'lat':x['latitude'],'year':y,'doy':D.date.fromisoformat(b['date']).timetuple().tm_yday}
            for i,r in enumerate((x,b)):
                for k in ('dlog_flower_density','dlog_vegetative_density','dcover','dseverity','dprevalence','dlog_leaf','dlog_sheath'):
                    row[k+str(i)]=r[k]
                for zone in ('U','L'):
                    for k in ('flower_density','vegetative_density','severity','prevalence'):
                        row[zone+k+str(i)]=r[zone][k]
            out.append(row)
    return out,dict(q)
def cv(rows,direction,alpha,adjust=False):
    # Same sample both models. Predict next upper-minus-lower contrast.
    # Controls from baseline only; sensitivity adds current vegetation contrast, not current disease/flower.
    a=rows;regions=sorted(set(r['region'] for r in a));sites=set(r['site'] for r in a)
    if len(a)<20 or len(sites)<12 or len(regions)<4:return {'status':'INSUFFICIENT','n':len(a),'sites':len(sites),'regions':len(regions)}
    outcome,predictor=('dlog_flower_density','dseverity') if direction=='disease_to_flower' else ('dseverity','dlog_flower_density')
    fs=[outcome+'0','dlog_vegetative_density0','dcover0','dlog_leaf0','dlog_sheath0','lat','doy','year']
    if adjust:fs+=['dlog_vegetative_density1','dcover1']
    X=np.array([[r[k] for k in fs+[predictor+'0']] for r in a]);y=np.array([r[outcome+'1'] for r in a]);pr=np.full((len(a),2),np.nan);folds={}
    for reg in regions:
        te=np.array([r['region']==reg for r in a]);tr=~te
        if tr.sum()<12:return {'status':'INSUFFICIENT_TRAIN','region':reg}
        ct=C.Counter(r['site'] for i,r in enumerate(a) if tr[i]);w=np.array([1/ct[r['site']] for i,r in enumerate(a) if tr[i]]);w*=len(w)/sum(w)
        for j,xx in enumerate((X[:,:-1],X)):
            sc=StandardScaler().fit(xx[tr],sample_weight=w);fit=Ridge(alpha=alpha).fit(sc.transform(xx[tr]),y[tr],sample_weight=w)
            pr[te,j]=fit.predict(sc.transform(xx[te]))
            if j==1:co=float(fit.coef_[-1]/sc.scale_[-1])
        folds[reg]={'n':int(te.sum()),'coefficient':co}
    err=(pr-y[:,None])**2
    def agg(ix):
        z=group(list(ix),lambda i:a[i]['site'])
        return np.mean([err[v].mean(0) for v in z.values()],axis=0)
    mse=agg(range(len(a)))
    for reg in regions:folds[reg]['mse']=agg([i for i,r in enumerate(a) if r['region']==reg]).tolist()
    return {'status':'DESCRIPTIVE','n':len(a),'sites':len(sites),'regions':len(regions),'baseline_features':fs,'mse':mse.tolist(),'skill':float(1-mse[1]/mse[0]) if mse[0]>0 else None,'folds':folds}
def corr(a,x,y):
    if len(a)<3:return None
    x=np.array([r[x] for r in a]);y=np.array([r[y] for r in a])
    return float(np.corrcoef(x,y)[0,1]) if np.std(x)>0 and np.std(y)>0 else None
def main():
    a=load(sys.argv[1]);out={}
    for t in (30,15,60):
        r,q=build(a,t)
        out[str(t)]={'n':len(r),'sites':len({x['site'] for x in r}),'regions':len({x['region'] for x in r}),'region_counts':dict(C.Counter(x['region'] for x in r)),'year_counts':dict(C.Counter(x['year'] for x in r)),'qc':q,'correlations':{x+'__'+y:corr(r,x,y) for x,y in [('dseverity0','dlog_flower_density1'),('dlog_flower_density0','dseverity1'),('dseverity0','dseverity1'),('dlog_flower_density0','dlog_flower_density1'),('dseverity0','dlog_flower_density0'),('dseverity1','dlog_flower_density1')]},'cv':{d+'|'+str(a)+'|'+str(b):cv(r,d,a,b) for d in ('disease_to_flower','flower_to_disease') for a in (3,1,10) for b in (False,True)},'rows':r}
    res={'source_archive':ARCH,'panels':out,'limits':['Same sampled tidal-zone site-date contrasts, not followed individuals. Annual pairs are nearest calendar day within fixed window, one per site-year, no outcome selection. Surveys may sample different transects/individuals across years. One-year lag may miss weeks-to-months stress induction; null result cannot refute mechanism.','Baseline target and previous vegetation/cover/morphology, latitude/date/year fixed. Model comparison held region; few regions/years; no p-value or causal direction, no cross-lag structural model. Current vegetation sensitivity may condition on consequences of disease.','Previous contemporaneous effect was opened; exploratory follow-up, no independent validation. Do not compare raw MSE between outcomes or treat predictive improvement as directional causal strength.']}
    Path(sys.argv[2]).write_text(json.dumps(res,indent=2,allow_nan=False)+'\n')
    print('LAG_JSON '+json.dumps({'source_archive':ARCH,'panels':{k:{j:x for j,x in v.items() if j!='rows'} for k,v in out.items()},'limits':res['limits']},allow_nan=False))
if __name__=='__main__':main()
