#!/usr/bin/env python3
"""Across-survey grazing-sign frequency and structure, same station and taxon.
Exploratory, response-open follow-up. No chronic-grazing assignment."""
import collections as C,datetime as D,hashlib,io,json,math,sys,zipfile
from pathlib import Path
import numpy as np
from scipy.optimize import linear_sum_assignment
ARC='c85175d323cecc371328e930a3c84cb4abe1c0f78a4b839aaea97bfdc43a0ed6'
def group(a,key):
    d=C.defaultdict(list)
    for r in a:d[key(r)].append(r)
    return d
def avg(a):return float(np.mean(a))
def load(p):
    b=Path(p).read_bytes();assert hashlib.sha256(b).hexdigest()==ARC
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        ns=[k for k in z.namelist() if Path(k).name=='sgn.json'];assert len(ns)==1
        r=json.loads(z.read(ns[0]))
    a=r['quadrat_ledger'];assert len(a)==7354
    return [r for r in a if all(r[k] is not None for k in ('height','grazing','repro'))]
def surveys(a,n):
    z=[]
    for k,v in sorted(group(a,lambda r:(r['site'],r['station'],r['stamp'],r['dominant'])).items()):
        if len(v)<n:continue
        d=D.date.fromisoformat(v[0]['date']);doy=(D.date(2000,d.month,d.day)-D.date(2000,1,1)).days
        z.append(dict(site=k[0],station=k[1],stamp=k[2],dominant=k[3],country=v[0]['country'],date=str(d),year=d.year,doy=doy,n=len(v),g=avg([x['grazing'] for x in v]),h=avg([x['height'] for x in v]),lh=avg([math.log(x['height']) for x in v]),r=avg([x['repro'] for x in v]),positive=sum(x['repro'] for x in v),cover=avg([x['cover'] for x in v])))
    return z
def matching(a,cover_limit,day_limit,lo=.25,hi=.75):
    z=[]
    for k,v in sorted(group(a,lambda r:(r['site'],r['station'],r['dominant'])).items()):
        low=[r for r in v if r['g']<=lo];high=[r for r in v if r['g']>=hi]
        if not low or not high:continue
        # Different survey dates and years; circular calendar distance, cover difference.
        # Maximum possible valid pairs, then minimize normalized date/cover distance.
        co=np.full((len(low),len(high)),np.inf)
        for i,x in enumerate(low):
            for j,y in enumerate(high):
                day=min(abs(x['doy']-y['doy']),366-abs(x['doy']-y['doy']))
                dc=abs(x['cover']-y['cover'])
                if x['year']!=y['year'] and day<=day_limit and (cover_limit is None or dc<=cover_limit):
                    co[i,j]=day/day_limit+(dc/cover_limit if cover_limit is not None else 0)
        penalty=(len(low)+len(high)+1)*3
        mat=np.c_[np.where(np.isfinite(co),co,2*penalty),np.full((len(low),len(low)),penalty)]
        ii,jj=linear_sum_assignment(mat)
        for i,j in zip(ii,jj):
            if j<len(high) and np.isfinite(co[i,j]):
                x,y=low[i],high[j]
                z.append({'site':k[0],'station':k[1],'dominant':k[2],'low':x,'high':y,'delta':{f:y[f]-x[f] for f in ('h','lh','r','g','cover')}})
    return z
def summary(a):
    if not a:return {'pairs':0,'sites':0}
    b=group(a,lambda r:r['site']);fs=['h','lh','r','g','cover']
    arr=np.array([[avg([x['delta'][f] for x in v]) for f in fs] for k,v in sorted(b.items())]);m=arr.mean(0)
    o={'pairs':len(a),'sites':len(b),'countries':sorted({r['low']['country'] for r in a}),'quadrats':sum(r['low']['n']+r['high']['n'] for r in a),'positive_quadrats':sum(r['low']['positive']+r['high']['positive'] for r in a),'positive_sites':len({r['site'] for r in a if r['low']['positive']+r['high']['positive']>0}),'delta':dict(zip(fs,m.tolist())),'height_ratio':math.exp(m[1]),'site_deltas':{k:dict(zip(fs,r.tolist())) for k,r in zip(sorted(b),arr)},'site_equal_means':{arm:{f:avg([avg([x[arm][f] for x in v]) for v in b.values()]) for f in ('h','r','g','cover')} for arm in ('low','high')},'height_sign_sites':{'positive':int((arr[:,1]>1e-12).sum()),'negative':int((arr[:,1]<-1e-12).sum()),'tie':int((np.abs(arr[:,1])<=1e-12).sum())}}
    if len(b)>=5:
        rng=np.random.default_rng(20261201);v=arr[rng.integers(len(b),size=(40000,len(b)))].mean(1);q=np.quantile(v,[.025,.975],axis=0).T;o['conditional_site_bootstrap95']=dict(zip(fs,q.tolist()));o['height_ratio_ci']=np.exp(q[1]).tolist()
    if len(b)>=2:
        v=(arr.sum(0)-arr)/(len(b)-1);o['leave_one_site_out_height_ratio_range']=np.exp([v[:,1].min(),v[:,1].max()]).tolist()
    return o
def main():
    a=load(sys.argv[1]);assert len(a)==6666
    panels={};ledger={}
    for label,b in [('all',a),('T_testudinum',[r for r in a if r['dominant']=='Thalassia testudinum']),('single_T_testudinum',[r for r in a if r['dominant']=='Thalassia testudinum' and r['single_taxon']])]:
        s=surveys(b,4);p={}
        for name,c,d,lo,hi in [('primary',15,45,.25,.75),('no_cover',None,45,.25,.75),('narrow_season',15,30,.25,.75),('extreme',15,45,0,1)]:
            z=matching(s,c,d,lo,hi);p[name]=summary(z);ledger[label+'|'+name]=z
        panels[label]={'surveys':len(s),'sites':len({r['site'] for r in s}),'low_surveys':sum(r['g']<=.25 for r in s),'high_surveys':sum(r['g']>=.75 for r in s),'positive_surveys':sum(r['positive']>0 for r in s),'comparisons':p}
    res={'source_archive':ARC,'panels':panels,'ledger':ledger,'limits':['Different years of the same station/dominant taxon, nearest seasonal calendar and cover, >=4 complete quadrats per survey; no individual tracking or manipulation. Signs measured at survey, not chronic intensity or specific herbivore identity.','Posthoc scale comparison after opening within-survey results, not independent replication or prespecified validation. Match without height or reproductive outcomes, fixed thresholds, equal site weights. Site bootstrap conditional on sampled sites, geographically clustered. Cover conditioning may remove part of effect, not causal mediation.','Grazing sign presence depends on detection and surviving tissue. Flower/fruit observation is rare, no seed set or pollination. All-zero panels are uninformative about relative reproductive effect.']}
    Path(sys.argv[2]).write_text(json.dumps(res,indent=2,allow_nan=False)+'\n');print('SGN_SCALE '+json.dumps({k:v for k,v in res.items() if k!='ledger'},allow_nan=False))
if __name__=='__main__':main()
