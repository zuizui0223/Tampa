#!/usr/bin/env python3
"""Direct field sowing history, common-calendar and age comparisons, lagged mound association.
Not individual seed survival or randomized animal exposure."""
import collections as C,csv,datetime as D,hashlib,io,json,math,sys,zipfile
from pathlib import Path
import numpy as np
from sklearn.linear_model import Ridge
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler
ARCH='4ff0d1586e28209dd0ed351216788ba12686894aa8445196ab785e8dfa13a61d'
RAW='d0fa13bb1c1f6d686b3e9053ae1c7667747630c2a5605f90a4b06b71e79be10c'
MONTHS=['February','March','April'];COLORS=['Dark','Grey','Light']
def sha(b):return hashlib.sha256(b).hexdigest()
def groups(a,k):
    d=C.defaultdict(list)
    for r in a:d[k(r)].append(r)
    return d
def mean(a):return float(np.mean(a)) if len(a) else None
def ndate(s):return D.date.fromisoformat(s)
def load(path):
    b=Path(path).read_bytes();assert sha(b)==ARCH
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        raw=z.read(next(k for k in z.namelist() if Path(k).name=='field.tsv'))
    assert sha(raw)==RAW
    s=raw.decode('utf-8-sig');rr=list(csv.reader(io.StringIO(s.split('*/',1)[1].strip('\r\n')),delimiter='\t'))
    assert len(rr)==435 and all(len(x)==18 for x in rr)
    assert rr[0][6:11]==['Sample label (Plot ID)','Month (sowing time)','Treat (Seed coat colour)','Z. marina [#] (seedling count [#/100])','Z. marina [#/m**2] (seedling density)']
    qc=C.Counter();comments=C.Counter();rows=[];keys=set()
    for x in rr[1:]:
        p=x[6];s=ndate(x[1]);d=ndate(x[2]);age=(d-s).days
        assert (p,d) not in keys and x[7] in MONTHS and x[8] in COLORS;keys.add((p,d))
        if int(x[14])!=age:qc['reported_age_mismatch']+=1
        n=float(x[9]);assert n.is_integer() and 0<=n<=100
        if abs(float(x[10])-4*n)>1e-6:qc['density_mismatch']+=1
        w=None
        if x[12].strip():
            w=float(x[12]);assert w.is_integer() and w>=0
            if x[13].strip() and abs(float(x[13])-4*w)>1e-6:qc['mound_density_mismatch']+=1
        if x[17].strip():comments[x[17]]+=1
        rows.append({'plot':p,'sow':str(s),'date':str(d),'age':age,'month':x[7],'colour':x[8],'seedlings':int(n),'mounds':w,'comment':x[17]})
    g=groups(rows,lambda x:x['plot']);assert len(g)==62
    for p,v in g.items():
        assert len(v)==7 and len({(x['sow'],x['month'],x['colour']) for x in v})==1
    return rows,g,dict(qc),dict(comments)
def histories(g):
    # Same calendar dates in every plot, no date interpolation.
    dates=sorted(set.intersection(*[{r['date'] for r in a} for a in g.values()]))
    assert len(dates)>=2
    h=[]
    for p,a in sorted(g.items()):
        a=sorted(a,key=lambda r:r['date']);v={r['date']:r['seedlings'] for r in a};z=[v[d] for d in dates]
        h.append({'plot':p,'month':a[0]['month'],'colour':a[0]['colour'],'ages':[r['age'] for r in a],'sow':a[0]['sow'],'common_counts':z,'first':z[0],'last':z[-1],'peak':max(z),'mean_common':mean(z),'max_minus_final':max(z)-z[-1],'ever_positive':max(z)>0,'final_positive':z[-1]>0,'decreases':sum(y<x for x,y in zip(z[:-1],z[1:])),'comment_flag':any('next to' in r['comment'].lower() or 'came from' in r['comment'].lower() or 'moved' in r['comment'].lower() for r in a)})
    return dates,h
def describe(h):
    def s(v):
        n=len(v);return {'n':n,**{k:mean([r[k] for r in v]) for k in ('first','last','peak','mean_common','max_minus_final','ever_positive','final_positive','decreases')},'mean_counts':np.mean([r['common_counts'] for r in v],axis=0).tolist() if n else []}
    return {m:{c:s([r for r in h if r['month']==m and r['colour']==c]) for c in COLORS} for m in MONTHS}
def contrasts(h,seed=20261130):
    # Grey is source-published high-performing class, other classes reported separately.
    # Independent plots within sowing cohort conditional bootstrap, no treatment randomization inferred.
    rng=np.random.default_rng(seed);out={}
    for c in COLORS:
        a={m:[r for r in h if r['month']==m and r['colour']==c] for m in MONTHS}
        for m in MONTHS[1:]:
            x,y=a[m],a['February']
            if min(len(x),len(y))<3:continue
            xx=rng.integers(len(x),size=(20000,len(x)));yy=rng.integers(len(y),size=(20000,len(y)))
            z={}
            for k in ('first','last','peak','mean_common','max_minus_final'):
                u=np.array([r[k] for r in x],float);v=np.array([r[k] for r in y],float)
                d=u[xx].mean(axis=1)-v[yy].mean(axis=1)
                z[k]={'diff':float(u.mean()-v.mean()),'conditional_ci95':np.quantile(d,[.025,.975]).tolist()}
            out[c+'|'+m+'-February']={'n':[len(x),len(y)],'metrics':z}
    return out
def same_age(g):
    # Actual nonzero-age observation times (not sowing date); choose common cohort ages
    # within 7 days of fixed targets 30/60/90 using nearest date, equal plot means.
    out={}
    for age in (30,60,90):
        rr=[]
        for p,v in g.items():
            z=[r for r in v if r['age']>0 and abs(r['age']-age)<=7]
            if not z:continue
            rr.append(min(z,key=lambda r:(abs(r['age']-age),r['date'])))
        out[str(age)]={m:{c:{'n':len(a),'observed_age_range':[min(r['age'] for r in a),max(r['age'] for r in a)] if a else None,'mean':mean([r['seedlings'] for r in a])} for c in COLORS for a in [[r for r in rr if r['month']==m and r['colour']==c]]} for m in MONTHS}
    return out
def lag(g):
    a=[]
    for p,v in g.items():
        v=sorted(v,key=lambda x:x['date']);ever=False
        for i,(r,s) in enumerate(zip(v[:-1],v[1:])):
            ever=ever or r['seedlings']>0
            if r['mounds'] is None:continue
            phase='present' if r['seedlings']>0 else 'previously_observed' if ever else 'never_observed'
            a.append({'plot':p,'month':r['month'],'colour':r['colour'],'date':r['date'],'next_date':s['date'],'prior':r['seedlings'],'next':s['seedlings'],'mounds':r['mounds'],'phase':phase,'days':(ndate(s['date'])-ndate(r['date'])).days})
    return a
def cv(a):
    # Same support, predict next observed stock, not survival. Hold entire plot out.
    if len(a)<40 or len({r['plot'] for r in a})<20:return {'status':'INSUFFICIENT','n':len(a),'plots':len({r['plot'] for r in a})}
    labels=[sorted(set(r[k] for r in a)) for k in ('month','colour','date','next_date')]
    X=np.array([[math.log1p(r['prior']),r['days']/30,*[float(r[k]==x) for k,lab in zip(('month','colour','date','next_date'),labels) for x in lab],math.log1p(r['mounds'])] for r in a])
    y=np.log1p([r['next'] for r in a]);p=np.full((len(a),2),np.nan);coef=[]
    for tr,te in GroupKFold(n_splits=5).split(X,y,groups=[r['plot'] for r in a]):
        for i,xx in enumerate((X[:,:-1],X)):
            sc=StandardScaler().fit(xx[tr]);mod=Ridge(alpha=3).fit(sc.transform(xx[tr]),y[tr]);p[te,i]=np.maximum(0,mod.predict(sc.transform(xx[te])))
            if i==1:coef.append(float(mod.coef_[-1]/sc.scale_[-1]))
    assert np.isfinite(p).all()
    pp=groups([{'plot':r['plot'],'err':(p[i]-y[i])**2} for i,r in enumerate(a)],lambda x:x['plot'])
    mse=np.mean([np.mean([r['err'] for r in z],axis=0) for z in pp.values()],axis=0)
    return {'status':'DESCRIPTIVE','n':len(a),'plots':len(pp),'mse':mse.tolist(),'skill':float(1-mse[1]/mse[0]) if mse[0]>0 else None,'mound_coefs_by_fold':coef}
def main():
    rows,g,qc,comments=load(sys.argv[1]);dates,h=histories(g);a=lag(g);clean=[r for r in h if not r['comment_flag']]
    out={'archive':ARCH,'raw_sha':RAW,'records':len(rows),'plots':len(g),'qc':qc,'comments':comments,'common_dates':dates,'group_summary':describe(h),'contrasts':contrasts(h),'comment_flagged_plots':len(h)-len(clean),'strict_contrasts':contrasts(clean),'age_landmarks':same_age(g),'lagged_mound_rows':len(a),'lagged_phase_counts':dict(C.Counter(r['phase'] for r in a)),'mounds_cv':{k:cv(v) for k,v in [('all',a),('never_observed',[r for r in a if r['phase']=='never_observed']),('present',[r for r in a if r['phase']=='present'])]},'histories':h,'limits':['One field experiment, 62 plots with 100 seeds each, different sowing times and seed coat colours; no verified randomization of sowing dates or mounds, no independent site or year replication. Storage duration and calendar season confounded. All counts are observed stocks, not individually marked germination or survival; negative increments can reflect loss, growth, detection or movement.','Common calendar dates for all plots; peak and final counts and their difference are retrospective stock summaries. Age comparison uses actual dates within 7 days only and different calendar seasons; no interpolation. Conditional plot bootstrap is descriptive and not a test of site-level generality.','Mounds are recorded activity traces, not worm counts or predator abundance. Lagged held-plot prediction uses prior counts, sow month, coat colour and dates; no imputation of missing mounds, no causal effect or germination-to-seedling survival. Other plot and date dependence remains.','Source already reports sowing-time, colour and no detected lugworm association. New addition is common-calendar peak/final differences, age support, lagged stage-specific mound prediction. Do not claim replicated proof of timing adaptation.']}
    Path(sys.argv[2]).write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print('KIEL_RESULT '+json.dumps({k:v for k,v in out.items() if k!='histories'},allow_nan=False))
if __name__=='__main__':main()
