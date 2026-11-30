#!/usr/bin/env python3
"""Independent leaf-production calendar and storm-bracketed stock changes.
No inferred flowering or sexual recruitment. Fixed gates, held-year seasonal validation."""
import collections as C, datetime as D, csv, hashlib, importlib.util, io, json, math, sys, zipfile
from pathlib import Path
import numpy as np
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler
p=Path(__file__).with_name('248_caricomp_storm_recovery.py')
spec=importlib.util.spec_from_file_location('m248',p);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
ARCH='2da2d81a3895f7f1441b5313f2f21fd3579d92a0931fbd6d481359b7db7cb970'
O=Path('storm_phenology');O.mkdir(exist_ok=True)
def key(x):return (x['site'],x['station'],float(x['lat']),float(x['lon']))
def year(x):return int(x[:4])
def mean(v):return float(np.mean(v)) if len(v) else None
def quant(v):return list(map(float,np.quantile(v,[.25,.5,.75]))) if len(v) else None
def calendar(s):
    d=D.date.fromisoformat(s);return (d-D.date(d.year,1,1)).days/(D.date(d.year+1,1,1)-D.date(d.year,1,1)).days
def feat(dates):
    a=2*np.pi*np.array([calendar(x) for x in dates]);return np.stack([np.sin(a),np.cos(a)],axis=1)
def load(path):
    b=Path(path).read_bytes();assert m.sha(b)==ARCH
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        def get(n):
            a=[k for k in z.namelist() if Path(k).name==n];assert len(a)==1
            return z.read(a[0])
        j=json.loads(get('result.json'));t=list(csv.DictReader(io.StringIO(get('selected_tracks.csv').decode())))
    assert j['pairs_n']==411 and len(j['visits'])==515 and len(t)==14654
    assert j['storm_source']['sha256']=='5a99522789ec4c8581477cbe2bfdb4f231b27a0c9209c96c828cedee321b84fd'
    return j,t
def productivity(raw,tracks):
    rr=m.parse(raw);assert len(rr)==3600 and rr[0][11].startswith('Development dur') and rr[0][13].startswith('T.  testudinum new')
    qc=C.Counter();by=C.defaultdict(list)
    for x in rr[1:]:
        try:
            d=D.date.fromisoformat(x[8]);la=float(x[9]);lo=float(x[10]);dur=float(x[11]);new=float(x[13]);old=float(x[14])
            assert -90<=la<=90 and -180<=lo<=180 and 0<dur<=60 and min(new,old)>=0 and math.isfinite(new+old)
        except (ValueError,AssertionError):qc['invalid']+=1;continue
        by[(x[3],x[5],la,lo,d.isoformat(),x[7])].append((dur,new,old))
    vs=C.defaultdict(list)
    for k,v in by.items():
        if len(set(v))!=1:qc['conflicting_quadrat_key']+=len(v);continue
        qc['identical_duplicate_quadrat']+=len(v)-1
        vs[k[:-1]].append(v[0])
    td=np.array([int(x['date_ordinal']) for x in tracks]);lat=np.array([float(x['lat']) for x in tracks]);lon=np.array([float(x['lon']) for x in tracks])
    near={}
    rows=[]
    for (s,st,la,lo,d),a in sorted(vs.items()):
        if len(a)<2:qc['too_few_quadrats']+=1;continue
        k=(s,st,la,lo)
        if k not in near:near[k]=td[m.dist(la,lo,lat,lon)<=200]
        v=near[k];t=m.day(d)
        # Leaf marking interval might include storm; clean calibration is conservative.
        # 1992-2012 tracks only, require full 90d prior and 30d following inside source period.
        clean=t-90>=D.date(1992,1,1).toordinal() and t+30<=D.date(2012,12,31).toordinal() and not np.any((v>=t-90)&(v<=t+30))
        daily=mean([n/l for l,n,b in a])
        rows.append({'site':s,'station':st,'lat':la,'lon':lo,'date':d,'n':len(a),'max_duration':max(x[0] for x in a),'daily_growth':daily,'log_growth':math.log1p(daily),'standing':mean([x[2] for x in a]),'clean':bool(clean)})
    return rows,dict(qc),near
def model(rows,exclude_years):
    tr=[r for r in rows if r['clean'] and year(r['date']) not in exclude_years]
    yrs=sorted(set(year(r['date']) for r in tr));months=set(int(r['date'][5:7]) for r in tr)
    quarters={int(r['date'][5:7])//3 if False else (int(r['date'][5:7])-1)//3 for r in tr}
    if len(tr)<8 or len(yrs)<3 or len(months)<4 or len(quarters)<3:return None
    # Equal training-year weight; fixed ridge, no target tuning.
    count=C.Counter(year(r['date']) for r in tr);w=np.array([1/count[year(r['date'])] for r in tr]);w*=len(w)/w.sum()
    y=np.array([r['log_growth'] for r in tr]);X=feat([r['date'] for r in tr])
    fit=Ridge(alpha=1).fit(X,y,sample_weight=w)
    return fit,float(np.average(y,weights=w)),len(tr),len(yrs)
def predict(mod,dates):
    return np.maximum(0,mod[0].predict(feat(dates)))
def skill(rows,fields):
    if not rows:return None
    by=m.groups(rows,lambda r:r['site'])
    def avg(k):return mean([mean([r[k] for r in v]) for v in by.values()])
    return {'n':len(rows),'sites':len(by),'mse':{k:avg(k) for k in fields}}
def validate(rows):
    out=[]
    for k,v in m.groups(rows,key).items():
        for y in sorted({year(r['date']) for r in v}):
            mod=model(v,{y})
            if mod is None:continue
            a=[r for r in v if r['clean'] and year(r['date'])==y]
            if not a:continue
            pred=predict(mod,[r['date'] for r in a]);z=np.array([r['log_growth'] for r in a])
            # equal station-year, then site; do not count quadrats as separate years
            out.append({'site':k[0],'station':k[1],'year':y,'visits':len(a),'mean_model':float(np.mean((z-mod[1])**2)),'seasonal_model':float(np.mean((z-pred)**2))})
    v=skill(out,['mean_model','seasonal_model'])
    if v and v['mse']['mean_model']>0:v['relative_skill']=1-v['mse']['seasonal_model']/v['mse']['mean_model']
    return v,out
def interval_dates(a,b):
    assert a<=b and b-a<=550
    return [D.date.fromordinal(i).isoformat() for i in range(a,b+1)]
def event_rows(j,rows):
    by=m.groups(rows,key);out=[];qc=C.Counter()
    for p in j['pair_ledger']:
        if not p['acute']:continue
        a,b=p['pre'],p['post']
        if a['ag']<=0 or a['bg']<=0:qc['baseline_zero']+=1;continue
        k=key(a);z=by.get(k,[]);d=p['storms100'][0]['day']
        # Exclude all calendar years in the observation bracket, not just closest storm date.
        mod=model(z,set(range(year(a['date']),year(b['date'])+1)))
        if mod is None:qc['no_independent_calendar']+=1;continue
        dte=D.date.fromordinal(d).isoformat()
        postdays=interval_dates(d,m.day(b['date']))
        annual=interval_dates(D.date(2001,1,1).toordinal(),D.date(2001,12,31).toordinal())
        norm=mean(np.expm1(predict(mod,annual)))
        if norm<=1e-10:qc['zero_calendar']+=1;continue
        pred=mean(np.expm1(predict(mod,postdays)))
        peak=annual[int(np.argmax(predict(mod,annual)))]
        e={'site':a['site'],'station':a['station'],'site_name':a['site_name'],'storm':p['storms100'][0]['id'],'storm_date':dte,'storm_year':year(dte),'pre':a['date'],'post':b['date'],'pre_ag':a['ag'],'pre_bg':a['bg'],'post_ag':b['ag'],'pre_to_storm':d-m.day(a['date']),'storm_to_post':m.day(b['date'])-d,'latitude':a['lat'],'train_visits':mod[2],'train_years':mod[3],'annual_growth':norm,'post_expected_growth':pred,'relative_opportunity':pred/norm,'calendar_peak_month':int(peak[5:7]),'log_ag_change':math.log1p(b['ag'])-math.log1p(a['ag'])}
        # Actual poststorm productivity measurements only when they do not span the storm.
        zz=[r for r in z if 0<=m.day(r['date'])-m.day(b['date'])<=7 and m.day(r['date'])-r['max_duration']>d]
        if zz:
            r=min(zz,key=lambda x:x['date']);exp=float(predict(mod,[r['date']])[0]);e['actual_growth_date']=r['date'];e['actual_growth_log_residual']=r['log_growth']-exp
        out.append(e)
    return out,dict(qc)
def fit_cv(rows,hold):
    # Explicit guard for inference, identical sample for both fixed models.
    keys=sorted({r[hold] for r in rows})
    if len(rows)<20 or len({r['site'] for r in rows})<5 or len(keys)<5:return {'status':'INSUFFICIENT','n':len(rows),'sites':len({r['site'] for r in rows}),'folds':len(keys)}
    X=np.array([[math.log1p(r['pre_ag']),math.log1p(r['pre_bg']),r['pre_to_storm']/180,r['storm_to_post']/180,r['latitude'],math.log1p(r['annual_growth']),r['relative_opportunity']] for r in rows])
    y=np.log1p([r['post_ag'] for r in rows]);k=np.array([str(r[hold]) for r in rows]);p=np.empty((len(rows),2))
    for v in keys:
        te=k==str(v);tr=~te
        if tr.sum()<10:return {'status':'INSUFFICIENT_TRAIN','fold':str(v)}
        for j,xx in enumerate((X[:,:-1],X)):
            sc=StandardScaler().fit(xx[tr]);f=Ridge(alpha=3).fit(sc.transform(xx[tr]),y[tr]);p[te,j]=f.predict(sc.transform(xx[te]))
    e=[dict(site=r['site'],base=float((p[i,0]-y[i])**2),calendar=float((p[i,1]-y[i])**2)) for i,r in enumerate(rows)]
    z=skill(e,['base','calendar']);z['relative_skill']=1-z['mse']['calendar']/z['mse']['base'] if z['mse']['base'] else None;z['status']='DESCRIPTIVE_HELD_GROUP';return z
def main():
    raw=m.load(sys.argv[1]);j,t=load(sys.argv[2]);r,q,_=productivity(raw['caricomp_productivity.tsv'],t);val,ledger=validate(r);events,eq=event_rows(j,r)
    actual=[x for x in events if 'actual_growth_log_residual' in x]
    # Report coverage and observed direct endpoints before interpreting.
    out={'source_archive':ARCH,'productivity_sha':m.HASH['caricomp_productivity.tsv'],'growth_visits':len(r),'growth_sites':len({x['site'] for x in r}),'clean_growth_visits':sum(x['clean'] for x in r),'qc':q,'calendar_validation':val,'calendar_validation_ledger':ledger,'storm_eligible':len(events),'storm_sites':len({x['site'] for x in events}),'storm_events':len({x['storm'] for x in events}),'event_qc':eq,'event_opportunity_quartiles':quant([x['relative_opportunity'] for x in events]),'event_rows':events,'cv':{k:fit_cv(events,k) for k in ('site','storm_year')},'matched_actual_growth_n':len(actual),'actual_growth_residual_q':quant([x['actual_growth_log_residual'] for x in actual]),'limits':['Leaf marking-derived new dry biomass per area per day is a vegetative productivity proxy; not flowering/germination/sexual recruitment. Standing crop and new production measured on separate quadrats from destructive biomass.','Local clean reference excludes recorded storm proximity 200km from 90 days before to 30 days after visit, not all disturbances. Train on other years; no target-year leakage. Held-year reference performance is needed before interpreting the fitted seasonal curve.','Exact coordinate and station linkage; >=2 quadrats, no missing fill; require >=8 reference visits, >=3 years, >=4 months and >=3 quarters. Ridge and gates chosen in continuation after earlier outcomes opened. No causal comparison.','Storm date closest reported center in prior bracket, no measured damage. Relative opportunity is climatological expected leaf productivity during observed storm-to-post interval divided by annual mean. Actual weather after event not used; no causal protection or timing effect.','Held-site/year scores are descriptive with few sites and storms; no independent study replication. No animal data.']}
    (O/'result.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print('PHENOLOGY_JSON '+json.dumps({k:v for k,v in out.items() if k!='calendar_validation_ledger'},allow_nan=False))
if __name__=='__main__':main()
