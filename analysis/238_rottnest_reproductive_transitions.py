#!/usr/bin/env python3
"""Actual same-study Posidonia reproductive transitions; no individual linkage assumed."""
import collections as C,csv,datetime as dt,hashlib,io,itertools,json,math,sys,zipfile
from pathlib import Path
import numpy as np
from scipy.stats import spearmanr
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler
ARC='92393580799508138b5f690dd81602948b4a0de29b144c2f63a7a4010163b172'
FILES={'Recruitment_14_18.csv':'0ca8b775da4778e84ea4b1dc66dc8acc92058ad2622cfd9e219ebccd51ee59b5','flower_Fruit_and_ratio_2013-2018.csv':'249076a1ae7a0118020d3142a8fb2962b2eceb783caca861312b7c858e7d159b','inflor_shoot_ReprodEffort_2013-2018.csv':'405e75b888bef02df40c8746dc8db1a0a2afb41c7f2d7a55c9347ae39ed2f8cd'}
SITES=['Catherine Pt','Crayfish Rock','Nancy Cove','Parker Pt','Stark Bay','Thomson Bay']
def rho(x,y):
    return float(spearmanr(x,y).statistic) if len(x)>2 and len(set(x))>1 and len(set(y))>1 else None
def load(path):
    b=Path(path).read_bytes();assert hashlib.sha256(b).hexdigest()==ARC
    z=zipfile.ZipFile(io.BytesIO(b))
    a={}
    for n,h in FILES.items():
        raw=z.read(next(x for x in z.namelist() if Path(x).name==n));assert hashlib.sha256(raw).hexdigest()==h
        a[n]=list(csv.DictReader(io.StringIO(raw.decode('utf-8-sig'))))
    assert list(map(len,a.values()))==[216,416,180]
    return a
def num(x): 
    v=float(x);assert math.isfinite(v) and v>=0
    return v
def groups(rows,key): 
    d=C.defaultdict(list)
    for r in rows:d[key(r)].append(r)
    return d
def summ(a):
    f=a['flower_Fruit_and_ratio_2013-2018.csv'];t=a['inflor_shoot_ReprodEffort_2013-2018.csv'];r=a['Recruitment_14_18.csv']
    audit=C.Counter();F=C.defaultdict(list);T=C.defaultdict(list);R=C.defaultdict(dict)
    seen=set()
    for x in f:
        k=x['location'],int(x['year']);key=k+(x['rep'],)
        assert k[0] in SITES and key not in seen;seen.add(key)
        try:
            y,z=num(x['Fruit m2']),num(x['Flowers m2'])
            assert y<=z
        except (ValueError,AssertionError):audit['fruit_invalid_or_missing']+=1;continue
        if z>0:
            try:
                if abs(float(x['fr/fl'])-y/z)>.015:audit['reported_ratio_disagreement']+=1
            except ValueError:audit['ratio_missing']+=1
        else:audit['zero_flower']+=1
        F[k].append((z,y))
    seen=set()
    for x in t:
        k=x['location'],int(x['year']);key=k+(x['Trans'],)
        assert k[0] in SITES and key not in seen;seen.add(key)
        try:i,s=num(x['Total inf m2']),num(x['shoot density m2'])
        except (ValueError,AssertionError):audit['transect_invalid']+=1;continue
        T[k].append((i,s))
    for x in r:
        k=x['Site'],dt.datetime.strptime(x['Date'],'%d/%m/%Y').date()
        b=x['Shoot# bins'];assert b not in R[k]
        R[k][b]=num(x['Frequency'])
    cells=[]
    for k in sorted(F):
        a=np.asarray(F[k]);t=np.asarray(T[k])
        if not len(t) or a[:,0].mean()==0:continue
        ff,fr=a.mean(axis=0);inf,sh=t.mean(axis=0)
        cells.append({'site':k[0],'year':k[1],'n_fruit':len(a),'n_transect':len(t),'flower':float(ff),'fruit':float(fr),'conversion':float(fr/ff),'inflorescence':float(inf),'shoots':float(sh)})
    bins=sorted({b for x in R.values() for b in x});assert all(set(x)==set(bins) for x in R.values()),bins
    recruit=[{'site':s,'date':d.isoformat(),'bins':x,'total':sum(x.values()),'single':x['1'],'small_le2':x['1']+x['2']} for (s,d),x in sorted(R.items())]
    return cells,recruit,dict(audit),bins
def fit(d,target,features,hold):
    # No pooling of observations as independent replicates. Matched-row leave-year/site-out ridge.
    y=np.log1p([r[target] for r in d]);keys=[r[hold] for r in d]
    p=np.full(len(d),np.nan)
    for k in sorted(set(keys)):
        tr=np.array([a!=k for a in keys]);te=~tr
        if features:
            X=np.array([[math.log1p(r[x]) for x in features] for r in d]);sc=StandardScaler().fit(X[tr]);mod=Ridge(alpha=1).fit(sc.transform(X[tr]),y[tr]);p[te]=mod.predict(sc.transform(X[te]))
        else:p[te]=y[tr].mean()
    return {'mse':float(np.mean((p-y)**2)),'n':len(d),'folds':len(set(keys)),'rho':rho(p.tolist(),y.tolist()),'pred':p.tolist()}
def main():
    cells,recruit,audit,bins=summ(load(sys.argv[1]))
    # Direct flower -> fruit: compare supply and conversion among adjacent years of same meadow.
    # Exact identity only positive endpoint cells: log(Fruit2/Fruit1)=log(Flower2/Flower1)+log(C2/C1).
    lookup={(r['site'],r['year']):r for r in cells};pairs=[]
    for x in cells:
        y=lookup.get((x['site'],x['year']+1))
        if not y or min(x['fruit'],y['fruit'])<=0:continue
        a=math.log(y['flower']/x['flower']);b=math.log(y['conversion']/x['conversion']);c=math.log(y['fruit']/x['fruit']);assert abs(a+b-c)<1e-9
        pairs.append({'site':x['site'],'year':x['year'],'dlog_flower':a,'dlog_conversion':b,'dlog_fruit':c,'opposite':a*b<0,'fruit_reversal':a*c<0})
    # Temporal within-meadow relation between flower and fruit supply; no binomial on derived density.
    per={}
    for s,rs in groups(cells,lambda x:x['site']).items():
        per[s]={'n':len(rs),'flower_range':[min(x['flower'] for x in rs),max(x['flower'] for x in rs)],'fruit_range':[min(x['fruit'] for x in rs),max(x['fruit'] for x in rs)],'conversion_range':[min(x['conversion'] for x in rs),max(x['conversion'] for x in rs)],'rho_flower_fruit':rho([x['flower'] for x in rs],[x['fruit'] for x in rs]),'rho_flower_conversion':rho([x['flower'] for x in rs],[x['conversion'] for x in rs])}
    # Recipient census in adjacent sparse vegetation: first March of following year, previous Nov census.
    # Single-shoot or <=2 shoot individuals are size classes, not verified new recruits.
    census={(x['site'],x['date']):x for x in recruit}
    lag=[]
    for x in cells:
        site=x['site'];year=x['year']
        before=[a for a in recruit if a['site']==site and a['date'].startswith(str(year)+'-11')]
        after=[a for a in recruit if a['site']==site and a['date'].startswith(str(year+1)+'-03')]
        if not before or not after:continue
        assert len(before)==len(after)==1
        b,a=before[0],after[0]
        lag.append({**x,'before_date':b['date'],'after_date':a['date'],'before_single':b['single'],'after_single':a['single'],'before_small':b['small_le2'],'after_small':a['small_le2'],'before_total':b['total'],'after_total':a['total'],'single_change':a['single']-b['single'],'small_change':a['small_le2']-b['small_le2']})
    models={}
    if len(lag)>=9:
        for target,prev in [('after_single','before_single'),('after_small','before_small')]:
            models[target]={}
            for hold in ('site','year'):
                models[target][hold]={name:fit(lag,target,features,hold) for name,features in [('mean',[]),('prior',[prev]),('flower',['flower']),('fruit',['fruit']),('prior_flower',[prev,'flower']),('prior_fruit',[prev,'fruit'])]}
    # Genetic cohort labels from prior study only for contextual same-site comparisons, no time-order claim.
    out={'source_archive':ARC,'source_files':FILES,'qc':audit,'site_years':len(cells),'site_year_table':cells,'site_summaries':per,'consecutive_pairs':pairs,'opposite_count':sum(x['opposite'] for x in pairs),'reversal_count':sum(x['fruit_reversal'] for x in pairs),'recruitment_bins':bins,'recruitment_censuses':recruit,'lagged_comparisons':lag,'models':models,'limits':['Same study, independent ecological table but not independent study replication. Site/year fruit and flower densities are derived from sampled inflorescences and scaled to m2. Ratios use sum fruit/sum flower; no independent ovule trial count, no binomial likelihood. Changes and product decomposition are accounting, no proof of pollen limitation or density dependence.','Single and <=2 shoot bins are standing censused size classes in adjacent habitat, not known recruitment cohort, survival, per-seed probability or individuals genotyped in previous study. No per-site raw predator observations in retrieved files.','March-next-year comparisons preselected by chronology. Three sites, four years at most; held-year and held-site prediction only descriptive, no significance or external validation. No claim of genetically mediated fitness.']}
    Path(sys.argv[2]).write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print('REPRO_JSON '+json.dumps(out,allow_nan=False))
if __name__=='__main__':main()
