"""Paired ZEN 2014 regional contrasts and separate 2015 post-trial associations."""
import json,hashlib,urllib.request
from pathlib import Path
import numpy as np,pandas as pd
def read(name,url,alg,digest):
    p=Path(name)
    if not p.exists():p.write_bytes(urllib.request.urlopen(url,timeout=60).read())
    assert hashlib.new(alg,p.read_bytes()).hexdigest()==digest
    return pd.read_csv(p,encoding='latin1',na_values='nd')
z=read('zen14.csv','https://datadocs.bco-dmo.org/dataset/712069/file/1VVMOrXtMO4KM1/ZEN2_survey_sorted.csv','sha256','c2af785e48aa76f88834e6c96ab69f49f85feb0918a89f9ec0585680cb170034').sort_values(['Site_Code','Subsite'])
assert z.groupby('Site_Code').size().eq(2).all()
def pair(x):return np.asarray(x).reshape(-1,2)
def diff(x):return np.diff(pair(x)).ravel()
lat,lon=np.radians([pair(z.Latitude),pair(z.Longitude)])
km=12742*np.arcsin(np.sqrt(np.sin(diff(lat)/2)**2+np.cos(lat).prod(1)*np.sin(diff(lon)/2)**2))
a=pd.DataFrame(dict(code=pair(z.Site_Code)[:,0],ocean=pair(z.Ocean)[:,0],km=km))
for k,v in dict(M=z.Above_Zmarina_g,L=z.Longest_Leaf_Length_cm,D=z.Mean_Shoots_Zmarina_per_m2,W=z.Sheath_Width_cm,P=z.Mean_Site_Std_Periphyton,C=z.Mean_Leaf_PercC/z.Mean_Leaf_PercN,A=1+z.Mean_Std_Total_Abund_Mesograzers,E=1+z.Mean_Std_Total_Abund,T=1+z.Mean_Total_Abund_Mesograzers).items():
    a[k]=diff(np.log2(v))
a['R']=diff(z.Mean_Mesograzer_Richness)
a['F']=diff(z.Mean_Epifaunal_Richness)
a['S']=a.L+a.W+a.D
a["H"]=diff(np.log2(1+z.Mean_Total_Abund))
a["N"]=a.F-a.R
a["Z"]=a.S-a.M
a["B"]=diff(z.Site_Epifaunal_Richness)
a["Q"]=diff(z.Mean_Leaf_PercN)
a["U"]=diff(z.Temperature_C)
allpairs=a.copy()
a=a.dropna(subset=['P','C']).reset_index(drop=True)
def cv(X,y,groups):
    pred=np.zeros(len(y))
    for g in np.unique(groups):
        t=groups!=g
        pred[~t]=X[~t]@np.linalg.lstsq(X[t],y[t],rcond=None)[0]
    return pred
def check(b,k,base,extra,group='code'):
    X=b[list(base+extra)].values
    y=b[k].values
    ids=b[group].values
    errors=np.array([cv(x,y,ids)-y for x in [X[:,:len(base)],X]])
    rmse=np.sqrt(np.mean(errors**2,axis=1))
    return dict(n=len(y),beta=np.linalg.lstsq(X,y,rcond=None)[0].tolist(),rmse=rmse.tolist(),gain=100*(1-rmse[1]/rmse[0]),better=int((abs(errors[1])<abs(errors[0])).sum()))
out={'paired':a.to_dict('records')}
for name,b in [('all',a),('near',a[a.km<=25]),('noCR',a[a.code!='CR']),('ocean',a)]:
    panel={}
    for k in 'AERFTPC':
        tests=['M+S','M+LDW'] if k in 'PC' else ['M+S','M+PC','MS+P','MS+C','MS+PC','MLDW+PC','MPC+S']
        panel[k]={t:check(b,k,*t.split('+'),group='ocean' if name=='ocean' else 'code') for t in tests}
    out[name]=panel
    print(name,len(b))
    for k in ('AERFTPC' if name=='all' else 'AR'):
        print(k,{t:round(float(v['gain']),1) for t,v in panel[k].items()})
# Equal weights for nominal tether positions, collapse repeated loss outcomes.
d=read('zen.csv','https://datadocs.bco-dmo.org/dataset/724015/file/l880lRkF2gvLEO/crustacean_survival.csv','md5','8f101fb9b4f1da944827e3edc7df5e06')
keys=['Site','Patch_location','Shoot_reduction']
g=d.groupby(keys+['Tether_no'])
assert g.Epiphyte_biomass.nunique().max()==g.Crust_biomass.nunique().max()==1
u=g.agg(epi=('Epiphyte_biomass','first'),crust=('Crust_biomass','first'),loss=('Status','mean'),initial=('Starting_shoot_dens','median')).reset_index()
def summarize(x):
    x=np.array(x)
    boot=np.random.default_rng(332).choice(x,(19999,len(x))).mean(axis=1)
    return dict(n=len(x),mean=x.mean(),ci=np.quantile(boot,[.025,.975]).tolist(),pos=int((x>1e-9).sum()),neg=int((x< -1e-9).sum()))
def experiment(v,controls):
    v=v.dropna(subset=['epi']+controls).copy()
    v['initial']=np.log(v.initial)
    for col in ['epi']+controls:
        v[col]=v.groupby('Site')[col].transform(lambda s:(s-s.mean())/s.std() if s.std()>0 else 0.)
    v.loss*=100
    cols=['loss','epi']+controls
    v[cols]=v[cols]-v.groupby(keys)[cols].transform('mean')
    slopes={site:np.linalg.lstsq(t[cols[1:]].values,t.loss,rcond=None)[0][0] for site,t in v.groupby('Site')}
    return dict(positions=len(v),slopes=slopes,summary=summarize(list(slopes.values())))
out['experiment']=dict(raw=experiment(u,[]),adjusted=experiment(u,['initial','crust']),variable=experiment(u[~u.Site.isin(['CR','FR','NC'])],['initial','crust']))
print(out['experiment']['raw']['summary'],out['experiment']['adjusted']['summary'])
# Exploratory follow-up. Length x sheath width x density per dry mass.
out['surface']={}
for name,v in [('all25',allpairs),('near25',allpairs[allpairs.km<=25]),('pure',allpairs[pair(z.Above_OtherSeagrass_g).max(1)==0]),('temp',allpairs.dropna(subset=['U'])),('noCR',allpairs[allpairs.code!='CR'])]:
    panel={}
    for k in 'FRNB':
        tests=['M+S','+Z','+MS','MH+S','ME+S','H+Z','+H']+(['MU+S'] if name=='temp' else [])
        panel[k]={t:check(v,k,*t.split('+')) for t in tests}
        panel[k]['ocean']=check(v,k,'','Z','ocean')
        x=v.Z.values
        y=v[k].values
        ix=np.random.default_rng(332).integers(len(x),size=(19999,len(x)))
        boot=(x[ix]*y[ix]).sum(1)/(x[ix]**2).sum(1)
        panel[k]['slope']=dict(ci=np.quantile(boot,[.025,.975]).tolist(),same=int((x*y>0).sum()),opposite=int((x*y<0).sum()))
    out['surface'][name]=panel
    print(name,len(v),[(k,round(float(t['gain']),1)) for k,t in panel['F'].items() if 'gain' in t])
for k in 'FRNB':
    o=out['surface']['all25'][k]
    print(k,o['+Z'],o['slope'],o['MH+S']['gain'])
out['delete']={c:check(allpairs[allpairs.code!=c],'F','','Z')['gain'] for c in allpairs.code}
out['all_pairs']=json.loads(allpairs.to_json(orient='records'))
print(min(out['delete'].values()),max(out['delete'].values()))
Path('resources332.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
