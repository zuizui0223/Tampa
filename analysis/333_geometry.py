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
# Conditional on S, D trades shoot number against dimensions, J trades length against width.
a['J']=a.L-a.W
for key,col in [('X','Shoots_Zmarina_per_m2'),('Y','Longest_Leaf_Length_cm'),('V','Sheath_Width_cm')]:
    mu=z['Mean_'+col if key=='X' else col]
    a[key]=diff(np.log2(z['SD_'+col]/mu))
a['K']=(a.X+a.Y+a.V)/3
assert len(a)==25 and a.code.is_unique
tests='M+S MS+D MS+J MS+DJ MS+K MS+XYV MS+DJXYV MDJ+S MXYV+S MDJXYV+S MH+S MHS+DJ MHS+XYV MHDJXYV+S'.split()
out={'pairs':json.loads(a.to_json(orient='records'))}
for name,b in [('region',a),('near',a[a.km<=25]),('ocean',a),('pure',a[pair(z.Above_OtherSeagrass_g).max(1)==0])]:
    group='ocean' if name=='ocean' else 'code'
    out[name]={k:{t:check(b,k,*t.split('+'),group) for t in tests} for k in 'FRB'}
    print(name,[(t,round(float(r['gain']),2)) for t,r in out[name]['F'].items()])
for k in 'RB':
    print(k,[(t,round(float(r['gain']),2)) for t,r in out['region'][k].items()])
# Partial ridge. Project extra terms off baseline inside each training set,
# scale residual columns by training RMS, tune penalty by inner region CV.
def path(b,base,extra):
    x=b[list(base)].to_numpy()
    w=b[list(extra)].to_numpy()
    y=b.F.to_numpy()
    preds=[]
    for i in range(len(b)):
        tr=np.arange(len(b))!=i
        residual=w-x@np.linalg.lstsq(x[tr],w[tr],rcond=None)[0]
        residual/=np.sqrt((residual[tr]**2).mean(0))
        p=x@np.linalg.lstsq(x[tr],y[tr],rcond=None)[0]
        u,s,v=np.linalg.svd(residual[tr],full_matrices=False)
        weights=(residual[i]@v.T)*(u.T@(y-p)[tr])
        preds.append([p[i]]+[p[i]+weights@(s/(s*s+lam*tr.sum())) for lam in (10,3,1,.3,.1,.03,0)])
    return np.array(preds)-y[:,None]
def nested(b,t):
    args=t.split('+')
    e=path(b,*args)
    pick=[int(np.argmin((path(b.drop(index=i),*args)**2).mean(0))) for i in b.index]
    err=e[np.arange(len(b)),pick]
    rmse=np.sqrt(np.mean(err**2))
    assert np.isclose(np.sqrt(np.mean(e[:,-1]**2)),check(b,'F',*args)['rmse'][1])
    return dict(gain=100*(1-rmse/np.sqrt((e[:,0]**2).mean())),picks=pick,rmse=rmse)
out['nested']={}
out['delete']={}
for t in 'M+S MS+DJ MS+XYV MS+DJXYV MH+S MHS+DJ MHS+XYV'.split():
    r=out['nested'][t]=nested(a,t)
    d=out['delete'][t]={c:check(a[a.code!=c],'F',*t.split('+'))['gain'] for c in a.code}
    print(t,round(float(r['gain']),3),r['picks'].count(0),round(float(min(d.values())),2),round(float(max(d.values())),2),sum(x>0 for x in d.values()))
Path('geometry333.json').write_text(json.dumps(out,allow_nan=False)+'\n')
