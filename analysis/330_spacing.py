"""Exploratory eelgrass spacing and sieve-size contrasts. ZEN 2014, BCO-DMO 712069."""
from pathlib import Path
import json,hashlib,urllib.request,math
import numpy as np
import pandas as pd
url='https://datadocs.bco-dmo.org/dataset/712069/file/1VVMOrXtMO4KM1/ZEN2_survey_sorted.csv'
p=Path('zen14.csv')
if not p.exists():p.write_bytes(urllib.request.urlopen(url,timeout=60).read())
assert hashlib.sha256(p.read_bytes()).hexdigest()=='c2af785e48aa76f88834e6c96ab69f49f85feb0918a89f9ec0585680cb170034'
z=pd.read_csv(p,encoding='latin1',na_values='nd').sort_values(['Site_Code','Subsite'])
assert z.groupby('Site_Code').size().eq(2).all() and z.Site.is_unique
D=z.Mean_Shoots_Zmarina_per_m2
W=z.Sheath_Width_cm*10
z['gap']=1000/np.sqrt(D)-W
assert z.gap.min()>0
# Capacity for hypothetical disks at a random point under Poisson centres.
z['free1']=np.exp(-np.pi*D*((W+1)/2000)**2)
z['free8']=np.exp(-np.pi*D*((W+8)/2000)**2)
z['relative']=z.free8/z.free1
def pair(v):return np.asarray(v).reshape(-1,2)
def delta(v):return np.diff(pair(v),axis=1).ravel()
lat,lon=np.radians([pair(z.Latitude),pair(z.Longitude)])
km=12742*np.arcsin(np.sqrt(np.sin(delta(lat)/2)**2+np.cos(lat).prod(1)*np.sin(delta(lon)/2)**2))
code=pair(z.Site_Code)[:,0]
ocean=pair(z.Ocean)[:,0]
proxies=dict(grid=delta(np.log2(z.gap)),pitch=delta(-.5*np.log2(D)),poisson=delta(np.log2(z.relative)))
mass=delta(np.log2(z.Above_Zmarina_g))
out=dict(source=url,summary={k:np.quantile(z[k],[0,.25,.5,.75,1]).tolist() for k in ['gap','free1','free8','relative']},panels={})
out['site_data']=json.loads(z[['Site','Site_Code','gap','free1','free8','relative','epifauna_med_size','epifauna_max_size','mesograzers_med_size','mesograzers_max_size']].to_json(orient='records'))
def fit(X,y):return np.linalg.lstsq(X,y,rcond=None)[0]
def model(y,x,m,folds):
    X=np.column_stack([m,x])
    pred=np.zeros((len(y),2))
    for group in np.unique(folds):
        t=folds!=group
        for j,A in enumerate([X[:,:-1],X]):
            pred[~t,j]=A[~t]@fit(A[t],y[t])
    err=np.abs(pred-y[:,None])
    rmse=np.sqrt((err**2).mean(0))
    ix=np.random.default_rng(330).integers(len(y),size=(9999,len(y)))
    A=X[ix]
    ok=np.linalg.matrix_rank(A)==X.shape[1]
    b=(np.linalg.pinv(A[ok])@y[ix[ok],None])[:,-1,0]
    return dict(beta=fit(X,y)[-1],ci=np.quantile(b,[.025,.975]).tolist(),rmse=rmse.tolist(),gain=100*(1-rmse[1]/rmse[0]),improved=int((err[:,1]<err[:,0]).sum()))
for key in ['epifauna_med_size','epifauna_max_size','mesograzers_med_size','mesograzers_max_size']:
    y=delta(np.log2(z[key]))
    v=np.isfinite(y)
    s=proxies['grid'][v]*y[v]
    n=int((s!=0).sum())
    k=int((s>0).sum())
    result=dict(n=int(v.sum()),larger=k,smaller=n-k,ties=int((s==0).sum()),sign_p=min(1,2*sum(math.comb(n,j) for j in range(min(k,n-k)+1))/2**n))
    for label,mask in [('all',v),('near',v&(km<=25)),('ocean',v)]:
        f=ocean[mask] if label=='ocean' else code[mask]
        result[label]={name:model(y[mask],x[mask],mass[mask],f) for name,x in proxies.items()}
        result[label]['n']=int(mask.sum())
    result['beyond_density']=model(y[v],proxies['grid'][v],np.c_[mass[v],proxies['pitch'][v]],code[v])
    result['beyond_count']=model(y[v],proxies['grid'][v],np.c_[mass[v],delta(np.log1p(z.Mean_Total_Abund))[v]],code[v])
    out['panels'][key]=result
    print(key,{i:result[i] for i in ['larger','smaller','ties','sign_p']},result['all']['grid'])
    print([round(float(result[label][x]['gain']),2) for label in ['all','near','ocean'] for x in proxies],result['beyond_density']['gain'],result['beyond_count']['gain'])
out['pitch_gap_r']=np.corrcoef(proxies['grid'],proxies['pitch'])[0,1]
print(out['summary'],out['pitch_gap_r'])
# Post-hoc check of direction versus size of contrast, without dropping ties.
for key,result in out['panels'].items():
    y=delta(np.log2(z[key]))
    v=np.isfinite(y)
    x=proxies['grid']
    def tally(a,b):
        return dict(n=len(a),larger=int((a*b>0).sum()),smaller=int((a*b<0).sum()),ties=int((a*b==0).sum()))
    mid=np.median(abs(x[v]))
    result['checks']={}
    for label,q in [('smaller_half',abs(x)<=mid),('larger_half',abs(x)>mid),('near',km<=25),('mass_within_factor_1.25',abs(mass)<=np.log2(1.25)),('Atlantic',ocean=='Atlantic'),('Pacific',ocean=='Pacific')]:
        result['checks'][label]=tally(x[v&q],y[v&q])
    result['checks']['density_only']=tally(proxies['pitch'][v],y[v])
    print(key,result['checks'])
out['pitch_sign_changes']=int((proxies['grid']*proxies['pitch']<0).sum())
print(out['pitch_sign_changes'])
Path('spacing330.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
