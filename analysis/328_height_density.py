"""Scale dependence of eelgrass architecture and paired bait-loss prediction."""
from pathlib import Path
import hashlib,json,urllib.request
import pandas as pd
import numpy as np
p=Path('zen14.csv')
url='https://datadocs.bco-dmo.org/dataset/712069/file/1VVMOrXtMO4KM1/ZEN2_survey_sorted.csv'
if not p.exists():p.write_bytes(urllib.request.urlopen(url,timeout=60).read())
assert hashlib.sha256(p.read_bytes()).hexdigest()=='c2af785e48aa76f88834e6c96ab69f49f85feb0918a89f9ec0585680cb170034'
z=pd.read_csv(p,encoding='latin1',na_values='nd').sort_values(['Site_Code','Subsite'])
g=z.groupby('Site_Code')
assert g.size().eq(2).all() and g.Ocean.nunique().eq(1).all() and z.Site.is_unique
def paired(k):
    return z[k].to_numpy().reshape(-1,2)
L=paired('Longest_Leaf_Length_cm')
D=paired('Mean_Shoots_Zmarina_per_m2')
assert (L>0).all() and (D>0).all()
x,y=np.log(L),np.log(D)
date=pd.to_datetime(z.Date_Collected)
gap=np.abs(np.diff(date.to_numpy().reshape(-1,2),axis=1).ravel()/np.timedelta64(1,'D'))
ocean=paired('Ocean')[:,0]
def slopes(a,b):
    X=a.mean(-1)
    Y=b.mean(-1)
    X=X-X.mean(-1,keepdims=True)
    Y=Y-Y.mean(-1,keepdims=True)
    dx=a[...,1]-a[...,0]
    dy=b[...,1]-b[...,0]
    across=(X*Y).sum(-1)/np.where((X*X).sum(-1)>1e-20,(X*X).sum(-1),np.nan)
    within=(dx*dy).sum(-1)/(dx*dx).sum(-1)
    return np.stack([across,within,within-across],axis=-1)
def summary(a,b):
    n=len(a)
    ix=np.random.default_rng(328).integers(n,size=(19999,n))
    boot=slopes(a[ix],b[ix])
    loo=np.array([slopes(np.delete(a,i,0),np.delete(b,i,0)) for i in range(n)])
    return dict(n=n,slopes=slopes(a,b).tolist(),ci=np.quantile(boot,[.025,.975],axis=0).tolist(),
                loo=[loo.min(0).tolist(),loo.max(0).tolist()],
                opposite=int((np.diff(a,axis=1)*np.diff(b,axis=1)<0).sum()),
                rho=pd.Series(a.mean(1)).rank().corr(pd.Series(b.mean(1)).rank()))
out={'source':url,'zen':{},'bitemap':{}}
for label,mask in [('all',gap>=0),('within14',gap<=14),('Atlantic',ocean=='Atlantic'),('Pacific',ocean=='Pacific'),('without_WA',paired('Site_Code')[:,0]!='WA')]:
    out['zen'][label]=summary(x[mask],y[mask])
out['zen_pairs']=z[['Site_Code','Site','Ocean','Date_Collected','Longest_Leaf_Length_cm','Mean_Shoots_Zmarina_per_m2']].to_dict('records')
# BiteMap: equal regional means on identical rows. Compare nested OLS fits.
a=pd.DataFrame(json.loads(Path('results/context326.json').read_text())['rows'])
a['abs_lat']=a.lat_G.abs()
a['nation']=a.region.str.split(' (',regex=False).str[0]
def fit(X,Y):
    return np.linalg.lstsq(X,Y,rcond=None)[0]
def panel(data,adjust,endpoint='late'):
    v=data.dropna(subset=['height']+adjust)
    b=v.groupby('region')[['height',endpoint]+adjust].mean()
    n=len(b)
    group=v.groupby('region').nation.first().values
    X=np.column_stack([np.ones(n),b[adjust],b.height])
    Y=b[endpoint].values
    def cv(mask,groups):
        A=X[mask];y=Y[mask];gr=groups[mask]
        pred=np.zeros((len(y),2))
        for h in np.unique(gr):
            t=gr!=h
            for k,M in enumerate([A[:,:-1],A]):
                pred[~t,k]=M[~t]@fit(M[t],y[t])
        rmse=np.sqrt(((pred-y[:,None])**2).mean(0))
        gain=100*(1-rmse[1]/rmse[0])
        return dict(rmse=rmse.tolist(),gain=gain,better=int((abs(pred[:,1]-y)<abs(pred[:,0]-y)).sum()))
    idx=np.arange(n)
    delete=np.array([cv(idx!=i,idx)['gain'] for i in idx])
    rng=np.random.default_rng(328)
    sel=rng.integers(n,size=(19999,n))
    m=X[sel]
    valid=np.linalg.matrix_rank(m)==X.shape[1]
    coef=(np.linalg.pinv(m[valid])@Y[sel[valid],None])[...,-1,0]
    return dict(regions=n,days=len(v),controls=adjust,height_slope=fit(X,Y)[-1],ci=np.quantile(coef,[.025,.975]).tolist(),valid_boot=int(valid.sum()),
      rho_HD=b.height.rank().corr(b.density.rank()),regional=cv(idx,idx),national=cv(idx,group),delete=[delete.min(),delete.max()])
for name,subset,controls in [('density',a,['density']),('cover',a,['density','cover']),('latitude',a,['density','abs_lat']),('temperature',a,['density','temperature']),('full',a[(a.n_G==a.r_G)&(a.n_U==a.r_U)],['density'])]:
    out['bitemap'][name]=panel(subset,controls)
out['bitemap']['early']=panel(a,['density'],'early')
# Exploratory follow-up on spatial support and basin heterogeneity.
lat,lon=map(np.radians,[paired('Latitude'),paired('Longitude')])
dist=12742*np.arcsin(np.sqrt(np.sin(np.diff(lat)/2)**2+np.cos(lat).prod(1)[:,None]*np.sin(np.diff(lon)/2)**2)).ravel()
out['km']=dict(zip(paired('Site_Code')[:,0],dist.tolist()))
for name,mask in [('near25',dist<=25),('near50',dist<=50),('near25_time14',(dist<=25)&(gap<=14)),('Pacific_noWA',(ocean=='Pacific')&(paired('Site_Code')[:,0]!='WA'))]:
    out['zen'][name]=summary(x[mask],y[mask])
    print(name,out['zen'][name])
def contrast(mask):
    rng=np.random.default_rng(328)
    vec=[]
    for side in ['Pacific','Atlantic']:
        idx=np.where((ocean==side)&mask)[0]
        m=rng.choice(idx,(19999,len(idx)))
        vec.append(slopes(x[m],y[m]))
    return np.nanquantile(vec[0]-vec[1],[.025,.975],axis=0).tolist()
out['ocean_diff_ci']=contrast(dist>=0)
out['ocean_diff_near50_ci']=contrast(dist<=50)
v=a.dropna(subset=['height','density']).groupby('region')[['height','density','late']].mean()
out['unadjusted_matched']=np.polyfit(v.height,v.late,1)[0]
out['ocean_adjusted_across']=fit(np.column_stack([np.ones(len(x)),ocean=='Pacific',x.mean(1)]),y.mean(1))[-1]
print(out['ocean_diff_ci'],out['ocean_diff_near50_ci'],out['unadjusted_matched'],out['ocean_adjusted_across'],np.median(dist),dist.max())
Path('height328.json').write_text(json.dumps(out,allow_nan=False,indent=2)+'\n')
