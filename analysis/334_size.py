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

density=z.Mean_Shoots_Zmarina_per_m2
a['G']=diff(np.log2(1000/np.sqrt(density)-10*z.Sheath_Width_cm))
a['I']=-a.D/2
a['J']=a.L-a.W
for group in ('epifauna','mesograzers'):
    for k in ['med','max']:
        a[group+k]=diff(np.log2(z[group+'_'+k+'_size']))
    a[group+'tail']=a[group+'max']-a[group+'med']
def fit(b,key,terms='MSG',boot=True):
    b=b.dropna(subset=[key]+list(terms))
    X=b[list(terms)].to_numpy()
    y=b[key].to_numpy()
    n=len(y)
    def lm(x,y):
        return np.linalg.lstsq(x,y,rcond=None)[0]
    def loo(x):
        return np.array([x[i]@lm(np.delete(x,i,0),np.delete(y,i)) for i in range(n)])
    pred=loo(X)
    rmse=lambda p:np.mean((y-p)**2)**.5
    o=dict(n=n,beta=lm(X,y).tolist(),rmse=rmse(pred),gain={k:(100*(1-rmse(pred)/den) if (den:=rmse(loo(np.delete(X,i,1))))>0 else None) for i,k in enumerate(terms)})
    if boot:
        ix=np.random.default_rng(334).integers(n,size=(9999,n))
        betas=(np.einsum('ijk,ik->ij',np.linalg.pinv(X[ix]),y[ix]))
        o['ci']=np.percentile(betas,[2.5,97.5],axis=0).T.tolist()
        o['delete_range']=np.percentile([lm(np.delete(X,i,0),np.delete(y,i)).tolist() for i in range(n)],[0,100],axis=0).tolist()
    return o
def panel(keys):
    out={}
    for k in keys:
        o=out[k]={t:fit(a,k,t) for t in ['MSG','MSI','MSGH','MSGJ','SG']}
        o['near']=fit(a[a.km<=25],k,'MSG',False)
        r=o['MSG']
        print(k,r['n'],np.round(r['beta'],3),np.round(r['ci'][1:],3).flatten(),np.round(list(r['gain'].values())[1:],2))
    return out
out=panel([g+k for g in ('epifauna','mesograzers') for k in ('med','max','tail')])
# Conservative bounds if medians and maxima summarize the same known-size individuals.
def bounds(threshold):
    med=z.epifauna_med_size
    mx=z.epifauna_max_size
    lo=pair(np.where(med>=threshold,.5,0))
    hi=pair(np.where(mx<threshold,0,np.where(med<threshold,.5,1)))
    keep=np.isfinite(pair(med)).all(1)&np.isfinite(pair(mx)).all(1)
    lower=(lo[:,1]-hi[:,0])[keep]
    upper=(hi[:,1]-lo[:,0])[keep]
    P=np.linalg.pinv(a.loc[keep,list('MSG')].to_numpy())
    return dict(lower=np.minimum(P*lower,P*upper).sum(1).tolist(),upper=np.maximum(P*lower,P*upper).sum(1).tolist())
out['bounds']={str(t):bounds(t) for t in (1.4,2,2.8,4)}
print(out['bounds']['2'])
a['top']=diff((z.epifauna_max_size>=8).astype(float).where(z.epifauna_max_size.notna()))
out['top']=fit(a,'top','MSGH')
out['discordant']=int((a.top.abs()==1).sum())
print(out['discordant'],out['top']['beta'],out['top']['ci'])
out['pairs']=json.loads(a[['code','km','M','S','G','H','epifaunamed','epifaunamax','top']].to_json(orient='records'))
Path('size334.json').write_text(json.dumps(out,allow_nan=False)+'\n')
# Optional direct analysis. Supply the Dryad archive or its plot table as argv[1].
def counts(df):
    df=df.copy()
    df.columns=[s.strip().replace(' ','_') for s in df.columns]
    sizes=['0.5','0.71','1','1.4','2','2.8','4','5.6','8']
    cols=['Sieve.'+x for x in sizes]
    df['Site']=df.Site.str.strip()
    data=df[cols].apply(pd.to_numeric,errors='raise')
    assert data.min().min()>=0 and not data.isna().any().any(), 'Inspect missing or negative sieve entries'
    totals=data.groupby(df.Site).sum().reindex(z.Site)
    assert not set(df.Site)-set(z.Site), 'Review unmatched sites before pooling'
    assert df['Unique.ID'].notna().all()
    plots=df.groupby('Site')['Unique.ID'].nunique().reindex(z.Site)
    result={'plots':plots.dropna().astype(int).to_dict(),'sites_missing':z.Site[~z.Site.isin(df.Site)].tolist()}
    for split in ['2','1.4','2.8','4']:
        i=sizes.index(split)
        small=totals.iloc[:,:i].sum(axis=1,min_count=1)
        large=totals.iloc[:,i:].sum(axis=1,min_count=1)
        b=a.copy()
        b['small']=diff(np.log2((small+.5)/plots))
        b['large']=diff(np.log2((large+.5)/plots))
        b['ratio']=b.large-b.small
        b['fraction']=diff(large/(large+small))
        b['ratio1']=diff(np.log2((large+1)/(small+1)))
        b=b.dropna(subset=['fraction'])
        assert len(b)>=12
        result[split]={k:fit(b,k) for k in ['ratio','small','large','fraction','ratio1']}
        result[split]['pitch']=fit(b,'ratio','MSI')
        result[split]['sites']=b.code.tolist()
        result[split]['totals']=[float(small.sum()),float(large.sum())]
        assert np.allclose(np.subtract(result[split]['large']['beta'],result[split]['small']['beta']),result[split]['ratio']['beta'])
    return result
if __name__=='__main__':
    import sys,zipfile
    if len(sys.argv)>1:
        p=Path(sys.argv[1])
        if p.suffix.lower()=='.zip':
            assert hashlib.sha256(p.read_bytes()).hexdigest()=='1ec1ef491c1c980a13973d336dc9d7f72daf28a41ad171513fedd811a97f4d82'
            with zipfile.ZipFile(p) as f:
                member,=[m for m in f.namelist() if Path(m).name=='plot_data.csv']
                df=pd.read_csv(f.open(member),encoding='latin1',low_memory=False)
        else:
            df=pd.read_csv(p,encoding='latin1',low_memory=False)
        result=counts(df)
        Path('direct334.json').write_text(json.dumps(result,allow_nan=False)+'\n')
