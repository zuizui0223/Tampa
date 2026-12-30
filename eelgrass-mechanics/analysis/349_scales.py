import pandas as pd,numpy as np,hashlib,urllib.request,json
from pathlib import Path
def get(repo,name,h):
    p=Path(name)
    if not p.exists():p.write_bytes(urllib.request.urlopen('https://raw.githubusercontent.com/'+repo+'/'+name,timeout=90).read())
    assert hashlib.sha256(p.read_bytes()).hexdigest()==h
    return pd.read_csv(p,encoding='latin1')
repo='lillian-aoki/EelgrassEpifaunaDisease/3bed8c8ac81ed2ab6a13e1ddab45b3c5c682f517/data/input'
d=get(repo,'EGWD_transect_data_v20230307_big_epi_with_BB_transect.csv','e3ede66706123fb51e27900dd1b8b255b6839b30c3cd54568e6f8ca6b9793e30')
b=get(repo,'combined_transect_survey_metrics.csv','ee8bd7c9612bd13a9d6ea230a7fb458a62691fdf209254764d5925d0084f2c91')
b['transect_unique_code']=b.Region+'.'+b.SiteCode+'.'+b.TidalHeight+b.Transect.astype(str)+'.'+b.Year.astype(str)
a=d.merge(b,on='transect_unique_code',validate='1:1')
assert (a.Region==a.region).all() and (a.year==a.Year).all()
a['site']=a.Region+'.'+a.SiteCode
a['S']=np.log2(a.BladeAreaMean*a.DensityShootsMean.where(a.DensityShootsMean>0))
a['I']=-.5*np.log2(a.DensityShootsMean.where(a.DensityShootsMean>0))
gap=1000/np.sqrt(a.DensityShootsMean.where(a.DensityShootsMean>0))-a.LongestBladeWidthMean
a['G']=np.log2(gap.where(gap>0))
a['P']=np.log2(a.LongestBladeLengthMean*a.LongestBladeWidthMean*a.DensityShootsMean.where(a.DensityShootsMean>0))
q=get('kskoehler10/Epifauna-group/feaa0d661a244987dc9a890685e6508856e17a7b','20230824_allepifauna_wide_macrophyte.csv','a7ba4e7f12bde168da74a81e61e3ac2fa5c970dfb33178aacffd395b29861264')
k='transect_unique_code'
full=q.copy()
full=full.drop_duplicates('quadrat_unique_code').copy()
full['AA']=full.filter(regex='^Aoroides ').sum(axis=1)
full['CC']=full.filter(regex='^Caprella ').sum(axis=1)
full['Q']=1
u=a.merge(full.groupby(k)[['AA','CC','Q']].sum(),on=k,validate='1:1')
u['block']=u.site_unique_code+u.TidalHeight
u=u[(u.LongestBladeWidthMean<=20)&u.G.notna()&u.S.notna()].copy()
u['delta']=np.log2((u.AA+.5)/(u.CC+.5))
u['logA']=np.log2((u.AA+.5)/u.Q)
u['present']=(u.AA>0).astype(float)
u['X']=np.log2(u.DensityShootsMean)
u['L']=np.log2(u.BladeAreaMean)
u['logC']=np.log2((u.CC+.5)/u.Q)
mass=full.groupby(k)[['Macroalgae.WetMass.g','Seagrass.WetMass.g']].mean()
u['M']=np.log2(1+u[k].map(mass.iloc[:,0]))
u['asinh']=np.arcsinh(u.AA/u.Q)/np.log(2)
from scipy.stats import t
bad=set(full.loc[full['Macroalgae.WetMass.g'].isna(),k])|set(q.loc[q.quadrat_unique_code.duplicated(False),k])
f=full[full[k].isin(u[k])].copy()
assert len(f)==982 and len(u)==498 and u.AA.sum()==3531
# Best & Stachowicz (2013), doi:10.1371/journal.pone.0057550, CC BY.
# S1 F and A read approximately, tube from Figs 3,5B. Last field is
# separate evidence about materials, not inferred from Ulva intake.
from itertools import product,combinations
traits={
'Ampithoe lacertosa':[13.0,1,17,'kelp_substrate'],
'Ampithoe valida':[2.6,1,9,'plant_material'],
'Caprella californica':[0,0,4,'no_tube'],
'Ischyrocerus anguipes':[0,1,1,'unknown'],
'Ericthonius brasiliensis':[0,1,2,'unknown'],
'Grandidierella japonica':[0,1,1,'mud_proxy'],
'Aoroides columbiae':[0.5,1,1.5,'unknown'],
'Allorchestes angusta':[1.5,0,1,'no_tube'],
'Pontogeneia rostrata':[0,0,1,'no_tube'],
'Caprella mutica':[0.15,0,3.5,'no_tube'],
'Protohyale frequens':[0.7,0,4,'no_tube']}
T=pd.DataFrame.from_dict(traits,orient='index',columns=['rate','tube','mass','material'])
T['food']=(T.rate>0).astype(int)
T['continuous']=np.log2(1+T.rate)
T['size']=np.log2(T.mass)
T['plant']=(T.material.isin(['plant_material','kelp_substrate'])).astype(int)
sp=list(T.index)
assert not f[sp].isna().any().any()
audit=f.groupby('region')[sp].sum().astype(int)
keep=list(audit.columns[audit.sum()>=20])
assert len(keep)==9
z=f[~f[k].isin(bad)].dropna(subset=['Seagrass.WetMass.g','Macroalgae.WetMass.g']).copy()
z=z[z.groupby(k)[k].transform('size')==2].copy()
z['site']=z[k].map(u.set_index(k).site)
z['block']=z[k]
z['M']=np.log2(1+z['Macroalgae.WetMass.g'])
z['L']=np.log2(1+z['Seagrass.WetMass.g'])
assert len(z)==962
u['effort']=np.log2(u.Q)
for s in sp:u[s]=u[k].map(f.groupby(k)[s].sum())
# Best & Stachowicz 2013, S1 panels D-K. Rounded graphical readings.
from itertools import permutations
from scipy.stats import spearmanr
assert keep==sp[:9]
cols=['eel','det','epi','Cwinter','Csummer','Nwinter','Nsummer']
readings=[
[1.2,3.9,9.6,-11.0,-12.8,12.7,8.8],
[2.1,1.7,1.7,-12.0,-14.7,12.8,11.7],
[0,0,1.2,-8.7,-12.7,11.0,7.5],
[0,0,.5,-11.2,-14.4,11.0,9.7],
[0,0,0,-12.7,-12.3,9.8,8.8],
[0,1,2.4,-11.0,-8.8,12.7,11.4],
[0,0,.8,-11.4,-13.9,11.2,9.7],
[.5,1,2,-12.6,-13.3,13.4,12.2],
[0,0,1,-7.8,-11.1,12.2,9.8]]
T=T.loc[keep].copy()
T[cols]=readings
foods=['rate','eel','det','epi']
def enrich(t,rank=False):
    t=t.copy()
    a=t[foods].rank() if rank else np.log1p(t[foods])
    a=(a-a.mean())/a.std()
    t[['U','E','D','P']]=a
    t['other']=a.iloc[:,1:].mean(axis=1)
    t['general']=a.mean(axis=1)
    t['specific']=t.U-t.other
    t['breadth']=(t[foods]>0).sum(axis=1)
    t['Cmean']=(t.Csummer+t.Cwinter)/2
    t['Nmean']=(t.Nsummer+t.Nwinter)/2
    return t
T=enrich(T)
# S1 A-C, approximate means in keep order. Larger heat score = less loss.
from math import comb
T['dry_mg']=[17,9,4,1,1.8,1,1.4,3.5,1]
T['eggs']=[39,13,40,12,23,24,24,18,14]
T['loss_h']=[0,0,0,69,53,0,58,7,73]
T['mass_log']=np.log2(T.dry_mg)
T['eggs_log']=np.log2(T.eggs)
T['heat']=-T.loss_h
z['tide']=z[k].map(u.set_index(k).TidalHeight)
levels=['quadrat','transect','meadow','region']
names=['mass','eggs','heat','diet','tube']
def matrices(data,sp,mode):
    s=data.copy()
    y=np.log2(s[sp]+.5)
    if mode=='presence':y=(s[sp]>0).astype(float)
    if mode!='unscaled':y=y/y.std().replace(0,1)
    s[sp]=y
    base=['year','tide']
    layers=[]
    for unit,parent in [(k,k),(k,'site'),('site','region'),('region',None)]:
        if len(layers):
            ix=base+['region','site',k][:4-len(layers)]
            s=s.groupby(ix,as_index=False)[sp].mean()
        group=base+([parent] if parent else [])
        r=s[sp]-s.groupby(group)[sp].transform('mean')
        r=r.sub(r.mean(axis=1),axis=0)
        b=r.values.T@r.values
        layers.append(b/np.trace(b))
    return np.array(layers)
def operators(sp,penalty,food):
    blocks=[['mass_log'],['eggs_log'],['heat'],food,['tube']]
    kernels=[]
    for a in blocks:
        h=T.loc[sp,a]
        x=((h-h.mean())/h.std().replace(0,1)).values
        kernels.append(x@x.T/len(a))
    n=len(sp)
    I=np.eye(n)
    H=np.ones((n,n))/n
    score=[]
    cv=[]
    for mask in range(32):
        K=sum([kernels[i] for i in range(5) if mask>>i&1],np.zeros_like(I))
        R=I-H-K@np.linalg.inv(K+penalty*I)
        score.append(I-R.T@R)
        L=R/np.diag(R)[:,None]
        cv.append(L.T@L)
    shap=np.stack([sum((score[m|1<<i]-score[m])/(5*comb(4,m.bit_count())) for m in range(32) if not m>>i&1) for i in range(5)])
    assert np.allclose(shap.sum(0),score[-1]-H)
    return np.array([score[-1],*shap,cv[0],cv[-1]])
def evaluate(data=z,sp=keep,mode='main',penalty=8,food=['U','E','D','P'],exact=False):
    B=matrices(data,sp,mode)
    A=operators(sp,penalty,food)
    def calc(a,b):return a.reshape(len(a),-1)@b.reshape(len(b),-1).T
    v=calc(B,A)
    assert np.allclose(v[:,0],v[:,1:6].sum(1))
    out=dict(full=v[:,0].tolist(),share=v[:,1:6].tolist(),cv_skill=(1-v[:,7]/v[:,6]).tolist())
    if exact:
        ids=np.array(list(permutations(range(len(sp)))),dtype=np.int16)
        null=np.empty((len(ids),4,6))
        for j in range(0,len(ids),8000):
            p=ids[j:j+8000]
            null[j:j+len(p)]=(B[:,p[:,:,None],p[:,None,:]].reshape(4,len(p),-1)@A[:6].reshape(6,-1).T).transpose(1,0,2)
        observed=v[:,:6]
        p=(null>=observed-1e-10).mean(0)
        spread=np.ptp(null[:,:,1:],axis=1)
        q=np.ptp(observed[:,1:],axis=0)
        dif=null[:,:,1:]-null[:,:,1:].mean(1,keepdims=True)
        observed_dif=v[:,1:6]-v[:,1:6].mean(0)
        out['global_switch_p']=float((np.sum(dif*dif,axis=(1,2))>=np.sum(observed_dif**2)-1e-10).mean())
        out.update(n=len(ids),null_mean=null.mean(0).tolist(),p=p.tolist(),
                   switch_p=(spread>=q-1e-10).mean(0).tolist(),
                   switch_max_p=(spread.max(1)[:,None]>=q-1e-10).mean(0).tolist(),
                   max_cell_p=(null[:,:,1:].max((1,2))[:,None,None]>=observed[:,1:]-1e-10).mean(0).tolist())
    return out
res={'main':evaluate(exact=True),'presence':evaluate(mode='presence'),'unscaled':evaluate(mode='unscaled'),
     'common_years':evaluate(z[z.year!=2020]),'ulva':evaluate(food=['U']),'low':evaluate(penalty=2),'high':evaluate(penalty=32)}
res['drop_region']={}
for r in sorted(z.region.unique()):
    data=z[z.region!=r]
    res['drop_region'][r]=evaluate(data,[s for s in keep if data[s].sum()>0])
res['drop_species']={s:evaluate(sp=[x for x in keep if x!=s]) for s in keep}
res['drop_genus']={g:evaluate(sp=[s for s in keep if s.split()[0]!=g]) for g in sorted(set(s.split()[0] for s in keep))}
# Fix the species pool to taxa observed in at least four regions.
broad=list(T.index[(z.groupby('region')[keep].sum()>0).sum().values>=4])
res['broad']=evaluate(sp=broad)
# Separate community differences due to pooling years or depth strata.
res['by_year']={str(y):evaluate(z[z.year==y],[s for s in keep if z.loc[z.year==y,s].sum()>0]) for y in [2019,2021]}
res['by_tide']={h:evaluate(z[z.tide==h],[s for s in keep if z.loc[z.tide==h,s].sum()>0]) for h in ['L','U']}
coverage=z.groupby('region')[keep].sum().astype(int)
out=dict(broad=broad,levels=levels,traits=names,inputs=T[['dry_mg','eggs','loss_h',*foods,'tube']].to_dict('index'),coverage=coverage.to_dict('index'),results=res)
Path('scales349.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
for key,x in res['main'].items():print(key,np.round(x,4))
for key,r in res.items():
    if key.startswith(('drop','by_')):print(key,np.array([np.argmax(h['share'],axis=1) for h in r.values()]))
    else:print(key,np.argmax(r['share'],axis=1))
