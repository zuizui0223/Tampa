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
u['W']=np.log2(u[k].map(mass.iloc[:,1]).replace(0,np.nan))

# Strict coverage for macroalgae and duplicate checks
bad=set(full.loc[full['Macroalgae.WetMass.g'].isna(),k])|set(q.loc[q.quadrat_unique_code.duplicated(False),k])
u['B']=(u.M>0).astype(float)
u['Z']=u.X*u.M
u['L2']=u.L**2
u['M2']=u.M**2
u['asinh']=np.arcsinh(u.AA/u.Q)/np.log(2)
u['Qlog']=np.log2(u.Q)
u['Lc']=u.L-u.groupby('block').L.transform('mean')
u['Mc']=u.M-u.groupby('block').M.transform('mean')
u['contextL']=u.M*(u.L-u.Lc)
u['contextM']=u.L*(u.M-u.Mc)
regions=sorted(u.Region.unique())
from scipy.stats import t
assert hashlib.sha256(Path('results/marine341.csv').read_bytes()).hexdigest()=='5aa230e158b92897a505ad4dc80d8561bdc808b92ac0272f7af897586288bf2d'
e=pd.read_csv('results/marine341.csv',index_col='site')
assert set(e.index)==set(u.site) and len(e)==32
e['r']=e.index.str[:2]
for v in ['wave','flow','wave90','flow90','fetch']:
    z=e[v]-e.groupby('r')[v].transform('mean')
    e[v]=z/z.std()
e['combined']=(e.wave+e.flow)/(e.wave+e.flow).std()
e['combined_km']=e[['wave_km','flow_km']].max(axis=1)
# Cluster the composite by connected sets sharing either marine cell.
e['combined_cell']=e.index
for _ in range(len(e)):
    for cell in ['wave_cell','flow_cell']:
        e['combined_cell']=e.groupby(cell).combined_cell.transform('min')
u=u.join(e,on='site')
u['LM']=u.L*u.M
u['local']=u.Lc*u.Mc
def run(v,out='logA',mode='main',joint=False):
    w='flow' if v=='wave' else 'wave'
    df=u.dropna(subset=['M',out]).copy()
    if mode=='near':df=df[df[v+'_km']<=5]
    if mode=='strict':df=df[~df[k].isin(bad)]
    if v=='fetch':df=df[df.snap_km<=.5]
    df=df[df.groupby('block').site.transform('size')>=2].copy()
    prod='local' if mode=='local' else 'LM'
    cols=['L','X','M',prod]
    if mode=='curve':cols+=['M2','L2','Z']
    base=df[cols]-df.groupby('block')[cols].transform('mean')
    y=(df[out]-df.groupby('block')[out].transform('mean')).values
    R=pd.get_dummies(df.Region,dtype=float).values
    A=np.column_stack([base.values*rr[:,None] for rr in R.T]+[base.iloc[:,:4].values*df[[z]].values for z in ([w,v] if joint else [v])])
    def fit(ix):
        mat=A[ix]
        res=np.linalg.lstsq(mat,y[ix],rcond=None)[0]
        assert np.linalg.norm(mat[:,-1]-mat[:,:-1]@np.linalg.lstsq(mat[:,:-1],mat[:,-1],rcond=None)[0])>1e-6
        return float(res[-1])
    b=fit(slice(None))
    groups=df['site' if v=='fetch' else v.rstrip('90')+'_cell']
    jk=np.array([fit((groups!=i).values) for i in groups.unique()])
    n=len(jk)
    se=jk.std()*np.sqrt(n-1)
    h=t.ppf(.975,n-1)*se
    loo={r:fit((df.Region!=r).values) for r in sorted(df.Region.unique())}
    print(v,out,mode,joint,len(df),n,np.round([b,b-h,b+h,*loo.values()],4))
    return dict(beta=b,CI=[b-h,b+h],p=float(2*t.sf(abs(b/se),n-1)),n=len(df),sites=df.site.nunique(),clusters=n,omit=loo)
res={}
for v in ['wave','flow']:
    res[v]=run(v)
    res[v+'90']=run(v+'90')
    res[v+'_joint']=run(v,joint=True)
    for mode in ['near','local','strict','curve']:
        res[v+'_'+mode]=run(v,mode=mode)
    for out in ['asinh','present']:
        res[v+'_'+out]=run(v,out)
res['combined']=run('combined')
res['combined_near']=run('combined',mode='near')
res['fetch']=run('fetch')
Path('exposure341.json').write_text(json.dumps(res,allow_nan=False,indent=2)+'\n')
