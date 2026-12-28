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
groups={'scale':list(f.filter(regex='^(Polynoid|Harmothoe |Lepidonotus )')),
        'isopod':['Paranthura japonica','Paranthura elegans'],
        'shrimp':['Crangon franciscorum','Crangon nigricauda']}
groups['candidate']=groups['scale']+groups['isopod']+groups['shrimp']
groups['documented']=groups['shrimp']+['Paranthura japonica']
groups['without_isopod']=groups['scale']+groups['shrimp']
groups['without_scale']=groups['isopod']+groups['shrimp']
groups['extended']=groups['candidate']+['Zygonemertes','Zygonemertes sp.','Nemertean','fish','Pipefish','Fish larva','Cancer branneri','Cancer sp.','Carcinus maenas','Romaleon antennarium']
groups['background']=[c for c in f.columns[8:f.columns.get_loc('richness_sample_all')] if c not in groups['extended'] and not c.startswith('Aoroides ') and c!='EMPTY']
for name,cols in groups.items():
    assert not f[cols].isna().any().any()
    f[name]=f[cols].sum(axis=1)
    u[name]=u[k].map(f.groupby(k)[name].sum())
# Field screen transcribed from Aoki et al., Ecology, Appendix S1 Table S1.
f['small']=f.amphipod_abundance_all-f.amphipod_abundance_large
f['large']=f.amphipod_abundance_large
f['asmall']=f.ampithoid_abundance_all-f.ampithoid_abundance_large
f['alarge']=f.ampithoid_abundance_large
f['otherS']=f.small-f.asmall
f['otherL']=f.large-f.alarge
assert (f.loc[f.region=='BB','small']==0).all()
assert (f.filter(regex='^Ampithoe ').sum(axis=1)==f.ampithoid_abundance_all).all()
f['lo']=(f.AA-f.otherL).clip(lower=0)
f['hi']=np.minimum(f.AA,f.otherS)
assert (f.lo<=f.hi).all() and (f[['otherS','otherL','asmall','alarge']]>=0).all().all()
for c in ['small','large','asmall','alarge','otherS','otherL','lo','hi']:
    u[c]=u[k].map(f.groupby(k)[c].sum())
u['fine']=u.Region.isin(['AK','OR'])|((u.Region=='SD')&(u.year!=2021))|((u.Region=='BC')&(u.year==2019))
u=u[u.Region!='BB'].copy()
audit=u.groupby(['Region','fine'])[['Q','small','large','AA','lo','hi']].sum().astype(int)
audit.index=[r+('_05' if fine else '_10') for r,fine in audit.index]
print(audit)
paired={}
def run(panel='fine',guild='candidate',mode='base',pair=('small','large')):
    d=u.copy()
    if panel=='fine':d=d[d.fine].copy()
    if panel=='coarse':d=d[~d.fine].copy()
    if mode=='clean':d=d[~d[k].isin(bad)&~((d.Region=='OR')&(d.year==2020))].copy()
    d['p']=np.log2(1+d[guild]/d.Q)
    if mode in ['cross','same']:
        z=f[[k,guild,*pair]].rename(columns={guild:'pred',pair[0]:'s',pair[1]:'l'})
        d=d[d.Q==2].merge(z,on=k)
        d.p=np.log2(1+(d[guild]-d.pred if mode=='cross' else d.pred))
        d.Q=1
    else:
        d['s'],d['l']=d[pair[0]],d[pair[1]]
    d=d[d.groupby('block')[k].transform('nunique')>=2].copy()
    for c in ['L','M','X']:d[c]-=d[c].mean()
    cols=['L','M','X','LM','p']
    d['LM']=d.L*d.M
    extra=['LP','MP','XP','LMP']
    for x in ['L','M','X','LM']:d[x+'P']=d[x]*d.p
    if mode=='adjust':
        d['epi']=np.log1p(d.EpiphytePerAreaMean)
        d=d.dropna(subset=['epi']).copy()
        d=d[d.groupby('block')[k].transform('nunique')>=2].copy()
        for a in ['L','M','LM']:d[a+'e']=d[a]*d.epi
        extra=['epi','Le','Me','LMe']+extra
    for x in ['s','l']:
        d['y'+x]=np.arcsinh(d[x]/d.Q)/np.log(2) if mode=='asinh' else np.log2((d[x]+.5)/d.Q)
    fields=cols+extra+['ys','yl']
    h=d[fields]-d.groupby('block')[fields].transform('mean')
    A=np.column_stack([h[cols].values*(d.Region==r).values[:,None] for r in sorted(d.Region.unique())]+[h[extra].values])
    y=h[['ys','yl']].values
    def weights(a):
        v=a[:,-1]-a[:,:-1]@np.linalg.lstsq(a[:,:-1],a[:,-1],rcond=None)[0]
        assert v@v>1e-8
        return v/(v@v)
    def fit(ix):
        s,l=weights(A[ix])@y[ix]
        return np.array([s,l,s-l])
    b=fit(slice(None))
    jk=np.stack([fit((d.site!=s).values) for s in sorted(d.site.unique())])
    if mode in ("same","cross"):paired[mode]=(b[2],jk[:,2],sorted(d.site.unique()))
    n=len(jk)
    se=jk.std(axis=0)*np.sqrt(n-1)
    w=t.ppf(.975,n-1)*se
    omit={r:fit((d.Region!=r).values).tolist() for r in sorted(d.Region.unique())}
    out=dict(beta=b.tolist(),low=(b-w).tolist(),high=(b+w).tolist(),p=(2*t.sf(abs(b/se),n-1)).tolist(),omit=omit,
             sites=n,transects=d[k].nunique(),blocks=d.block.nunique(),quadrats=int(d.Q.sum()))
    if mode=='base' and pair[0]=='small' and guild=='candidate':
        # Sharp range for the Aoroides contrast conditional on quadrat margins.
        v=pd.Series(weights(A),index=d.index)
        v-=v.groupby(d.block).transform('mean')
        def endpoint(s):return v*np.log2((s+.5)/(d.AA-s+.5))
        z=np.stack([endpoint(d.lo),endpoint(d.hi)])
        out['Aoroides_range']=[z.min(axis=0).sum(),z.max(axis=0).sum()]
    print(panel,guild,mode,pair[0],n,np.round([*b,b[2]-w[2],b[2]+w[2],out['p'][2]],4),out.get('Aoroides_range'))
    return out
results={p:run(p) for p in ['fine','all','coarse']}
for m in ['same','cross','asinh','clean','adjust']:results[m]=run(mode=m)
for g in ['extended','without_isopod','without_scale']:results[g]=run(guild=g)
results['ampithoids']=run(pair=('asmall','alarge'))
results['remaining']=run(pair=('otherS','otherL'))
assert paired['same'][2]==paired['cross'][2]
delta=paired['same'][0]-paired['cross'][0]
j=paired['same'][1]-paired['cross'][1]
se=j.std()*np.sqrt(len(j)-1)
w=t.ppf(.975,len(j)-1)*se
contrast=dict(beta=delta,CI=[delta-w,delta+w],p=float(2*t.sf(abs(delta/se),len(j)-1)))
from scipy.stats import false_discovery_control
bh=false_discovery_control([r['p'][2] for r in results.values()]+[contrast['p']])
for r,pv in zip(results.values(),bh):r['BH_difference']=float(pv)
contrast['BH']=float(bh[-1])
Path('size343.json').write_text(json.dumps(dict(same_minus_cross=contrast,order=['small','large','small_minus_large'],audit=audit.to_dict('index'),models=results),allow_nan=False,indent=2)+'\n')
