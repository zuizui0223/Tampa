from pathlib import Path
def emit(*x):print('R520',json.dumps(x))
exec(Path('analysis/349_scales.py').read_text().split('f=full[full[k]')[0])
url='https://raw.githubusercontent.com/'+repo+'/grazing_scars_compiled.csv'
raw=urllib.request.urlopen(url,timeout=60).read()
import io
g=pd.read_csv(io.BytesIO(raw))
emit('source',len(g),hashlib.sha256(raw).hexdigest(),g.GrazingScars.value_counts().to_dict())
def score(g):
 g=g.copy()
 g[k]=g.Region+'.'+g.SiteCode+'.'+g.TidalHeight+g.Transect.astype(str)+'.'+g.Year.astype(str)
 return g.groupby(k).GrazingScars.agg(['sum','count','mean'])
un=score(g)
g=g[~((g.Year==2019)&(((g.Region=='SD')&g.Blade.isin([2,3,5,6,7,9,10,11,13,14,15]))|((g.Region=='WA')&~g.Blade.between(16,21))))]
sc=score(g)
assert g.GrazingScars.dropna().isin([0,1]).all()
v=q[~q[k].isin(bad)].copy()
v=v[v.groupby(k)[k].transform('size')==2]
traits=pd.read_csv('results/amphipods356.csv',index_col=0)
sp=traits.index.intersection(v.columns).tolist()
assert not v[sp].isna().any().any()
ct=v.groupby(k)[sp].sum()
x=a.set_index(k).join(sc).join(un['mean'].rename('unfiltered')).join(ct,how='inner')
x['macro']=v.groupby(k)['Macroalgae.WetMass.g'].mean()
x['sample']=v.groupby(k)['Seagrass.WetMass.g'].mean()
x['amp']=x[sp].sum(1)
x['line']=x.index.str.rsplit('.',n=1).str[0]
x['block']=x.Region+'.'+x.Year.astype(str)
x['E']=np.log1p(1000*x.EpiphytePerAreaMean)
x['M']=np.log1p(x.macro)
x['A']=np.log1p(x.BladeAreaMean)
x['D']=np.log1p(x.DensityShootsMean)
x['snail']=np.log1p(x.lacuna_per_g_transect_all)
x['iso']=np.log1p(x.idoteid_per_g_transect_all)
x['fam']=np.log1p(x.ampithoid_per_g_transect_all)
x['U']=(x.TidalHeight=='U').astype(float)
h=np.load('panels/time507.npz')
for j in range(12):
 t=h['t'][j].mean((1,2))
 for label,arr in [('all',t.mean(1)),('al',t[:,1]),('av',t[:,3])]:
  x[label+str(j)]=x.index.map(dict(zip(h['ids'],arr)))
emit('base',len(x),len(sp),int(x['count'].sum()),int(x['mean'].notna().sum()),int(x.all1.notna().sum()))
x=x.reset_index()
old=x.copy();old.Year+=1
p=old.merge(x,on=['line','Year'],suffixes=('0','1'),validate='1:1')
for label,cols in [('any',[]),('full',['mean1','mean0','A1','D1','E1','E0','M1','M0','snail1','iso1']),('H',['mean1','mean0','A1','D1','E1','E0','M1','M0','snail1','iso1','all11']),('both',['mean1','mean0','all11','all10'])]:
 y=p.dropna(subset=cols)
 emit(label,len(y),y.site1.nunique(),int(y.count1.sum()),y.groupby('block1').size().to_dict(),int((y.M0>y.M1).sum()),int((y.E0>y.E1).sum()),int(((y.M0>y.M1)&(y.E0>y.E1)).sum()))
for name in ['Ampithoe lacertosa','Ampithoe valida','Ampithoe sectimana','Aoroides columbiae','Allorchestes angusta','Protohyale frequens']:
 if name in sp:emit(name,int((p[name+'1']>0).sum()),int((p.dropna(subset=['all11'])[name+'1']>0).sum()))
p.to_csv('paired520.csv',index=False)
