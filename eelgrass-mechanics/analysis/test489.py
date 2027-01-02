import pandas as pd,numpy as np,json,hashlib,requests,io,re
from scipy.stats import wilcoxon,spearmanr
def emit(*a):print('R489',json.dumps(a,default=str))
raw=requests.get('https://datadocs.bco-dmo.org/file/2GGXP4qs6jo9x0/ZEN.csv',timeout=45).content
assert hashlib.md5(raw).hexdigest()=='d265e6306a20a1fc0c6477b44bfdf467'
t=pd.read_csv(io.BytesIO(raw),na_values=['nd','NA'])
emit('panel',t.shape,t.site_code.value_counts().to_dict(),t.treatment.value_counts().to_dict(),t.iloc[:3,:5].to_string())
t['D']=t.treatment.str.extract(r'D([+-])')
t['N']=t.treatment.str.extract(r'N([+-])')
assert t[['D','N']].notna().all().all()
for col in ['gammarid_bmass_per_g','caprellid_bmass_per_g','chla_per_Zostera','grazer_bmass_per_g']:t[col]=pd.to_numeric(t[col],errors='coerce')
t['amp']=t.gammarid_bmass_per_g+t.caprellid_bmass_per_g
t['epi']=t.chla_per_Zostera
t['all']=t.grazer_bmass_per_g
pairs=pd.read_csv('results/experiments489.csv')
r=pairs[pairs.study=='Reynolds'].set_index('condition').value.astype(float)
g=pairs[pairs.study=='Graham'].set_index('condition').value.astype(float)
emit('assay ratios',r.old_with_epiphytes/r.old_scraped,g.diseased/g.asymptomatic)
for k in ['amp','epi']:
 a=t.groupby(['site_code','N','D'])[k].mean().unstack('D')
 if k=='epi':a=np.log(a)
 d=(a['-']-a['+']).unstack('N').mean(axis=1)
 emit(k,d.round(5).to_dict(),float(wilcoxon(d).pvalue))
 if k=='epi':
  emit('geomean',np.exp(d.mean()),np.exp(d.drop('VA').mean()),float(wilcoxon(d.drop('VA')).pvalue))
  for sites in [['AK','BC','WA','BB','SD','JN','JS'],['VA','NC','MA','QU','PO'],['FI','SW','NN']]:
   emit('area',sites,len(d[sites]),int((d[sites]<0).sum()),float(np.exp(d[sites].mean())))
