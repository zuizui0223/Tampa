import pandas as pd,numpy as np,json,hashlib,requests,io,re
from scipy.stats import wilcoxon,spearmanr
def emit(*a):print('R488',json.dumps(a,default=str))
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
for key in ['amp','epi','all','gammarid_bmass_per_g','caprellid_bmass_per_g']:
 u=t.groupby(['site_code','N','D'])[key].mean().unstack('D').dropna()
 v=(u['-']-u['+'])/(u['-']+u['+']).replace(0,np.nan)
 b=v.unstack('N').dropna()
 c=b.mean(axis=1)
 emit(key,int(t[key].count()),b.round(5).to_dict(),len(c),int((c<0).sum()),c.mean(),float(wilcoxon(c).pvalue),float(wilcoxon(b['+']-b['-']).pvalue))
 if key=='amp':amp=c
 if key=='epi':
  z=pd.concat([amp,c],axis=1).dropna()
  emit('shared',len(z),int(((z.iloc[:,0]>0)&(z.iloc[:,1]<0)).sum()),list(spearmanr(z.iloc[:,0],z.iloc[:,1])))
