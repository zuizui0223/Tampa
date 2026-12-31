import numpy as np,pandas as pd,json
from scipy.stats import t
def emit(*x): print('R533',json.dumps(x,allow_nan=False,default=int))
p=pd.read_csv('paired524.csv')
sp=[x for x in pd.read_csv('results/amphipods356.csv',index_col=0).index if x+'1' in p]
base=['U1','A1','D1','M1','E1','M0','E0']
d=p[p.lag==2].dropna(subset=base+['mean1']).reset_index(drop=True)
assert len(d)==164 and len(sp)==23
url='https://raw.githubusercontent.com/lillian-aoki/EelgrassEpifaunaDisease/3bed8c8ac81ed2ab6a13e1ddab45b3c5c682f517/data/input/'
meta=pd.read_csv(url+'combined_site_metadata.csv',encoding='latin1')
temp=pd.read_csv(url+'monthly_mean_temps_mur_g1sst_9y_sites.csv')
for x in [meta,temp]:emit('meta',len(x),x.columns.tolist(),x.head(2).fillna('').astype(str).values.tolist())
