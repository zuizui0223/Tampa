import pandas as pd,numpy as np,json
def emit(*x):print('R523',json.dumps(x,allow_nan=False))
p=pd.read_csv('paired520.csv')
cols=['mean1','mean0','A1','D1','E1','E0','M1','M0','snail1','iso1','all11','all10','EpiphyteDryMassMean0','EpiphyteDryMassMean1','fam1','amp1']
for k,t in p.groupby('block1'):emit('audit',k,len(t),t[cols].notna().sum().to_dict(),int(t.count1.sum()),int(t['sum1'].sum()))
for m in ['E0','M0']:
 for hh in [[],['all11']]:
  t=p.dropna(subset=['mean1','A1','D1','M1','E1',m]+hh)
  emit('test',m,hh,len(t),t.site1.nunique(),t.groupby('block1').size().to_dict())
emit('names',p.columns.tolist())
import urllib.request,hashlib,io
raw=urllib.request.urlopen("https://raw.githubusercontent.com/lillian-aoki/EelgrassEpifaunaDisease/3bed8c8ac81ed2ab6a13e1ddab45b3c5c682f517/data/input/meter_level_shoot_metrics_with_disease.csv",timeout=55).read()
y=pd.read_csv(io.BytesIO(raw),encoding='latin1')
emit('shoot',len(y),hashlib.sha256(raw).hexdigest(),y.groupby(['Region','Year'])[['GrazingScars','EpiphyteDryMass','BladeArea']].count().to_csv())
