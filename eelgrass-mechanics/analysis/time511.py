import json,pandas as pd,numpy as np,io
from pathlib import Path
def emit(*x):print('R511',json.dumps(x,allow_nan=False))
d=pd.read_excel('data508/877809',sheet_name=0)
d.columns='meadow time co2 nutrients treatment tank rep detritus ulva recruit area leaves bites ncp cr flowering'.split()
emit('structure',d.groupby(['meadow','time','treatment'],sort=False).size().to_csv(),d.dtypes.astype(str).to_dict())
for k,g in d.groupby(['meadow','time'],sort=False):
 emit('data',k,g[['tank','rep','treatment','ulva','bites','area','recruit','leaves']].to_csv(index=False))
emit('epi',pd.read_excel('data508/877809',sheet_name=2,header=None).iloc[:,:4].to_csv(index=False)[:850])
def rd(n):
 return pd.read_csv(io.StringIO(Path('data508/'+str(n)).read_text().split('*/')[-1].strip()),sep='\t')

f=rd(930967)
for i in f.columns[12:20]:
 t=f.pivot(index='Plot',columns='Period',values=i)
 emit('taxon',i,int((t.T1>0).sum()),int((t.T2>0).sum()),int(((t.T1>0)&(t.T2>0)).sum()))
emit('plots',f.Plot.unique().tolist()[:5],rd(931119).Plot.unique().tolist()[:5])
