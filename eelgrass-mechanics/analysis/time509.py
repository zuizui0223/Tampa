import pandas as pd,numpy as np,requests,json,concurrent.futures as cf,io
from pathlib import Path
root=Path('data509');root.mkdir(exist_ok=True)
def emit(*x):print('R509',json.dumps(x))
def get(i):
 try:
  url='https://cn.dataone.org/cn/v2/resolve/urn:uuid:'+i
  r=requests.get(url,timeout=30)
  emit('doc',i,r.status_code,len(r.content),r.content[:290].decode(errors='replace'))
  if r.ok:(root/i).write_bytes(r.content)
 except Exception as e:emit('err',i,str(e)[:80])
with cf.ThreadPoolExecutor(4) as ex:list(ex.map(get,["a015d8c1-869b-49d4-9a5c-e1220adaa8fb","27fff720-24f8-492e-9ce3-2d77dcb49c65","b12df2dc-b8c7-4d00-b08b-786c9b5f486f","3a18bdf7-65b5-4d47-a891-913bc8bb9480"]))
for n,d in pd.read_excel('data508/877809',sheet_name=None,header=None).items():
 emit('sheet',n,d.shape,d.head(3).to_csv(index=False,header=False)[:320])
def rd(n):
 return pd.read_csv(io.StringIO(Path('data508/'+str(n)).read_text().split('*/')[-1].strip()),sep='\t')
for n in [930967,931119]:
 d=rd(n)
 emit(n,d.groupby('Period')['Date/Time'].unique().astype(str).to_dict(),d.groupby('Period').sum(numeric_only=True).iloc[:,:12].to_json())
d=rd(830714)
emit('macro',d.groupby(['Treat',d.columns[1]])[d.columns[4]].agg(['mean','count']).to_csv())
