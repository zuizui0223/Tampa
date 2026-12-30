import numpy as np,pandas as pd,subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
z=pd.read_csv('data/365/paired.csv')
c=pd.read_csv('data/376/keys.csv')
def export(i):
 r=c.iloc[i];b=z.iloc[int(r.key)]
 data=f'{r.U} {r["T"]} .15 {b.width/1000} {b.thickness/1000} {b.EI} 1000 2 1 .02 7 600 12\n'
 x=np.frombuffer(subprocess.check_output(['./motion'],input=data.encode()),dtype=float).reshape(600,101,4)
 assert np.isfinite(x).all()
 assert np.argmin(np.max(x[:,:,0]**2+x[:,:,1]**2,axis=0))==r.drag
 np.save('kin/%d'%i,x)
Path('kin').mkdir(exist_ok=True)
with ThreadPoolExecutor(4) as pool:list(pool.map(export,range(len(c))))
