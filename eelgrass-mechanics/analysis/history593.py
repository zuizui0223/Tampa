import json,numpy as np
from pathlib import Path
def log(*x):print('R593',json.dumps(x,default=lambda z:z.item()))
h=np.load('pair566.npz')
a=sum([json.loads(p.read_text()) for p in sorted(Path('panels').glob('*/sim592.json'))],[])
assert len(a)==1068 and all(x[5] for x in a)
for k in ['regular','irregular','turbulent']:
 for name in ['all','clean','contact','drift']:
  z=[q for q in a if q[1]==k and (name=='all' or (name=='clean' and q[8][2]<.01 and q[8][3]==0) or (name=='contact' and q[8][3]>0) or (name=='drift' and q[8][2]>=.01 and q[8][3]==0))]
  if not z:continue
  x=np.array([q[9] for q in z])
  log('spectral',k,name,len(z),x[:,0,:7].mean(0).tolist(),x[:,:,7].max(),x[:,:,8].min(),(x[:,0,1]>0).sum(),(x[:,0,5]>0).sum(),len({q[0] for q in z if q[9][0][1]>0}),x[:,1:,1].mean(0).tolist())
  if name=='all':
   for q in z:
    if q[9][0][1]>0 or q[9][0][5]>0:
     log('event',h['ids'][q[0]],k,q[2],q[4],q[6],q[7],q[11],q[8][2],q[8][3],q[9][0],np.argmax(np.array(q[9])[1:,1])+1)
