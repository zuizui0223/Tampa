import numpy as np,pandas as pd,json
def emit(key,z):print('D427',json.dumps([key,z],default=lambda v:v.tolist(),allow_nan=False))
l=pd.read_csv('joint424_loads.csv')
w=pd.read_csv('joint424_pairs.csv')
for tag,t in w.groupby('tag'):
 a=t[t.repeat==1]
 emit('flags'+str(tag),[len(a),int((a.contact>0).sum()),int((a.drift>=.01).sum()),int((a.err>=.01).sum()),int((a.time>=.05).sum()),int((a.space>=.05).sum()),int(((a.contact==0)&(a.time<.05)&(a.space<.05)&(a.err<.01)).sum())])
 emit('repeat'+str(tag),[int(((a.clean==1)&(a.time<r)&(a.space<r)).sum()) for r in [.025,.05,.1,.2]])
 z=l[(l.tag==tag)&(l.stage==1)].sort_values(['i','j','EI'])
 z0=z[z.EI==.5].reset_index(drop=True);z1=z[z.EI==2].reset_index(drop=True)
 assert np.array_equal(z0[['i','j']],t.sort_values(['i','j'])[['i','j']])
 spp=[s[2:] for s in z0.columns if s.startswith('F_')]
 for k in ['drag','root']:
  assert np.allclose(100*(z0[k]/z1[k]-1),t.sort_values(['i','j'])['F' if k=='drag' else 'M'])
 plant=(z0.drag<.99*z1.drag)&(z0.root<.99*z1.root)
 resident=np.stack([((z0['F_'+s]>1.01*z1['F_'+s])&(z0['M_'+s]>1.01*z1['M_'+s])) for s in spp],axis=1)
 ok=resident&plant.to_numpy()[:,None]
 emit('tax'+str(tag),[int(plant.sum()),ok.sum(0),int(ok.all(1).sum()),int(ok.any(1).sum()),int((ok.any(1)&(t.sort_values(['i','j']).selected.to_numpy()==0)).sum())])
 emit('dragonly'+str(tag),[int(((t.F< -1)&(t.f>1)&(t.F2< -1)&(t.f2>1)&(t.clean==1)&(t.time<.05)&(t.space<.05)).sum())])
