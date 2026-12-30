import numpy as np,json,netCDF4 as nc,re,collections
d=nc.Dataset('SMCW.nc')
keys=list(d.variables)
print('R471',json.dumps(['names',collections.Counter('_'.join(k.split('_')[:2]) for k in keys if k.startswith('IE')).most_common(40)]))
print('R471',json.dumps(['examples',[(k,d[k].shape,getattr(d[k],'units','')) for k in keys if 'h45_f05_W1_' in k and k.startswith('IE') and ('Leaf' in k or not any(x in k for x in ['Live','Model','Stem']))][:60]]))
out={}
for k in keys:
 if not k.startswith('IE'):continue
 z=d[k]
 if z.size<=2 or ('h45' in k and z.size<300000 and 'raw' not in k and ('Leaf' in k or not k.startswith('IE_F'))):
  out[k]=np.ma.filled(z[...].astype(float),np.nan)
np.savez_compressed('reduced471.npz',**out)
for k in keys:
 if 'h45_f05_W1_' in k and k in out and out[k].size==1 and 'Leaf' in k:print('R471',json.dumps([k,float(out[k].item())]))
