import urllib.request as u,hashlib,zipfile,io,json,ctypes as ct,sys
import numpy as np,pandas as pd
from scipy.optimize import brentq
from concurrent.futures import ThreadPoolExecutor
mode=int(sys.argv[1])
d=json.load(u.urlopen('https://zenodo.org/api/records/14712025'))
f=next(z for z in d['files'] if z['key']=='Data.zip')
a=u.urlopen(f['links']['self']).read()
assert hashlib.md5(a).hexdigest()==f['checksum'].split(':')[1]
data=pd.read_csv(zipfile.ZipFile(io.BytesIO(a)).open('Dataset.csv'))
fn=ct.CDLL('./beam429.so').solve429
ptr=np.ctypeslib.ndpointer(dtype=float,flags='C_CONTIGUOUS')
fn.argtypes=[ct.c_double]*6+[ct.c_int]*5+[ptr,ct.c_int,ptr,ptr,ct.c_double]
def one(r):
 idx,test,density,h,current,amp,freq,decay,vel,z,obs=r
 if not np.isfinite([obs,vel,amp,freq,h]).all() or freq<=0:return []
 omega=2*np.pi*freq
 wave=brentq(lambda k:9.81*k*np.tanh(k*h)-omega**2,.00001,500)
 U=amp*omega*np.cosh(wave*.055)/np.sinh(wave*h)
 for N in [600,1200,2400]:
  k=np.empty((3,N,101,4));s=np.zeros(34)
  status=fn(U,1/freq,.09,.002,.00009,1.24e-7,7,N,12,3,1,np.array([float(vel)]),0,k,s,1.)
  if status or s[4]>.35 or not np.isfinite(k).all():continue
  height=.01+.09*np.trapezoid(np.cos(k[:,:,:,2]),dx=.01,axis=2).mean()
  return [int(idx),obs,height,vel,U,density,s[2],s[3],s[11]/(s[7]+s[12])]
 return []
with ThreadPoolExecutor(3) as pool:out=[v for v in pool.map(one,data.itertuples(name=None)) if v]
for j in range(0,len(out),35):print('R472',json.dumps([mode,len(data),out[j:j+35]]))
